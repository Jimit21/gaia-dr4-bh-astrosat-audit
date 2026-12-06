from __future__ import annotations

import csv
import io
import math
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import astropy.units as u
from astropy.coordinates import SkyCoord

TAP_SYNC_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
NEIGHBOR_RADIUS_ARCSEC = 15.0
NEIGHBOR_RADIUS_DEG = NEIGHBOR_RADIUS_ARCSEC / 3600.0
BLEND_RADIUS_ARCSEC = 5.0

PRIORITY_XRAY_IDS = {
    "2047645660063606144": "2sxps",
    "4060423843624457728": "csc2master",
    "5876932703214903296": "csc2master",
}

GAIA_ENRICH_ADQL = """
SELECT
    b.source_id,
    b.gaia_black_hole_candidate_id,
    b.gaia_black_hole_name,
    b.confidence_level,
    b.refute_reason,
    b.solution_type,
    b.subtype,
    b.period,
    b.eccentricity,
    b.inclination,
    b.gof,
    b.significance,
    b.tuwe,
    b.tuwe_uncertainty_rescaled,
    b.mass_function_astro,
    b.m1,
    b.m2,
    b.fluxratio,
    b.phot_g_mean_mag AS bh_phot_g_mean_mag,
    b.bp_rp AS bh_bp_rp,
    b.ag,
    b.abs_g_mag,
    b.abs_g_mag_dereddened,
    b.bp_rp_dereddened,
    b.notes,
    g.phot_g_mean_mag,
    g.bp_rp,
    g.ruwe
FROM gaiadr4.bh_two_body_orbit AS b
JOIN gaiadr4.gaia_source AS g ON b.source_id = g.source_id
ORDER BY b.source_id
""".strip()


def run_tap_query(adql: str, timeout: int = 90, retries: int = 3) -> list[dict[str, str]]:
    """Execute a synchronous ADQL query against the ESA Gaia TAP service with retry."""
    payload = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}
    ).encode("ascii")
    last_exc: Exception | None = None
    for attempt in range(retries):
        request = urllib.request.Request(
            TAP_SYNC_URL,
            data=payload,
            headers={
                "Content-Type": "application/x-www-form-urlencoded",
                "User-Agent": "gaia-dr4-bh-phase4-audit/1.0",
            },
            method="POST",
        )
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                text = response.read().decode("utf-8-sig")
            reader = csv.DictReader(io.StringIO(text))
            return list(reader)
        except Exception as exc:
            last_exc = exc
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Gaia TAP query failed after {retries} attempts: {last_exc}")


def _to_float(val: Any) -> float | None:
    if val is None:
        return None
    text = str(val).strip()
    if text == "" or text.lower() in ("nan", "none", "null"):
        return None
    try:
        num = float(text)
        return num if math.isfinite(num) else None
    except ValueError:
        return None


def fetch_neighbors_for_all(rows: list[dict[str, str]]) -> list[dict[str, Any]]:
    """Query Gaia DR4 neighbors within 15 arcsec of each candidate for crowding/blending checks."""
    coords = SkyCoord(
        ra=[float(r["ra_j2017_5"]) for r in rows] * u.deg,
        dec=[float(r["dec_j2017_5"]) for r in rows] * u.deg,
        frame="icrs",
    )
    chunk_size = 15
    pool_rows: list[dict[str, str]] = []
    total_chunks = (len(rows) + chunk_size - 1) // chunk_size

    for chunk_idx, start in enumerate(range(0, len(rows), chunk_size), start=1):
        chunk = rows[start : start + chunk_size]
        clauses = [
            f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['ra_j2017_5']):.7f}, {float(r['dec_j2017_5']):.7f}, {NEIGHBOR_RADIUS_DEG:.6f}))=1"
            for r in chunk
        ]
        adql = (
            "SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, ruwe "
            f"FROM gaiadr4.gaia_source WHERE {' OR '.join(clauses)}"
        )
        pool_rows.extend(run_tap_query(adql, timeout=90, retries=3))
        print(f"[neighbors] chunk {chunk_idx}/{total_chunks} ok (pool={len(pool_rows)})", file=sys.stderr, flush=True)
        time.sleep(0.1)

    # Deduplicate neighbor pool by source_id
    dedup: dict[str, dict[str, Any]] = {}
    for nrow in pool_rows:
        sid = str(nrow["source_id"]).strip()
        if sid and sid not in dedup:
            dedup[sid] = {
                "source_id": sid,
                "ra": float(nrow["ra"]),
                "dec": float(nrow["dec"]),
                "gmag": _to_float(nrow.get("phot_g_mean_mag")),
                "bp_rp": _to_float(nrow.get("bp_rp")),
                "ruwe": _to_float(nrow.get("ruwe")),
            }

    pool_list = list(dedup.values())
    pool_coords = SkyCoord(
        ra=[p["ra"] for p in pool_list] * u.deg,
        dec=[p["dec"] for p in pool_list] * u.deg,
        frame="icrs",
    )
    cand_idx, pool_idx, seps, _ = pool_coords.search_around_sky(coords, NEIGHBOR_RADIUS_ARCSEC * u.arcsec)

    grouped: dict[int, list[tuple[float, dict[str, Any]]]] = {}
    for ci, pi, sep in zip(cand_idx, pool_idx, seps):
        ci_int, pi_int = int(ci), int(pi)
        neighbor = pool_list[pi_int]
        if neighbor["source_id"] == str(rows[ci_int]["source_id"]).strip():
            continue
        grouped.setdefault(ci_int, []).append((float(sep.to_value(u.arcsec)), neighbor))

    summaries: list[dict[str, Any]] = []
    for idx, row in enumerate(rows):
        neighbors = sorted(grouped.get(idx, []), key=lambda item: item[0])
        n_5 = sum(1 for sep, _ in neighbors if sep <= BLEND_RADIUS_ARCSEC)
        n_15 = len(neighbors)
        nearest_sep = neighbors[0][0] if neighbors else None
        nearest_gmag = neighbors[0][1]["gmag"] if neighbors else None

        gmag_with_vals = [(sep, nb["gmag"]) for sep, nb in neighbors if nb["gmag"] is not None]
        if gmag_with_vals:
            bright_sep, bright_gmag = min(gmag_with_vals, key=lambda item: item[1])
        else:
            bright_sep, bright_gmag = None, None

        summaries.append(
            {
                "neighbors_5arcsec": n_5,
                "neighbors_15arcsec": n_15,
                "nearest_neighbor_sep_arcsec": f"{nearest_sep:.3f}" if nearest_sep is not None else "",
                "nearest_neighbor_gmag": f"{nearest_gmag:.3f}" if nearest_gmag is not None else "",
                "brightest_neighbor_15arcsec_gmag": f"{bright_gmag:.3f}" if bright_gmag is not None else "",
                "brightest_neighbor_15arcsec_sep_arcsec": f"{bright_sep:.3f}" if bright_sep is not None else "",
            }
        )
    return summaries


def classify_priority_hit(row: dict[str, str]) -> str:
    """Identify whether a candidate is one of the 7 priority UV/X-ray hits."""
    sid = row["source_id"].strip()
    tags = []
    if sid in PRIORITY_XRAY_IDS:
        tags.append(f"xray:{PRIORITY_XRAY_IDS[sid]}")
    if "FUVmag=" in (row.get("galex_ais_metrics") or ""):
        tags.append("uv_fuv:galex_ais")
    return "|".join(tags)


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    falsification_path = root / "outputs" / "falsification_results.csv"
    output_path = root / "outputs" / "hit_audit.csv"

    with falsification_path.open(newline="", encoding="utf-8-sig") as handle:
        fals_rows = list(csv.DictReader(handle))

    print("[gaia_dr4] querying enriched bh_two_body_orbit + gaia_source...", file=sys.stderr, flush=True)
    dr4_rows = run_tap_query(GAIA_ENRICH_ADQL, timeout=90, retries=3)
    dr4_by_id = {r["source_id"].strip(): r for r in dr4_rows}
    print(f"[gaia_dr4] fetched {len(dr4_by_id)} enriched rows", file=sys.stderr, flush=True)

    neighbor_summaries = fetch_neighbors_for_all(fals_rows)

    dr4_fields = [
        "gaia_black_hole_candidate_id", "gaia_black_hole_name", "confidence_level",
        "refute_reason", "solution_type", "subtype", "period", "eccentricity",
        "inclination", "gof", "significance", "tuwe", "tuwe_uncertainty_rescaled",
        "mass_function_astro", "m1", "m2", "fluxratio", "phot_g_mean_mag",
        "bp_rp", "ruwe", "ag", "abs_g_mag", "abs_g_mag_dereddened",
        "bp_rp_dereddened", "notes",
    ]
    neighbor_fields = [
        "neighbors_5arcsec", "neighbors_15arcsec",
        "nearest_neighbor_sep_arcsec", "nearest_neighbor_gmag",
        "brightest_neighbor_15arcsec_gmag", "brightest_neighbor_15arcsec_sep_arcsec",
        "crowding_blend_risk",
    ]
    hit_fields = [
        "priority_hit_tag", "source_id", "ra_j2017_5", "dec_j2017_5",
        "parallax_mas", "simbad_main_id", "simbad_otype", "simbad_sep_arcsec",
        "any_uv_match", "any_xray_match",
        "galex_ais_nearest_id", "galex_ais_nearest_sep_arcsec", "galex_ais_metrics",
        "2sxps_nearest_id", "2sxps_nearest_sep_arcsec", "2sxps_epoch_mjd", "2sxps_metrics",
        "csc2master_nearest_id", "csc2master_nearest_sep_arcsec", "csc2master_metrics",
        "falsification_status",
    ]
    fieldnames = hit_fields + dr4_fields + neighbor_fields

    audit_rows: list[dict[str, Any]] = []
    for idx, frow in enumerate(fals_rows):
        sid = frow["source_id"].strip()
        dr4 = dr4_by_id.get(sid, {})
        nb = neighbor_summaries[idx]

        target_g = _to_float(dr4.get("phot_g_mean_mag"))
        bright_nb_g = _to_float(nb["brightest_neighbor_15arcsec_gmag"])
        bright_nb_sep = _to_float(nb["brightest_neighbor_15arcsec_sep_arcsec"])
        n_5 = int(nb["neighbors_5arcsec"])
        blend_risk = (n_5 > 0) or (
            target_g is not None
            and bright_nb_g is not None
            and bright_nb_sep is not None
            and bright_nb_sep <= 10.0
            and bright_nb_g <= (target_g + 2.5)
        )

        out: dict[str, Any] = {col: frow.get(col, "") for col in hit_fields if col != "priority_hit_tag"}
        out["priority_hit_tag"] = classify_priority_hit(frow)
        for col in dr4_fields:
            out[col] = dr4.get(col, "")
        for col in neighbor_fields:
            if col != "crowding_blend_risk":
                out[col] = nb[col]
        out["crowding_blend_risk"] = str(blend_risk)
        audit_rows.append(out)

    # Sort priority hits first, then by source_id
    audit_rows.sort(key=lambda r: (0 if r["priority_hit_tag"] else 1, int(r["source_id"])))

    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(audit_rows)

    priority_rows = [r for r in audit_rows if r["priority_hit_tag"]]
    crowded_all = sum(1 for r in audit_rows if r["crowding_blend_risk"] == "True")
    print(f"Enriched candidates: {len(audit_rows)} | Priority hits inspected: {len(priority_rows)} | Crowding/blend risk (all 126): {crowded_all}")
    print("--- PRIORITY 7 HITS ---")
    for r in priority_rows:
        if "2sxps" in r["priority_hit_tag"]:
            hit_detail = f"2SXPS:{r['2sxps_nearest_id']} sep={r['2sxps_nearest_sep_arcsec']}\" mjd={r['2sxps_epoch_mjd']} [{r['2sxps_metrics']}]"
        elif "csc2master" in r["priority_hit_tag"]:
            hit_detail = f"2CXO:{r['csc2master_nearest_id']} sep={r['csc2master_nearest_sep_arcsec']}\" [{r['csc2master_metrics']}]"
        else:
            hit_detail = f"GALEX:{r['galex_ais_nearest_id']} sep={r['galex_ais_nearest_sep_arcsec']}\" [{r['galex_ais_metrics']}]"
        print(
            f"{r['source_id']} | tag={r['priority_hit_tag']} | name={r['gaia_black_hole_name']} "
            f"conf={r['confidence_level']} refute={r['refute_reason']} | "
            f"G={r['phot_g_mean_mag']} BP-RP={r['bp_rp']} RUWE={r['ruwe']} m2={r['m2']} P={r['period']}d | "
            f"SIMBAD={r['simbad_main_id']} ({r['simbad_otype']}, sep={r['simbad_sep_arcsec']}\") | "
            f"{hit_detail} | n5={r['neighbors_5arcsec']} n15={r['neighbors_15arcsec']} "
            f"nearest_nb={r['nearest_neighbor_sep_arcsec']}\" (G={r['nearest_neighbor_gmag']}) blend_risk={r['crowding_blend_risk']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
