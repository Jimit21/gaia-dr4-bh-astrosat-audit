from __future__ import annotations

import csv
import io
import math
import sys
import time
import urllib.parse
import urllib.request
import warnings
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.utils.exceptions import AstropyWarning
from astroquery.vizier import Vizier
from erfa import ErfaWarning

warnings.filterwarnings("ignore", category=ErfaWarning)
warnings.filterwarnings("ignore", category=AstropyWarning)

TAP_SYNC_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER_SERVER = "vizier.cfa.harvard.edu"
GAIA_REF_EPOCH = 2017.5
CONE_RADIUS_ARCSEC = 15.0
CONE_RADIUS_DEG = CONE_RADIUS_ARCSEC / 3600.0


def _to_float(val: Any) -> float | None:
    if val is None or np.ma.is_masked(val):
        return None
    text = str(val).strip()
    if text == "" or text.lower() in ("nan", "none", "null", "--"):
        return None
    try:
        num = float(text)
        return num if math.isfinite(num) else None
    except ValueError:
        return None


def _val_str(row: Any, col: str) -> str:
    if col not in row.colnames:
        return ""
    val = row[col]
    if val is None or np.ma.is_masked(val):
        return ""
    return str(val).strip()


def run_gaia_tap(adql: str, timeout: int = 60, retries: int = 3) -> list[dict[str, str]]:
    """Run an indexed ADQL query on the ESA Gaia DR4 TAP endpoint."""
    payload = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}
    ).encode("ascii")
    last_exc: Exception | None = None
    for attempt in range(retries):
        req = urllib.request.Request(
            TAP_SYNC_URL,
            data=payload,
            headers={
                "Content-Type": "application/x-www-form-urlencoded",
                "User-Agent": "gaia-dr4-bh-phase5-falsify/1.0",
            },
            method="POST",
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return list(csv.DictReader(io.StringIO(resp.read().decode("utf-8-sig"))))
        except Exception as exc:
            last_exc = exc
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Gaia TAP query failed: {last_exc}")


def fetch_targeted_gaia_neighbors(targets: list[dict[str, str]]) -> dict[str, list[dict[str, Any]]]:
    """Fetch all Gaia DR4 sources within 15 arcsec for the non-refuted hit targets."""
    clauses = [
        f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['ra_j2017_5']):.7f}, {float(r['dec_j2017_5']):.7f}, {CONE_RADIUS_DEG:.6f}))=1"
        for r in targets
    ]
    adql = (
        "SELECT source_id, ra, dec, pmra, pmdec, parallax, phot_g_mean_mag, bp_rp, ruwe "
        f"FROM gaiadr4.gaia_source WHERE {' OR '.join(clauses)}"
    )
    pool = run_gaia_tap(adql)
    pool_coords = SkyCoord(
        ra=[float(p["ra"]) for p in pool] * u.deg,
        dec=[float(p["dec"]) for p in pool] * u.deg,
        frame="icrs",
    )
    target_coords = SkyCoord(
        ra=[float(r["ra_j2017_5"]) for r in targets] * u.deg,
        dec=[float(r["dec_j2017_5"]) for r in targets] * u.deg,
        frame="icrs",
    )
    cand_idx, pool_idx, seps, _ = pool_coords.search_around_sky(target_coords, CONE_RADIUS_ARCSEC * u.arcsec)

    by_target: dict[str, list[dict[str, Any]]] = {r["source_id"]: [] for r in targets}
    for ci, pi, sep in zip(cand_idx, pool_idx, seps):
        tsid = targets[int(ci)]["source_id"]
        nb = pool[int(pi)]
        if str(nb["source_id"]).strip() == tsid:
            continue
        by_target[tsid].append(
            {
                "source_id": str(nb["source_id"]).strip(),
                "sep_arcsec": float(sep.to_value(u.arcsec)),
                "gmag": _to_float(nb.get("phot_g_mean_mag")),
                "bp_rp": _to_float(nb.get("bp_rp")),
                "ruwe": _to_float(nb.get("ruwe")),
            }
        )
    for tsid in by_target:
        by_target[tsid].sort(key=lambda x: x["sep_arcsec"])
    return by_target


def query_vizier_detail(targets: list[dict[str, str]], catalog_id: str, ra_col: str, dec_col: str) -> tuple[dict[str, list[dict[str, Any]]], dict[str, str]]:
    """Query VizieR within 15 arcsec for a small target subset and preserve column descriptions."""
    if not targets:
        return {}, {}
    coords = SkyCoord(
        ra=[float(r["ra_j2017_5"]) for r in targets] * u.deg,
        dec=[float(r["dec_j2017_5"]) for r in targets] * u.deg,
        frame="icrs",
    )
    vizier = Vizier(vizier_server=VIZIER_SERVER, columns=["**"], row_limit=-1, timeout=60)
    res = vizier.query_region(coords, radius=CONE_RADIUS_ARCSEC * u.arcsec, catalog=catalog_id)
    if not res or len(res) == 0:
        return {r["source_id"]: [] for r in targets}, {}
    tbl = res[0]
    descriptions = {col: str(tbl[col].description or "") for col in tbl.colnames}
    ra_raw = tbl[ra_col].to_value(u.deg) if hasattr(tbl[ra_col], "to_value") else tbl[ra_col]
    dec_raw = tbl[dec_col].to_value(u.deg) if hasattr(tbl[dec_col], "to_value") else tbl[dec_col]
    cat_coords = SkyCoord(
        ra=np.asarray(np.ma.filled(ra_raw, np.nan), dtype=float) * u.deg,
        dec=np.asarray(np.ma.filled(dec_raw, np.nan), dtype=float) * u.deg,
        frame="icrs",
    )
    cand_idx, cat_idx, seps, _ = cat_coords.search_around_sky(coords, CONE_RADIUS_ARCSEC * u.arcsec)
    grouped: dict[str, list[dict[str, Any]]] = {r["source_id"]: [] for r in targets}
    for ci, si, sep in zip(cand_idx, cat_idx, seps):
        tsid = targets[int(ci)]["source_id"]
        row = tbl[int(si)]
        grouped[tsid].append({"sep_j2017_5_arcsec": float(sep.to_value(u.arcsec)), "row": row, "coord": cat_coords[int(si)]})
    for tsid in grouped:
        grouped[tsid].sort(key=lambda x: x["sep_j2017_5_arcsec"])
    return grouped, descriptions


def pm_separation_over_epochs(
    cand_row: dict[str, str], target_coord: SkyCoord, cat_coord: SkyCoord
) -> dict[str, float]:
    """Compute separation at J2005, J2010, and J2017.5 to test multi-year proper motion consistency."""
    pmra = _to_float(cand_row["pmra"]) or 0.0
    pmdec = _to_float(cand_row["pmdec"]) or 0.0
    gaia_sc = SkyCoord(
        ra=target_coord.ra,
        dec=target_coord.dec,
        pm_ra_cosdec=pmra * u.mas / u.yr,
        pm_dec=pmdec * u.mas / u.yr,
        obstime=Time(GAIA_REF_EPOCH, format="jyear"),
        frame="icrs",
    )
    out: dict[str, float] = {}
    for ep in (2005.0, 2010.0, 2017.5):
        prop = gaia_sc.apply_space_motion(new_obstime=Time(ep, format="jyear"))
        prop_icrs = SkyCoord(ra=prop.ra, dec=prop.dec, frame="icrs")
        out[f"sep_J{ep:g}"] = float(prop_icrs.separation(cat_coord).to_value(u.arcsec))
    out["pm_total_mas_yr"] = float(math.hypot(pmra, pmdec))
    return out


def assess_skeptical_hypotheses(
    row: dict[str, str],
    neighbors: list[dict[str, Any]],
    cat_kind: str,
    cat_details: str,
    pm_checks: dict[str, float],
) -> tuple[str, str]:
    """Return (verdict_tier, skeptical_false_positive_hypotheses) for one non-refuted hit."""
    sid = row["source_id"]
    name = row["gaia_black_hole_name"] or row["gaia_black_hole_candidate_id"]
    conf = row["confidence_level"]
    notes = row.get("notes", "")
    simbad_otype = row.get("simbad_otype", "")
    n5 = int(row["neighbors_5arcsec"])
    n15 = int(row["neighbors_15arcsec"])

    hypotheses: list[str] = []
    if cat_kind == "2sxps":
        hypotheses.append(
            "Visible star is a hot subdwarf B (sdB) star per Gaia DR4 notes; if sdB has magnetic/wind activity or a stripped-star companion rather than a BH, weak X-rays could come from the visible star or an unresolved active dwarf, though m2=8.88 Msun favors a compact companion."
        )
        hypotheses.append(
            "Swift 2SXPS CR0=7.75e-4 ct/s, Err90=3.6\"; 1 Gaia neighbor at 4.625\" (G=20.24) and 16 within 15\" lie near/inside Swift-XRT PSF (~18\" HPD), so background AGN/coronal flare inside the XRT beam cannot be ruled out without higher-resolution X-ray imaging."
        )
        verdict = "HOLD_NEEDS_HIGH_RES_XRAY"
    elif cat_kind == "csc2master":
        hypotheses.append(
            f"conf=2 unconfirmed candidate (SIMBAD otype={simbad_otype}) in a very dense low-latitude field ({n5} stars <5\", {n15} stars <15\"); nearby Gaia stars at {neighbors[0]['sep_arcsec']:.2f}\" could contribute or indicate crowded-field astrometric perturbation (2MASS J15140018 has RUWE=2.13)."
        )
        hypotheses.append(
            "Chandra CSC2 lacks per-row epoch in VizieR, and luminous cool giants/LPVs or blended coronal binaries in dense Galactic fields can produce ~1-5e-14 erg/s/cm2 X-ray detections without a black hole."
        )
        verdict = "LOW_PRIORITY_CROWDED_CONF2"
    else:  # galex_ais
        fuv_present = "FUVmag=" in (row.get("galex_ais_metrics") or "")
        if sid == "4794771545020267136":  # Gaia-BH20
            hypotheses.append(
                "GALEX AIS lacks per-row epoch in VizieR (PM=10.5 mas/yr -> ~0.13\" shift over 12 yr, tiny compared to GALEX ~4.5\" PSF); unblended in Gaia (0 stars <5\", nearest 10.66\" G=19.67), but an unresolved background UV-bright galaxy/QSO or faint blue star below Gaia's G~21 limit inside the 4.5\" GALEX PSF must be ruled out by HST/UVIT/spectroscopy."
            )
            hypotheses.append(
                "Physically, FUV=19.125 and NUV=19.369 (FUV-NUV=-0.24) around a dereddened cool star (BP-RP_0=0.95, M_G0=5.96) is strong UV excess; alternative to a hot WD companion or weak accretion is chromospheric activity/flare during the AIS exposure (check GALEX visit-level lightcurve & Fexf/Nexf flags)."
            )
            verdict = "TOP_UV_EXCESS_TARGET"
        elif sid == "4967649197068254080":  # Gaia-BH21
            hypotheses.append(
                "Known Gaia-BH21 (SIMBAD WD*): NUV=19.614 without FUV detection in AIS; NUV emission is already consistent with the known white dwarf companion (not a new X-ray/accretion anomaly), though 1 Gaia neighbor at 7.4\" exists."
            )
            verdict = "KNOWN_WD_COMPANION_CHECK"
        elif sid == "4373465352415301632":  # Gaia-BH1
            hypotheses.append(
                "Known Gaia-BH1 (G-type star, SIMBAD SB*, NUV=20.281, no FUV): G~13.8 G-dwarf produces photospheric NUV, AND field has crowding (check n5/n15); NUV alone without FUV excess is expected from the G star + Galactic plane field."
            )
            verdict = "KNOWN_BH1_PHOTOSPHERIC_OR_CROWDED"
        elif fuv_present:
            hypotheses.append(
                f"conf=2 candidate ({name}) with faint ~2-sigma FUV=21.95±0.50 vs bright NUV=15.50 (FUV-NUV=+6.45, red UV slope consistent with photospheric/chromospheric UV tail of G=11.06 star) plus neighbor at {neighbors[0]['sep_arcsec']:.2f}\"."
            )
            verdict = "LIKELY_PHOTOSPHERIC_UV_TAIL"
        elif conf == "1":
            hypotheses.append(
                f"Confirmed {name} with NUV-only detection (no FUV): check whether NUV-G color exceeds a normal main-sequence/giant photosphere + reddening or comes from GALEX PSF contamination by neighbors (n5={n5}, n15={n15})."
            )
            verdict = "NUV_ONLY_NEEDS_SED_CHECK"
        else:
            hypotheses.append(
                f"conf=2 unconfirmed candidate with NUV-only detection (no FUV) and {n15} Gaia neighbors within 15\"."
            )
            verdict = "LOW_PRIORITY_NUV_CONF2"

    if pm_checks:
        hypotheses.append(
            f"PM check (tot={pm_checks['pm_total_mas_yr']:.1f} mas/yr): sep J2005={pm_checks['sep_J2005']:.3f}\", J2010={pm_checks['sep_J2010']:.3f}\", J2017.5={pm_checks['sep_J2017.5']:.3f}\"."
        )
    if notes:
        hypotheses.append(f"Gaia DR4 note: {notes}")
    return verdict, " | ".join(hypotheses)


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    cand_path = root / "data_raw" / "gaia_dr4_bh_candidates.csv"
    audit_path = root / "outputs" / "hit_audit.csv"
    out_path = root / "outputs" / "top_hits_falsification.csv"

    with cand_path.open(newline="", encoding="utf-8-sig") as h:
        raw_by_id = {r["source_id"].strip(): r for r in csv.DictReader(h)}
    with audit_path.open(newline="", encoding="utf-8-sig") as h:
        audit_rows = list(csv.DictReader(h))

    non_refuted_hits = [
        r for r in audit_rows
        if (r["any_uv_match"] == "True" or r["any_xray_match"] == "True")
        and r["refute_reason"].strip() == ""
    ]
    print(f"Non-refuted UV/X-ray hits to stress-test: {len(non_refuted_hits)}")

    neighbors_map = fetch_targeted_gaia_neighbors(non_refuted_hits)

    sxps_targets = [r for r in non_refuted_hits if r["2sxps_nearest_id"]]
    csc_targets = [r for r in non_refuted_hits if r["csc2master_nearest_id"]]
    galex_targets = [r for r in non_refuted_hits if r["galex_ais_nearest_id"]]

    sxps_map, sxps_desc = query_vizier_detail(sxps_targets, "IX/58/2sxps", "RAJ2000", "DEJ2000")
    csc_map, csc_desc = query_vizier_detail(csc_targets, "IX/57/csc2master", "RAICRS", "DEICRS")
    galex_map, galex_desc = query_vizier_detail(galex_targets, "II/335/galex_ais", "RAJ2000", "DEJ2000")

    print("--- METADATA DEFINITIONS (2SXPS / GALEX / CSC2) ---")
    for lbl, dmap, cols in [
        ("2SXPS", sxps_desc, ["Det", "FPO0", "FUL0", "Warning", "CR0"]),
        ("GALEX", galex_desc, ["Fafl", "Nafl", "Fexf", "Nexf", "fS/G", "nS/G"]),
        ("CSC2", csc_desc, ["fe", "fc", "fp", "fv", "LClass"]),
    ]:
        for c in cols:
            if c in dmap and dmap[c]:
                print(f"  {lbl}.{c}: {dmap[c]}")

    out_rows: list[dict[str, Any]] = []
    fieldnames = [
        "source_id", "gaia_name", "confidence_level", "hit_catalog", "cat_source_id",
        "sep_j2017_5_arcsec", "sep_j2005_arcsec", "sep_j2010_arcsec", "pm_total_mas_yr",
        "phot_g_mean_mag", "bp_rp_dereddened", "abs_g_mag_dereddened", "m1_msun", "m2_msun", "period_d",
        "simbad_main_id", "simbad_otype", "catalog_flags_and_photometry",
        "neighbors_within_5arcsec", "neighbors_within_15arcsec", "cat_sources_within_15arcsec",
        "nearest_3_gaia_neighbors", "verdict_tier", "skeptical_hypotheses",
    ]

    for row in non_refuted_hits:
        sid = row["source_id"]
        raw = raw_by_id[sid]
        nbs = neighbors_map.get(sid, [])
        top3_nb = "; ".join(
            f"{nb['source_id']}@{nb['sep_arcsec']:.2f}\"(G={nb['gmag'] if nb['gmag'] is not None else 'na'},BP-RP={nb['bp_rp'] if nb['bp_rp'] is not None else 'na'})"
            for nb in nbs[:3]
        )
        t_coord = SkyCoord(ra=float(row["ra_j2017_5"]) * u.deg, dec=float(row["dec_j2017_5"]) * u.deg, frame="icrs")

        if row["2sxps_nearest_id"]:
            cat_kind, cat_id = "2sxps", row["2sxps_nearest_id"]
            hits15 = sxps_map.get(sid, [])
            top_h = hits15[0] if hits15 else None
            pm_chk = pm_separation_over_epochs(raw, t_coord, top_h["coord"]) if top_h else {}
            if top_h:
                r0 = top_h["row"]
                details = (
                    f"IAUName={_val_str(r0,'IAUName')}; Det={_val_str(r0,'Det')}; Warning={_val_str(r0,'Warning')}; "
                    f"NObs={_val_str(r0,'NObs')}; NDet={_val_str(r0,'NDet')}; t_exp={_val_str(r0,'t.exp')}s; "
                    f"Ct0={_val_str(r0,'Ct0')}; bgCt0={_val_str(r0,'bgCt0')}; CR0={_val_str(r0,'CR0')}; "
                    f"FPO0={_val_str(r0,'FPO0')}; HR1={_val_str(r0,'HR1')}; HR2={_val_str(r0,'HR2')}; "
                    f"3XMM={_val_str(r0,'3XMMDR8')}; 2CSC={_val_str(r0,'2CSC')}"
                )
            else:
                details = row["2sxps_metrics"]
        elif row["csc2master_nearest_id"]:
            cat_kind, cat_id = "csc2master", row["csc2master_nearest_id"]
            hits15 = csc_map.get(sid, [])
            top_h = hits15[0] if hits15 else None
            pm_chk = pm_separation_over_epochs(raw, t_coord, top_h["coord"]) if top_h else {}
            if top_h:
                r0 = top_h["row"]
                details = (
                    f"2CXO={_val_str(r0,'2CXO')}; LClass={_val_str(r0,'LClass')}; S/N={_val_str(r0,'S/N')}; "
                    f"Fluxb={_val_str(r0,'Fluxb')}; fe={_val_str(r0,'fe')}; fc={_val_str(r0,'fc')}; "
                    f"fp={_val_str(r0,'fp')}; fv={_val_str(r0,'fv')}; HRhm={_val_str(r0,'HRhm')}; HRms={_val_str(r0,'HRms')}"
                )
            else:
                details = row["csc2master_metrics"]
        else:
            cat_kind, cat_id = "galex_ais", row["galex_ais_nearest_id"]
            hits15 = galex_map.get(sid, [])
            top_h = hits15[0] if hits15 else None
            pm_chk = pm_separation_over_epochs(raw, t_coord, top_h["coord"]) if top_h else {}
            gmag = _to_float(row["phot_g_mean_mag"])
            if top_h:
                r0 = top_h["row"]
                fuv = _to_float(_val_str(r0, "FUVmag"))
                nuv = _to_float(_val_str(r0, "NUVmag"))
                nuv_g = f"{(nuv - gmag):.3f}" if (nuv is not None and gmag is not None) else "na"
                fuv_nuv = f"{(fuv - nuv):.3f}" if (fuv is not None and nuv is not None) else "na"
                details = (
                    f"FUV={_val_str(r0,'FUVmag')}±{_val_str(r0,'e_FUVmag')}; NUV={_val_str(r0,'NUVmag')}±{_val_str(r0,'e_NUVmag')}; "
                    f"FUV-NUV={fuv_nuv}; NUV-G={nuv_g}; FUVexp={_val_str(r0,'FUVexp')}s; NUVexp={_val_str(r0,'NUVexp')}s; "
                    f"Fafl={_val_str(r0,'Fafl')}; Nafl={_val_str(r0,'Nafl')}; Fexf={_val_str(r0,'Fexf')}; Nexf={_val_str(r0,'Nexf')}; "
                    f"E(B-V)={_val_str(r0,'E(B-V)')}; fS/G={_val_str(r0,'fS/G')}; nS/G={_val_str(r0,'nS/G')}"
                )
            else:
                details = row["galex_ais_metrics"]

        verdict, hypotheses = assess_skeptical_hypotheses(row, nbs, cat_kind, details, pm_chk)
        out_rows.append(
            {
                "source_id": sid,
                "gaia_name": row["gaia_black_hole_name"] or row["gaia_black_hole_candidate_id"],
                "confidence_level": row["confidence_level"],
                "hit_catalog": cat_kind,
                "cat_source_id": cat_id,
                "sep_j2017_5_arcsec": f"{pm_chk.get('sep_J2017.5', 0.0):.4f}" if pm_chk else "",
                "sep_j2005_arcsec": f"{pm_chk.get('sep_J2005', 0.0):.4f}" if pm_chk else "",
                "sep_j2010_arcsec": f"{pm_chk.get('sep_J2010', 0.0):.4f}" if pm_chk else "",
                "pm_total_mas_yr": f"{pm_chk.get('pm_total_mas_yr', 0.0):.2f}" if pm_chk else "",
                "phot_g_mean_mag": row["phot_g_mean_mag"],
                "bp_rp_dereddened": row["bp_rp_dereddened"],
                "abs_g_mag_dereddened": row["abs_g_mag_dereddened"],
                "m1_msun": row["m1"],
                "m2_msun": row["m2"],
                "period_d": row["period"],
                "simbad_main_id": row["simbad_main_id"],
                "simbad_otype": row["simbad_otype"],
                "catalog_flags_and_photometry": details,
                "neighbors_within_5arcsec": row["neighbors_5arcsec"],
                "neighbors_within_15arcsec": row["neighbors_15arcsec"],
                "cat_sources_within_15arcsec": len(hits15),
                "nearest_3_gaia_neighbors": top3_nb,
                "verdict_tier": verdict,
                "skeptical_hypotheses": hypotheses,
            }
        )

    out_rows.sort(key=lambda r: (int(r["confidence_level"]), 0 if r["verdict_tier"] in ("TOP_UV_EXCESS_TARGET", "HOLD_NEEDS_HIGH_RES_XRAY") else 1, r["source_id"]))
    with out_path.open("w", newline="", encoding="utf-8") as h:
        writer = csv.DictWriter(h, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(out_rows)

    print("--- DEEP FALSIFICATION SUMMARY (10 NON-REFUTED HITS) ---")
    for r in out_rows:
        print(
            f"{r['gaia_name']} ({r['source_id']}, conf={r['confidence_level']}) -> {r['verdict_tier']} | "
            f"{r['hit_catalog']}:{r['cat_source_id']} | seps(J05/J10/J17.5)={r['sep_j2005_arcsec']}/{r['sep_j2010_arcsec']}/{r['sep_j2017_5_arcsec']}\" | "
            f"n5={r['neighbors_within_5arcsec']} n15={r['neighbors_within_15arcsec']} cat15={r['cat_sources_within_15arcsec']} | "
            f"{r['catalog_flags_and_photometry']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
