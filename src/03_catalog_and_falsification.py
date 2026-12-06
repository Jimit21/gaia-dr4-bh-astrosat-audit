from __future__ import annotations

import csv
import json
import math
import sys
import time
import warnings
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.utils.exceptions import AstropyWarning
from astroquery.simbad import Simbad
from astroquery.simbad import conf as simbad_conf
from astroquery.vizier import Vizier
from erfa import ErfaWarning

warnings.filterwarnings("ignore", category=ErfaWarning)
warnings.filterwarnings("ignore", category=AstropyWarning)

GAIA_DR4_REF_EPOCH_JYEAR = 2017.5
SIMBAD_SERVERS = ("simbad.idia.ac.za", "simbad.harvard.edu", "simbad.cds.unistra.fr")
VIZIER_SERVERS = ("vizier.cfa.harvard.edu", "vizier.cds.unistra.fr")
SIMBAD_MATCH_RADIUS_ARCSEC = 5.0
CONE_RADIUS_ARCSEC = 150.0
SHIFTED_ANNULUS_ARCSEC = (30.0, 120.0)
N_SHIFTED_TRIALS = 1000
RANDOM_SEED = 20261206


@dataclass(frozen=True)
class CatalogSpec:
    """Configuration for one VizieR UV or X-ray catalog check."""

    key: str
    vizier_id: str
    domain: str
    ra_col: str
    dec_col: str
    id_col: str
    metric_cols: tuple[str, ...]
    match_radius_arcsec: float
    epoch_kind: str  # "mjd_range", "iso_range", "mjd_single", "date_time_pair", or "none"
    epoch_cols: tuple[str, ...]
    epoch_note: str


CATALOG_SPECS: tuple[CatalogSpec, ...] = (
    CatalogSpec(
        key="uvit_dr1",
        vizier_id="J/ApJS/275/34/uvit_dr1",
        domain="UV",
        ra_col="RAJ2000",
        dec_col="DEJ2000",
        id_col="UID",
        metric_cols=("Filter", "AUTOmag", "e_AUTOmag", "PIDTID"),
        match_radius_arcsec=3.0,
        epoch_kind="none",
        epoch_cols=(),
        epoch_note="Missing per-row observation epoch in VizieR UVIT DR1; matched at Gaia J2017.5.",
    ),
    CatalogSpec(
        key="galex_ais",
        vizier_id="II/335/galex_ais",
        domain="UV",
        ra_col="RAJ2000",
        dec_col="DEJ2000",
        id_col="Name",
        metric_cols=("FUVmag", "e_FUVmag", "NUVmag", "e_NUVmag"),
        match_radius_arcsec=3.0,
        epoch_kind="none",
        epoch_cols=(),
        epoch_note="Missing per-row observation epoch in VizieR GALEX AIS; matched at Gaia J2017.5.",
    ),
    CatalogSpec(
        key="xmm4d13s",
        vizier_id="IX/69/xmm4d13s",
        domain="X-ray",
        ra_col="RA_ICRS",
        dec_col="DE_ICRS",
        id_col="4XMM",
        metric_cols=("Flux8", "e_Flux8", "srcML", "ePos"),
        match_radius_arcsec=5.0,
        epoch_kind="mjd_range",
        epoch_cols=("MJD0", "MJD1"),
        epoch_note="Midpoint of MJD0 and MJD1; Gaia DR4 PM propagated to observation MJD.",
    ),
    CatalogSpec(
        key="2sxps",
        vizier_id="IX/58/2sxps",
        domain="X-ray",
        ra_col="RAJ2000",
        dec_col="DEJ2000",
        id_col="2SXPS",
        metric_cols=("CR0", "FPO0", "Err90", "Det"),
        match_radius_arcsec=5.0,
        epoch_kind="iso_range",
        epoch_cols=("t.start1", "t.stop1"),
        epoch_note="Midpoint of t.start1 and t.stop1; Gaia DR4 PM propagated to observation epoch.",
    ),
    CatalogSpec(
        key="csc2master",
        vizier_id="IX/57/csc2master",
        domain="X-ray",
        ra_col="RAICRS",
        dec_col="DEICRS",
        id_col="2CXO",
        metric_cols=("Fluxb", "S/N", "r0"),
        match_radius_arcsec=3.0,
        epoch_kind="none",
        epoch_cols=(),
        epoch_note="Missing per-row observation epoch in VizieR CSC 2.0 master; matched at Gaia J2017.5.",
    ),
    CatalogSpec(
        key="erass1_m",
        vizier_id="J/A+A/682/A34/erass1-m",
        domain="X-ray",
        ra_col="RA_ICRS",
        dec_col="DE_ICRS",
        id_col="IAUName",
        metric_cols=("MLFlux1", "DetLike0", "posErr"),
        match_radius_arcsec=10.0,
        epoch_kind="mjd_single",
        epoch_cols=("MJD",),
        epoch_note="eRASS1 catalog MJD; Gaia DR4 PM propagated to observation MJD.",
    ),
    CatalogSpec(
        key="cat2rxs",
        vizier_id="J/A+A/588/A103/cat2rxs",
        domain="X-ray",
        ra_col="RAJ2000",
        dec_col="DEJ2000",
        id_col="2RXS",
        metric_cols=("CRate", "e_CRate", "ExiML"),
        match_radius_arcsec=15.0,
        epoch_kind="date_time_pair",
        epoch_cols=("Obs.date1", "Obs.time1", "Obs.date2", "Obs.time2"),
        epoch_note="Midpoint of Obs.date1/Obs.time1 and Obs.date2/Obs.time2 when present; else fallback to J2017.5.",
    ),
)


def _is_masked_or_empty(val: Any) -> bool:
    if val is None or np.ma.is_masked(val):
        return True
    text = str(val).strip()
    return text == "" or text in ("--", "nan", "NaN", "None")


def _safe_float(val: Any) -> float | None:
    if _is_masked_or_empty(val):
        return None
    try:
        num = float(val)
        return num if math.isfinite(num) else None
    except (TypeError, ValueError):
        return None


def _parse_iso_to_mjd(text: str) -> float | None:
    cleaned = text.strip().replace("/", "-")
    if not cleaned:
        return None
    try:
        return float(Time(cleaned, format="isot", scale="utc").mjd)
    except Exception:
        try:
            return float(Time(cleaned, scale="utc").mjd)
        except Exception:
            return None


def extract_row_epoch_mjd(row: Any, spec: CatalogSpec) -> float | None:
    """Return observation midpoint MJD for a VizieR table row, or None if unavailable."""
    if spec.epoch_kind == "mjd_single":
        return _safe_float(row[spec.epoch_cols[0]])
    if spec.epoch_kind == "mjd_range":
        t0 = _safe_float(row[spec.epoch_cols[0]])
        t1 = _safe_float(row[spec.epoch_cols[1]])
        if t0 is not None and t1 is not None:
            return 0.5 * (t0 + t1)
        return t0 if t0 is not None else t1
    if spec.epoch_kind == "iso_range":
        m0 = None if _is_masked_or_empty(row[spec.epoch_cols[0]]) else _parse_iso_to_mjd(str(row[spec.epoch_cols[0]]))
        m1 = None if _is_masked_or_empty(row[spec.epoch_cols[1]]) else _parse_iso_to_mjd(str(row[spec.epoch_cols[1]]))
        if m0 is not None and m1 is not None:
            return 0.5 * (m0 + m1)
        return m0 if m0 is not None else m1
    if spec.epoch_kind == "date_time_pair":
        d1, tm1, d2, tm2 = ("" if _is_masked_or_empty(row[c]) else str(row[c]).strip() for c in spec.epoch_cols)
        m0 = _parse_iso_to_mjd(f"{d1}T{tm1}") if (d1 and tm1) else None
        m1 = _parse_iso_to_mjd(f"{d2}T{tm2}") if (d2 and tm2) else None
        if m0 is not None and m1 is not None:
            return 0.5 * (m0 + m1)
        return m0 if m0 is not None else m1
    return None


def propagate_coord(base_coord: SkyCoord, target_mjd: float | None) -> SkyCoord:
    """Propagate a Gaia SkyCoord (with pm and obstime) to target_mjd, or return base_coord if None."""
    if target_mjd is None:
        return base_coord
    return base_coord.apply_space_motion(new_obstime=Time(target_mjd, format="mjd"))


def query_simbad_all(gaia_coords_j2000: SkyCoord) -> tuple[dict[int, list[dict[str, Any]]], dict[str, Any]]:
    """Query SIMBAD around J2000-propagated Gaia positions using available mirrors."""
    status_info: dict[str, Any] = {"server_used": None, "attempted_errors": {}, "raw_rows": 0}
    simbad_table = None
    for server in SIMBAD_SERVERS:
        try:
            simbad_conf.server = server
            simbad_conf.timeout = 30
            simbad = Simbad()
            simbad.add_votable_fields("otype", "ids")
            chunks = []
            for start in range(0, len(gaia_coords_j2000), 42):
                chunk = gaia_coords_j2000[start : start + 42]
                res = simbad.query_region(chunk, radius=SIMBAD_MATCH_RADIUS_ARCSEC * u.arcsec)
                if res is not None and len(res) > 0:
                    chunks.append(res)
            status_info["server_used"] = server
            if chunks:
                from astropy.table import vstack

                simbad_table = vstack(chunks, join_type="outer", metadata_conflicts="silent")
            break
        except Exception as exc:
            status_info["attempted_errors"][server] = f"{type(exc).__name__}: {str(exc)[:180]}"

    matches: dict[int, list[dict[str, Any]]] = {}
    if simbad_table is None or len(simbad_table) == 0:
        return matches, status_info

    status_info["raw_rows"] = len(simbad_table)
    sim_coords = SkyCoord(ra=simbad_table["ra"], dec=simbad_table["dec"], unit=(u.deg, u.deg), frame="icrs")
    cand_idx, sim_idx, seps, _ = sim_coords.search_around_sky(
        gaia_coords_j2000, SIMBAD_MATCH_RADIUS_ARCSEC * u.arcsec
    )
    for si, ci, sep in zip(sim_idx, cand_idx, seps):
        row = simbad_table[int(si)]
        matches.setdefault(int(ci), []).append(
            {
                "main_id": str(row["main_id"]).strip(),
                "otype": "" if _is_masked_or_empty(row["otype"]) else str(row["otype"]).strip(),
                "ids": "" if _is_masked_or_empty(row["ids"]) else str(row["ids"]).strip(),
                "sep_arcsec": float(sep.to_value(u.arcsec)),
            }
        )
    for ci in matches:
        matches[ci].sort(key=lambda item: item["sep_arcsec"])
    return matches, status_info


def fetch_vizier_cone(gaia_coords: SkyCoord, spec: CatalogSpec) -> tuple[Any, dict[str, Any]]:
    """Fetch all catalog sources within CONE_RADIUS_ARCSEC of any Gaia candidate."""
    query_coords = SkyCoord(ra=gaia_coords.ra, dec=gaia_coords.dec, frame="icrs")
    meta: dict[str, Any] = {"server_used": None, "attempted_errors": {}, "status": "error"}
    chunk_size = 15
    total_chunks = (len(query_coords) + chunk_size - 1) // chunk_size
    for server in VIZIER_SERVERS:
        try:
            # CfA VizieR mirror can silently return 0 rows unless columns=['**'] is used.
            vizier = Vizier(vizier_server=server, columns=["**"], row_limit=-1, timeout=60)
            tables = []
            for chunk_idx, start in enumerate(range(0, len(query_coords), chunk_size), start=1):
                chunk = query_coords[start : start + chunk_size]
                last_exc: Exception | None = None
                for attempt in range(2):
                    try:
                        res = vizier.query_region(
                            chunk, radius=CONE_RADIUS_ARCSEC * u.arcsec, catalog=spec.vizier_id
                        )
                        if res and len(res) > 0:
                            tables.append(res[0])
                        last_exc = None
                        break
                    except Exception as exc:
                        last_exc = exc
                        time.sleep(1.0 * (attempt + 1))
                if last_exc is not None:
                    raise last_exc
                print(
                    f"  [{spec.key}] chunk {chunk_idx}/{total_chunks} ok",
                    file=sys.stderr,
                    flush=True,
                )
                time.sleep(0.05)
            meta["server_used"] = server
            meta["status"] = "ok"
            if not tables:
                return None, meta
            from astropy.table import vstack

            combined = vstack(tables, join_type="outer", metadata_conflicts="silent")
            # Deduplicate overlapping cone hits across targets by coordinates + id
            seen: set[tuple[str, str, str]] = set()
            keep_indices: list[int] = []
            for idx, row in enumerate(combined):
                ra_val = row[spec.ra_col].to_value(u.deg) if hasattr(row[spec.ra_col], "to_value") else float(row[spec.ra_col])
                dec_val = row[spec.dec_col].to_value(u.deg) if hasattr(row[spec.dec_col], "to_value") else float(row[spec.dec_col])
                key = (
                    str(row[spec.id_col]),
                    f"{float(ra_val):.7f}",
                    f"{float(dec_val):.7f}",
                )
                if key not in seen:
                    seen.add(key)
                    keep_indices.append(idx)
            return combined[keep_indices], meta
        except Exception as exc:
            meta["attempted_errors"][server] = f"{type(exc).__name__}: {str(exc)[:180]}"
    return None, meta


def format_metrics(row: Any, spec: CatalogSpec) -> str:
    """Format key flux/magnitude/error columns concisely."""
    parts = []
    for col in spec.metric_cols:
        if col in row.colnames and not _is_masked_or_empty(row[col]):
            parts.append(f"{col}={row[col]}")
    return "; ".join(parts)


def evaluate_catalog(
    gaia_coords: SkyCoord,
    table: Any,
    spec: CatalogSpec,
    rng: np.random.Generator,
) -> tuple[dict[int, list[dict[str, Any]]], dict[str, Any]]:
    """Cross-match candidates against a VizieR cone table with PM propagation and 1,000 shifted-sky trials."""
    if table is None or len(table) == 0:
        return {}, {
            "vizier_id": spec.vizier_id,
            "domain": spec.domain,
            "match_radius_arcsec": spec.match_radius_arcsec,
            "cone_radius_arcsec": CONE_RADIUS_ARCSEC,
            "epoch_available": spec.epoch_kind != "none",
            "epoch_note": spec.epoch_note,
            "cone_sources_fetched": 0,
            "sources_with_epoch": 0,
            "sources_missing_epoch": 0,
            "observed_matched_targets": 0,
            "observed_match_pairs": 0,
            "shifted_sky_mean_matched_targets": 0.0,
            "shifted_sky_std_matched_targets": 0.0,
            "shifted_sky_max_matched_targets": 0,
            "empirical_p_value": 1.0,
        }

    ra_col = table[spec.ra_col]
    dec_col = table[spec.dec_col]
    ra_raw = ra_col.to_value(u.deg) if hasattr(ra_col, "to_value") else ra_col
    dec_raw = dec_col.to_value(u.deg) if hasattr(dec_col, "to_value") else dec_col
    ra_vals = np.asarray(np.ma.filled(ra_raw, np.nan), dtype=float)
    dec_vals = np.asarray(np.ma.filled(dec_raw, np.nan), dtype=float)
    valid_mask = np.isfinite(ra_vals) & np.isfinite(dec_vals)
    if not np.all(valid_mask):
        table = table[valid_mask]
        ra_vals = ra_vals[valid_mask]
        dec_vals = dec_vals[valid_mask]
    cat_coords = SkyCoord(ra=ra_vals * u.deg, dec=dec_vals * u.deg, frame="icrs")
    row_epochs = [extract_row_epoch_mjd(row, spec) for row in table]
    n_with_epoch = sum(ep is not None for ep in row_epochs)
    n_missing_epoch = len(row_epochs) - n_with_epoch

    # Step 1: broad pre-filter at match_radius + 10 arcsec (covers max PM over decades)
    broad_radius = (spec.match_radius_arcsec + 10.0) * u.arcsec
    cand_idx, cat_idx, _, _ = cat_coords.search_around_sky(gaia_coords, broad_radius)

    matches: dict[int, list[dict[str, Any]]] = {}
    for si, ci in zip(cat_idx, cand_idx):
        si_int, ci_int = int(si), int(ci)
        ep_mjd = row_epochs[si_int]
        prop_gaia = propagate_coord(gaia_coords[ci_int], ep_mjd)
        sep_arcsec = float(prop_gaia.separation(cat_coords[si_int]).to_value(u.arcsec))
        if sep_arcsec <= spec.match_radius_arcsec:
            row = table[si_int]
            matches.setdefault(ci_int, []).append(
                {
                    "id": str(row[spec.id_col]).strip(),
                    "sep_arcsec": sep_arcsec,
                    "epoch_mjd": ep_mjd,
                    "pm_applied": ep_mjd is not None,
                    "metrics": format_metrics(row, spec),
                }
            )
    for ci in matches:
        matches[ci].sort(key=lambda item: item["sep_arcsec"])

    observed_matched_targets = len(matches)
    observed_match_pairs = sum(len(v) for v in matches.values())

    # Step 2: 1,000 shifted-sky chance-alignment trials in annulus [30, 120] arcsec
    r_min, r_max = SHIFTED_ANNULUS_ARCSEC
    n_targets = len(gaia_coords)
    pa_rad = rng.uniform(0.0, 2.0 * np.pi, size=(N_SHIFTED_TRIALS, n_targets))
    r_off = np.sqrt(rng.uniform(r_min**2, r_max**2, size=(N_SHIFTED_TRIALS, n_targets)))
    shift_east = r_off * np.sin(pa_rad)
    shift_north = r_off * np.cos(pa_rad)

    # Pre-index cone sources around each target within 135 arcsec and precompute tangent-plane offsets
    gaia_base_icrs = SkyCoord(ra=gaia_coords.ra, dec=gaia_coords.dec, frame="icrs")
    t_idx, c_idx, _, _ = cat_coords.search_around_sky(
        gaia_base_icrs, (r_max + spec.match_radius_arcsec + 10.0) * u.arcsec
    )
    local_offsets: dict[int, list[tuple[float, float]]] = {}
    for si, ci in zip(c_idx, t_idx):
        si_int, ci_int = int(si), int(ci)
        ep_mjd = row_epochs[si_int]
        if ep_mjd is not None:
            prop_gaia = propagate_coord(gaia_coords[ci_int], ep_mjd)
            prop_icrs = SkyCoord(ra=prop_gaia.ra, dec=prop_gaia.dec, frame="icrs")
        else:
            prop_icrs = gaia_base_icrs[ci_int]
        dlon, dlat = prop_icrs.spherical_offsets_to(cat_coords[si_int])
        local_offsets.setdefault(ci_int, []).append(
            (float(dlon.to_value(u.arcsec)), float(dlat.to_value(u.arcsec)))
        )

    trial_counts = np.zeros(N_SHIFTED_TRIALS, dtype=int)
    for ci, offsets in local_offsets.items():
        ox = np.array([o[0] for o in offsets])[None, :]
        oy = np.array([o[1] for o in offsets])[None, :]
        se = shift_east[:, ci][:, None]
        sn = shift_north[:, ci][:, None]
        seps = np.hypot(ox - se, oy - sn)
        trial_counts += np.any(seps <= spec.match_radius_arcsec, axis=1).astype(int)

    empirical_p = float(np.mean(trial_counts >= observed_matched_targets))
    summary = {
        "vizier_id": spec.vizier_id,
        "domain": spec.domain,
        "match_radius_arcsec": spec.match_radius_arcsec,
        "cone_radius_arcsec": CONE_RADIUS_ARCSEC,
        "epoch_available": n_with_epoch > 0,
        "epoch_note": spec.epoch_note,
        "cone_sources_fetched": int(len(table)),
        "sources_with_epoch": int(n_with_epoch),
        "sources_missing_epoch": int(n_missing_epoch),
        "observed_matched_targets": int(observed_matched_targets),
        "observed_match_pairs": int(observed_match_pairs),
        "shifted_sky_mean_matched_targets": round(float(np.mean(trial_counts)), 4),
        "shifted_sky_std_matched_targets": round(float(np.std(trial_counts)), 4),
        "shifted_sky_max_matched_targets": int(np.max(trial_counts)),
        "empirical_p_value": round(empirical_p, 4),
    }
    return matches, summary


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    input_path = root / "data_raw" / "gaia_dr4_bh_candidates.csv"
    csv_out_path = root / "outputs" / "falsification_results.csv"
    json_out_path = root / "outputs" / "verification_log.json"
    csv_out_path.parent.mkdir(parents=True, exist_ok=True)

    with input_path.open(newline="", encoding="utf-8-sig") as handle:
        candidates = list(csv.DictReader(handle))

    gaia_coords = SkyCoord(
        ra=[float(r["ra"]) for r in candidates] * u.deg,
        dec=[float(r["dec"]) for r in candidates] * u.deg,
        pm_ra_cosdec=[float(r["pmra"]) for r in candidates] * u.mas / u.yr,
        pm_dec=[float(r["pmdec"]) for r in candidates] * u.mas / u.yr,
        obstime=Time(GAIA_DR4_REF_EPOCH_JYEAR, format="jyear"),
        frame="icrs",
    )
    gaia_coords_j2000 = gaia_coords.apply_space_motion(new_obstime=Time(2000.0, format="jyear"))

    print("[SIMBAD] querying...", file=sys.stderr, flush=True)
    simbad_matches, simbad_status = query_simbad_all(gaia_coords_j2000)
    print(f"[SIMBAD] done: server={simbad_status['server_used']}, matches={len(simbad_matches)}", file=sys.stderr, flush=True)

    rng = np.random.default_rng(RANDOM_SEED)
    catalog_matches: dict[str, dict[int, list[dict[str, Any]]]] = {}
    catalog_logs: dict[str, dict[str, Any]] = {}
    missing_epoch_catalogs: list[str] = []

    for spec in CATALOG_SPECS:
        print(f"[{spec.key}] querying VizieR {spec.vizier_id}...", file=sys.stderr, flush=True)
        table, fetch_meta = fetch_vizier_cone(gaia_coords, spec)
        matches, eval_summary = evaluate_catalog(gaia_coords, table, spec, rng)
        print(
            f"[{spec.key}] status={fetch_meta['status']} rows={eval_summary['cone_sources_fetched']} obs={eval_summary['observed_matched_targets']}",
            file=sys.stderr,
            flush=True,
        )
        eval_summary["query_status"] = fetch_meta
        catalog_matches[spec.key] = matches
        catalog_logs[spec.key] = eval_summary
        if not eval_summary["epoch_available"]:
            missing_epoch_catalogs.append(f"{spec.key} ({spec.vizier_id})")

    # Build output CSV rows
    fieldnames = [
        "source_id", "ra_j2017_5", "dec_j2017_5", "pmra_mas_yr", "pmdec_mas_yr", "parallax_mas",
        "ra_j2000_pm", "dec_j2000_pm",
        "simbad_match_count", "simbad_main_id", "simbad_otype", "simbad_sep_arcsec", "simbad_ids",
    ]
    for spec in CATALOG_SPECS:
        fieldnames.extend([
            f"{spec.key}_match_count",
            f"{spec.key}_nearest_id",
            f"{spec.key}_nearest_sep_arcsec",
            f"{spec.key}_epoch_mjd",
            f"{spec.key}_pm_applied",
            f"{spec.key}_metrics",
        ])
    fieldnames.extend(["any_uv_match", "any_xray_match", "falsification_status"])

    out_rows: list[dict[str, Any]] = []
    matched_targets_summary: list[dict[str, Any]] = []
    simbad_otype_counts: dict[str, int] = {}

    for idx, src in enumerate(candidates):
        s_hits = simbad_matches.get(idx, [])
        top_sim = s_hits[0] if s_hits else None
        if top_sim:
            otype_key = top_sim["otype"] or "UNKNOWN"
            simbad_otype_counts[otype_key] = simbad_otype_counts.get(otype_key, 0) + 1

        row_dict: dict[str, Any] = {
            "source_id": src["source_id"],
            "ra_j2017_5": src["ra"],
            "dec_j2017_5": src["dec"],
            "pmra_mas_yr": src["pmra"],
            "pmdec_mas_yr": src["pmdec"],
            "parallax_mas": src["parallax"],
            "ra_j2000_pm": f"{gaia_coords_j2000[idx].ra.deg:.7f}",
            "dec_j2000_pm": f"{gaia_coords_j2000[idx].dec.deg:.7f}",
            "simbad_match_count": len(s_hits),
            "simbad_main_id": top_sim["main_id"] if top_sim else "",
            "simbad_otype": top_sim["otype"] if top_sim else "",
            "simbad_sep_arcsec": f"{top_sim['sep_arcsec']:.4f}" if top_sim else "",
            "simbad_ids": top_sim["ids"] if top_sim else "",
        }

        uv_hits = []
        xray_hits = []
        for spec in CATALOG_SPECS:
            hits = catalog_matches[spec.key].get(idx, [])
            top = hits[0] if hits else None
            row_dict[f"{spec.key}_match_count"] = len(hits)
            row_dict[f"{spec.key}_nearest_id"] = top["id"] if top else ""
            row_dict[f"{spec.key}_nearest_sep_arcsec"] = f"{top['sep_arcsec']:.4f}" if top else ""
            row_dict[f"{spec.key}_epoch_mjd"] = (
                f"{top['epoch_mjd']:.4f}" if (top and top["epoch_mjd"] is not None) else ("missing_epoch" if top else "")
            )
            row_dict[f"{spec.key}_pm_applied"] = str(top["pm_applied"]) if top else ""
            row_dict[f"{spec.key}_metrics"] = top["metrics"] if top else ""
            if top:
                entry = {
                    "catalog": spec.key,
                    "domain": spec.domain,
                    "id": top["id"],
                    "sep_arcsec": round(top["sep_arcsec"], 4),
                    "epoch_mjd": round(top["epoch_mjd"], 4) if top["epoch_mjd"] is not None else None,
                    "pm_applied": top["pm_applied"],
                    "metrics": top["metrics"],
                }
                if spec.domain == "UV":
                    uv_hits.append(entry)
                else:
                    xray_hits.append(entry)

        any_uv = len(uv_hits) > 0
        any_xray = len(xray_hits) > 0
        if any_uv or any_xray:
            status_parts = []
            if any_uv:
                status_parts.append("uv_match")
            if any_xray:
                status_parts.append("xray_match")
            if top_sim:
                status_parts.append(f"simbad:{top_sim['otype'] or 'known'}")
            else:
                status_parts.append("no_simbad_id")
            status = "|".join(status_parts)
            matched_targets_summary.append(
                {
                    "source_id": src["source_id"],
                    "simbad_main_id": top_sim["main_id"] if top_sim else None,
                    "simbad_otype": top_sim["otype"] if top_sim else None,
                    "uv_matches": uv_hits,
                    "xray_matches": xray_hits,
                }
            )
        else:
            status = "no_uv_xray_match|simbad_known" if top_sim else "no_uv_xray_match|no_simbad"

        row_dict["any_uv_match"] = str(any_uv)
        row_dict["any_xray_match"] = str(any_xray)
        row_dict["falsification_status"] = status
        out_rows.append(row_dict)

    with csv_out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(out_rows)

    log_payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "input_file": str(input_path.relative_to(root)),
        "target_count": len(candidates),
        "gaia_dr4_ref_epoch_jyear": GAIA_DR4_REF_EPOCH_JYEAR,
        "shifted_sky_trials": N_SHIFTED_TRIALS,
        "shifted_annulus_arcsec": list(SHIFTED_ANNULUS_ARCSEC),
        "random_seed": RANDOM_SEED,
        "simbad": {
            "match_radius_arcsec": SIMBAD_MATCH_RADIUS_ARCSEC,
            "epoch_note": "Gaia DR4 coordinates PM-propagated from J2017.5 to SIMBAD J2000.0.",
            "matched_targets": len(simbad_matches),
            "otype_counts": dict(sorted(simbad_otype_counts.items(), key=lambda kv: (-kv[1], kv[0]))),
            **simbad_status,
        },
        "catalogs": catalog_logs,
        "missing_epoch_catalogs": missing_epoch_catalogs,
        "targets_with_any_uv_match": sum(1 for r in out_rows if r["any_uv_match"] == "True"),
        "targets_with_any_xray_match": sum(1 for r in out_rows if r["any_xray_match"] == "True"),
        "matched_targets_summary": matched_targets_summary,
    }
    json_out_path.write_text(json.dumps(log_payload, indent=2), encoding="utf-8")

    # Print ONLY key counts and top rows
    print(f"Targets processed: {len(out_rows)}")
    print(f"SIMBAD (server={simbad_status['server_used']}): {len(simbad_matches)}/{len(out_rows)} matched within {SIMBAD_MATCH_RADIUS_ARCSEC} arcsec (J2000 PM-propagated)")
    for spec in CATALOG_SPECS:
        cl = catalog_logs[spec.key]
        print(
            f"{spec.key} ({spec.domain}, epoch_avail={cl['epoch_available']}): "
            f"obs={cl['observed_matched_targets']}, shifted_mean={cl['shifted_sky_mean_matched_targets']}, "
            f"shifted_max={cl['shifted_sky_max_matched_targets']}, p={cl['empirical_p_value']}"
        )
    print("Top 5 rows (source_id, simbad_main_id, simbad_otype, any_uv_match, any_xray_match, status):")
    for r in out_rows[:5]:
        print(f"{r['source_id']},{r['simbad_main_id']},{r['simbad_otype']},{r['any_uv_match']},{r['any_xray_match']},{r['falsification_status']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
