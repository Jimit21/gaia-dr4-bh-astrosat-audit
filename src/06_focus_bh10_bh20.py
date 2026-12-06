from __future__ import annotations

import csv
import io
import json
import math
import re
import time
import urllib.parse
import urllib.request
import warnings
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.utils.exceptions import AstropyWarning
from astroquery.simbad import Simbad
from astroquery.simbad import conf as simbad_conf
from astroquery.vizier import Vizier
from erfa import ErfaWarning

warnings.filterwarnings("ignore", category=ErfaWarning)
warnings.filterwarnings("ignore", category=AstropyWarning)

TAP_SYNC_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER_SERVER = "vizier.cfa.harvard.edu"
SIMBAD_SERVER = "simbad.idia.ac.za"
SEARCH_RADIUS_ARCSEC = 15.0
PC_TO_CM = 3.085677581491367e18

TARGET_IDS = ("2047645660063606144", "4794771545020267136")

CATALOG_QUERIES: tuple[tuple[str, str, str, str], ...] = (
    ("2sxps", "IX/58/2sxps", "RAJ2000", "DEJ2000"),
    ("galex_ais", "II/335/galex_ais", "RAJ2000", "DEJ2000"),
    ("twomass", "II/246/out", "RAJ2000", "DEJ2000"),
    ("allwise", "II/328/allwise", "RAJ2000", "DEJ2000"),
    ("catwise", "II/365/catwise", "RA_ICRS", "DE_ICRS"),
    ("ps1", "II/349/ps1", "RAJ2000", "DEJ2000"),
    ("apass9", "II/336/apass9", "RAJ2000", "DEJ2000"),
    ("smss", "II/358/smss", "RAICRS", "DEICRS"),
)

README_URLS = {
    "2sxps": "https://vizier.cfa.harvard.edu/ftp/cats/IX/58/ReadMe",
    "galex_ais": "https://vizier.cfa.harvard.edu/ftp/cats/II/335/ReadMe",
}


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


def _clean_row_dict(row: Any) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for col in row.colnames:
        val = row[col]
        if val is None or np.ma.is_masked(val):
            continue
        if isinstance(val, (np.floating, float)):
            fval = float(val)
            if math.isfinite(fval):
                out[col] = fval
        elif isinstance(val, (np.integer, int)):
            out[col] = int(val)
        else:
            sval = str(val).strip()
            if sval != "" and sval != "--":
                out[col] = sval
    return out


def run_gaia_tap(adql: str, timeout: int = 60, retries: int = 3) -> list[dict[str, str]]:
    """Run an indexed ADQL query against ESA Gaia DR4 TAP."""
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
                "User-Agent": "gaia-dr4-bh-phase6-focus/1.0",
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


def fetch_readme_note(url: str, patterns: tuple[str, ...]) -> dict[str, str]:
    """Fetch a VizieR ReadMe and extract matching Note sections verbatim."""
    txt = urllib.request.urlopen(url, timeout=30).read().decode(errors="ignore")
    notes: dict[str, str] = {}
    for pat in patterns:
        m = re.search(pat, txt, flags=re.DOTALL | re.MULTILINE)
        if m:
            notes[pat[:24]] = "\n".join(line.rstrip() for line in m.group(0).splitlines()[:35])
    return notes


def query_simbad_cone(coord: SkyCoord, radius_arcsec: float = SEARCH_RADIUS_ARCSEC) -> list[dict[str, Any]]:
    """Query SIMBAD within radius_arcsec around one target."""
    simbad_conf.server = SIMBAD_SERVER
    simbad_conf.timeout = 30
    simbad = Simbad()
    simbad.add_votable_fields("otype", "ids")
    res = simbad.query_region(coord, radius=radius_arcsec * u.arcsec)
    if res is None or len(res) == 0:
        return []
    out = []
    for row in res:
        sc = SkyCoord(ra=float(row["ra"]) * u.deg, dec=float(row["dec"]) * u.deg, frame="icrs")
        d = _clean_row_dict(row)
        d["sep_j2017_5_arcsec"] = round(float(coord.separation(sc).to_value(u.arcsec)), 4)
        out.append(d)
    out.sort(key=lambda x: x["sep_j2017_5_arcsec"])
    return out


def query_vizier_for_target(coord: SkyCoord, cat_key: str, viz_id: str, ra_col: str, dec_col: str) -> list[dict[str, Any]]:
    """Query one VizieR catalog within SEARCH_RADIUS_ARCSEC using columns=['**']."""
    vizier = Vizier(vizier_server=VIZIER_SERVER, columns=["**"], row_limit=-1, timeout=60)
    try:
        res = vizier.query_region(coord, radius=SEARCH_RADIUS_ARCSEC * u.arcsec, catalog=viz_id)
    except Exception as exc:
        return [{"query_error": f"{type(exc).__name__}: {exc}"}]
    if not res or len(res) == 0:
        return []
    tbl = res[0]
    if ra_col not in tbl.colnames or dec_col not in tbl.colnames:
        # Fallback to generic VizieR coordinates if column names differ
        ra_col = "_RAJ2000" if "_RAJ2000" in tbl.colnames else ra_col
        dec_col = "_DEJ2000" if "_DEJ2000" in tbl.colnames else dec_col
    hits = []
    for row in tbl:
        ra_v = _to_float(row[ra_col].to_value(u.deg) if hasattr(row[ra_col], "to_value") else row[ra_col])
        dec_v = _to_float(row[dec_col].to_value(u.deg) if hasattr(row[dec_col], "to_value") else row[dec_col])
        if ra_v is None or dec_v is None:
            continue
        sep = float(coord.separation(SkyCoord(ra=ra_v * u.deg, dec=dec_v * u.deg, frame="icrs")).to_value(u.arcsec))
        d = _clean_row_dict(row)
        d["sep_j2017_5_arcsec"] = round(sep, 4)
        hits.append(d)
    hits.sort(key=lambda x: x["sep_j2017_5_arcsec"])
    return hits


def decode_galex_flags(row: dict[str, Any]) -> dict[str, Any]:
    """Decode GALEX AIS artifact/extraction flags (Bianchi et al. 2017 / MAST bitmasks)."""
    nafl = int(row.get("Nafl", 0) or 0)
    fafl = int(row.get("Fafl", 0) or 0)
    nexf = int(row.get("Nexf", 0) or 0)
    fexf = int(row.get("Fexf", 0) or 0)

    # Standard GALEX artifact bit definitions (bits 0..9 in II/335)
    artifact_bits = {
        1: "edge (detector edge/window reflection, bit 0 = 1)",
        2: "window_reflection (bit 1 = 2)",
        4: "dichroic_reflection (bit 2 = 4)",
        8: "varpix (variable/hot pixel, bit 3 = 8)",
        16: "brtedge (bright star near edge, bit 4 = 16)",
        32: "ghost (optical ghost, bit 5 = 32)",
        64: "halo (bright star halo, bit 6 = 64)",
        128: "hotspot (detector hotspot, bit 7 = 128)",
        256: "mask (masked pixel, bit 8 = 256)",
        512: "rim (detector rim, bit 9 = 512)",
    }

    def _decode_bits(val: int) -> list[str]:
        return [desc for bit, desc in artifact_bits.items() if val & bit]

    return {
        "Fafl": fafl,
        "Fafl_decoded": _decode_bits(fafl) or ["0 (no FUV artifact flags)"],
        "Nafl": nafl,
        "Nafl_decoded": _decode_bits(nafl) or ["0 (no NUV artifact flags)"],
        "Fexf": fexf,
        "Nexf": nexf,
        "Fexf_note": "0 = clean SExtractor FUV extraction" if fexf == 0 else f"nonzero Fexf={fexf}",
        "Nexf_note": "0 = clean SExtractor NUV extraction" if nexf == 0 else f"nonzero Nexf={nexf}",
        "r_fov_deg": row.get("r.fov"),
        "FUVexp_s": row.get("FUVexp"),
        "NUVexp_s": row.get("NUVexp"),
        "fS_G": row.get("fS/G"),
        "nS_G": row.get("nS/G"),
        "E_B_V": row.get("E(B-V)"),
        "chkf": row.get("chkf"),
        "Obs": row.get("Obs"),
        "sv": row.get("sv"),
        "tile": row.get("tile"),
        "img": row.get("img"),
    }


def decode_2sxps_flags(row: dict[str, Any]) -> dict[str, Any]:
    """Decode Swift 2SXPS detection/warning/count fields."""
    det = row.get("Det")
    det0 = row.get("Det0")
    det1 = row.get("Det1")
    det2 = row.get("Det2")
    det3 = row.get("Det3")
    ct0 = _to_float(row.get("Ct0"))
    bg0 = _to_float(row.get("bgCt0"))
    net_ct0 = round(ct0 - bg0, 2) if (ct0 is not None and bg0 is not None) else None
    snr_poisson = round((ct0 - bg0) / math.sqrt(ct0), 2) if (ct0 and bg0 is not None and ct0 > 0) else None
    return {
        "IAUName": row.get("IAUName"),
        "Det": det,
        "Det_meaning": "Det=0 in 2SXPS DetFlag means 'Good' (highest reliability point-source detection flag; 1=Reasonable, 2=Poor; bit/field flags indicate quality, NOT zero photons).",
        "Det_subbands": {"Det0_total": det0, "Det1_soft": det1, "Det2_med": det2, "Det3_hard": det3},
        "Warning": row.get("Warning"),
        "NObs": row.get("NObs"),
        "NDet": row.get("NDet"),
        "NBest": row.get("NBest"),
        "t_exp_s": row.get("t.exp"),
        "t_start1": row.get("t.start1"),
        "t_stop1": row.get("t.stop1"),
        "Ct0_total_counts": ct0,
        "bgCt0_expected_bg_counts": bg0,
        "net_counts_Ct0_minus_bgCt0": net_ct0,
        "approx_poisson_snr": snr_poisson,
        "CR0_ct_per_s": row.get("CR0"),
        "FPO0_erg_cm2_s": row.get("FPO0"),
        "FPU0_erg_cm2_s_unabs": row.get("FPU0"),
        "FUL0_ct_per_s_3sig_ul": row.get("FUL0"),
        "HR1": row.get("HR1"),
        "HR2": row.get("HR2"),
        "Err90_arcsec": row.get("Err90"),
        "Nearest_arcsec_in_2SXPS": row.get("Nearest") if "Nearest" in row else row.get("DNN"),
        "Pcst0_variability_prob": row.get("Pcst0"),
        "NHg_cm2": row.get("NHg"),
    }


def compute_distance_and_luminosity(gaia_src: dict[str, Any], fpo0: float | None = None, fuv: float | None = None, nuv: float | None = None, ebv: float | None = None) -> dict[str, Any]:
    """Compute naive parallax distance and derived X-ray/UV absolute quantities."""
    plx = _to_float(gaia_src.get("parallax"))
    plx_err = _to_float(gaia_src.get("parallax_error"))
    if not plx or plx <= 0:
        return {}
    dist_pc = 1000.0 / plx
    dist_cm = dist_pc * PC_TO_CM
    out: dict[str, Any] = {
        "parallax_mas": round(plx, 4),
        "parallax_error_mas": round(plx_err, 4) if plx_err else None,
        "parallax_snr": round(plx / plx_err, 2) if plx_err else None,
        "naive_distance_pc": round(dist_pc, 1),
        "naive_distance_kpc": round(dist_pc / 1000.0, 3),
    }
    if fpo0 is not None:
        lx = 4.0 * math.pi * (dist_cm**2) * fpo0
        out["Lx_0p3_10keV_erg_s"] = float(f"{lx:.3e}")
    dm = 5.0 * math.log10(dist_pc) - 5.0
    if fuv is not None:
        # Cardelli/Bianchi typical GALEX extinction A_FUV ~ 8.24 * E(B-V), A_NUV ~ 8.20 * E(B-V)
        afuv = 8.24 * ebv if ebv is not None else 0.0
        out["M_FUV_abs_dereddened"] = round(fuv - dm - afuv, 3)
    if nuv is not None:
        anuv = 8.20 * ebv if ebv is not None else 0.0
        out["M_NUV_abs_dereddened"] = round(nuv - dm - anuv, 3)
    return out


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    audit_path = root / "outputs" / "hit_audit.csv"
    top_fals_path = root / "outputs" / "top_hits_falsification.csv"
    json_out = root / "outputs" / "bh10_bh20_deep_audit.json"
    csv_out = root / "outputs" / "bh10_bh20_summary.csv"

    with audit_path.open(newline="", encoding="utf-8-sig") as h:
        audit_by_id = {r["source_id"].strip(): r for r in csv.DictReader(h)}
    with top_fals_path.open(newline="", encoding="utf-8-sig") as h:
        fals_by_id = {r["source_id"].strip(): r for r in csv.DictReader(h)}

    # 1. Targeted Gaia DR4 queries for the 2 sources + their 15" neighbors
    gaia_src_adql = f"SELECT * FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(TARGET_IDS)})"
    bh_orbit_adql = f"SELECT * FROM gaiadr4.bh_two_body_orbit WHERE source_id IN ({','.join(TARGET_IDS)})"
    gaia_src_rows = {r["source_id"].strip(): r for r in run_gaia_tap(gaia_src_adql)}
    bh_orbit_rows = {r["source_id"].strip(): r for r in run_gaia_tap(bh_orbit_adql)}

    # 2. Fetch official VizieR ReadMe excerpts for flag verification
    readme_excerpts = {
        "2sxps": fetch_readme_note(
            README_URLS["2sxps"],
            (r"Note \(3\):.*?(?=\nNote |\nByte-by-byte|\Z)", r"Note \(5\):.*?(?=\nNote |\nByte-by-byte|\Z)"),
        ),
        "galex_ais": fetch_readme_note(
            README_URLS["galex_ais"],
            (r"Note \(G1\):.*?(?=\nNote |\n---|\Z)", r"Fafl.*?\n.*?\n.*?\n"),
        ),
    }

    report: dict[str, Any] = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "targets": {},
        "readme_excerpts": readme_excerpts,
    }
    summary_csv_rows: list[dict[str, Any]] = []

    for sid in TARGET_IDS:
        arow = audit_by_id[sid]
        frow = fals_by_id[sid]
        gsrc = gaia_src_rows[sid]
        borb = bh_orbit_rows[sid]
        coord = SkyCoord(ra=float(gsrc["ra"]) * u.deg, dec=float(gsrc["dec"]) * u.deg, frame="icrs")

        # 15" Gaia DR4 neighbors
        nb_adql = (
            "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, "
            "phot_g_mean_mag, bp_rp, ruwe, teff "
            f"FROM gaiadr4.gaia_source WHERE CONTAINS(POINT('ICRS', ra, dec), "
            f"CIRCLE('ICRS', {coord.ra.deg:.7f}, {coord.dec.deg:.7f}, {SEARCH_RADIUS_ARCSEC / 3600.0:.6f}))=1"
        )
        nb_pool = run_gaia_tap(nb_adql)
        neighbors_15 = []
        for nb in nb_pool:
            nsid = nb["source_id"].strip()
            if nsid == sid:
                continue
            nsc = SkyCoord(ra=float(nb["ra"]) * u.deg, dec=float(nb["dec"]) * u.deg, frame="icrs")
            neighbors_15.append(
                {
                    "source_id": nsid,
                    "sep_arcsec": round(float(coord.separation(nsc).to_value(u.arcsec)), 4),
                    "phot_g_mean_mag": _to_float(nb.get("phot_g_mean_mag")),
                    "bp_rp": _to_float(nb.get("bp_rp")),
                    "parallax": _to_float(nb.get("parallax")),
                    "ruwe": _to_float(nb.get("ruwe")),
                    "teff": _to_float(nb.get("teff")),
                }
            )
        neighbors_15.sort(key=lambda x: x["sep_arcsec"])

        simbad_15 = query_simbad_cone(coord, SEARCH_RADIUS_ARCSEC)
        vizier_results: dict[str, list[dict[str, Any]]] = {}
        for ckey, viz_id, rcol, dcol in CATALOG_QUERIES:
            vizier_results[ckey] = query_vizier_for_target(coord, ckey, viz_id, rcol, dcol)
            time.sleep(0.1)

        # Decode specific primary hit & compute physical quantities
        decoded_flags: dict[str, Any] = {}
        derived_physics: dict[str, Any] = {}
        if sid == "2047645660063606144":  # Gaia-BH10
            sxps_hits = [h for h in vizier_results["2sxps"] if "query_error" not in h]
            if sxps_hits:
                decoded_flags["2sxps"] = decode_2sxps_flags(sxps_hits[0])
                fpo0 = _to_float(sxps_hits[0].get("FPO0"))
                derived_physics = compute_distance_and_luminosity(gsrc, fpo0=fpo0)
            interpretation = (
                "Primary is an sdB star (G=16.44, Teff="
                f"{gsrc.get('teff') or 'na'}, BP-RP_0={borb.get('bp_rp_dereddened')}, M_G0={borb.get('abs_g_mag_dereddened')}, "
                f"m1={borb.get('m1')} Msun) orbiting an m2={borb.get('m2')} Msun dark companion (P={borb.get('period')} d). "
                "Swift 2SXPS J195054.5+354149 has Det=0 ('Good' quality flag), Ct0=23 vs bgCt0=9.62, NDet=2/12 visits, "
                "and FPO0=3.39e-14 erg/s/cm2 -> L_X ~ 2.8e31 erg/s at d~2.6 kpc (very faint/quiescent). "
                "Alternative non-BH-accretion explanations: (1) low-level sdB wind/magnetic/coronal X-rays; "
                "(2) unresolved active late-type companion or background AGN/neighbor inside Swift-XRT's ~18\" HPD PSF "
                "(1 Gaia star at 4.62\" G=20.24; 16 Gaia stars within 15\", plus 2MASS/PS1/CatWISE optical-IR context)."
            )
        else:  # Gaia-BH20
            galex_hits = [h for h in vizier_results["galex_ais"] if "query_error" not in h]
            if galex_hits:
                gh = galex_hits[0]
                decoded_flags["galex_ais"] = decode_galex_flags(gh)
                fuv = _to_float(gh.get("FUVmag"))
                nuv = _to_float(gh.get("NUVmag"))
                ebv = _to_float(gh.get("E(B-V)"))
                derived_physics = compute_distance_and_luminosity(gsrc, fuv=fuv, nuv=nuv, ebv=ebv)
                if fuv is not None and nuv is not None:
                    gmag = _to_float(gsrc.get("phot_g_mean_mag"))
                    derived_physics["FUV_minus_NUV_obs"] = round(fuv - nuv, 3)
                    derived_physics["NUV_minus_G_obs"] = round(nuv - gmag, 3) if gmag else None
                    derived_physics["FUV_minus_G_obs"] = round(fuv - gmag, 3) if gmag else None
            interpretation = (
                "Primary is a cool low-extinction main-sequence star (G=16.37, BP-RP_0=0.95, M_G0=5.96, "
                f"Teff={gsrc.get('teff') or 'na'}, m1={borb.get('m1')} Msun) orbiting an m2={borb.get('m2')} Msun companion (P={borb.get('period')} d). "
                "GALEX J055424.9-483156 shows FUV=19.125±0.131 and NUV=19.369±0.099 (FUV-NUV=-0.244, NUV-G=2.994, "
                "point-like fS/G=0.984, nS/G=0.983) at 0.32\" with 0 Gaia neighbors <5\". "
                "At d~1.30 kpc (plx=0.770 mas), M_FUV~8.0 and M_NUV~8.3 (with FUV-NUV=-0.24) match a hot (~20,000-30,000 K) white dwarf companion "
                "OR weak accretion/flare OR an unresolved G>21 background QSO inside the 4.5\" GALEX PSF; "
                "critical caveat: Nafl=1 (bit 0 = detector edge/window reflection near source) in a single 108 s AIS visit must be checked on raw GALEX tiles."
            )

        # Compact nearest-hit summary for optical/IR bands
        band_summary = {}
        for ckey in ("twomass", "allwise", "catwise", "ps1", "apass9", "smss"):
            valid = [h for h in vizier_results[ckey] if "query_error" not in h]
            band_summary[ckey] = valid[0] if valid else None

        target_name = borb.get("gaia_black_hole_name") or arow["gaia_black_hole_name"]
        report["targets"][sid] = {
            "name": target_name,
            "gaia_dr4_orbit": {k: v for k, v in borb.items() if v != ""},
            "gaia_dr4_source": {
                k: gsrc[k]
                for k in (
                    "source_id", "ra", "dec", "parallax", "parallax_error", "parallax_over_error",
                    "pm", "pmra", "pmra_error", "pmdec", "pmdec_error", "ruwe",
                    "astrometric_excess_noise", "ipd_frac_multi_peak", "phot_g_mean_mag",
                    "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp", "radial_velocity",
                    "radial_velocity_error", "phot_variable_flag", "teff", "logg", "mh", "ag", "ebpminrp",
                )
                if k in gsrc and gsrc[k] != ""
            },
            "existing_audit_verdict": frow["verdict_tier"],
            "simbad_within_15arcsec": simbad_15,
            "gaia_neighbors_within_15arcsec_count": len(neighbors_15),
            "gaia_neighbors_within_15arcsec": neighbors_15,
            "vizier_hits_within_15arcsec": vizier_results,
            "nearest_optical_ir_summary": band_summary,
            "decoded_flags": decoded_flags,
            "derived_physics": derived_physics,
            "skeptical_interpretation": interpretation,
        }

        summary_csv_rows.append(
            {
                "source_id": sid,
                "name": target_name,
                "confidence_level": borb.get("confidence_level", ""),
                "m1_msun": borb.get("m1", ""),
                "m2_msun": borb.get("m2", ""),
                "period_d": borb.get("period", ""),
                "parallax_mas": gsrc.get("parallax", ""),
                "parallax_error_mas": gsrc.get("parallax_error", ""),
                "naive_dist_pc": derived_physics.get("naive_distance_pc", ""),
                "phot_g_mean_mag": gsrc.get("phot_g_mean_mag", ""),
                "phot_bp_mean_mag": gsrc.get("phot_bp_mean_mag", ""),
                "phot_rp_mean_mag": gsrc.get("phot_rp_mean_mag", ""),
                "bp_rp": gsrc.get("bp_rp", ""),
                "teff_gaia": gsrc.get("teff", ""),
                "logg_gaia": gsrc.get("logg", ""),
                "ruwe": gsrc.get("ruwe", ""),
                "twomass_j_h_k": (
                    f"{band_summary['twomass'].get('Jmag','')}/{band_summary['twomass'].get('Hmag','')}/{band_summary['twomass'].get('Kmag','')} (Q={band_summary['twomass'].get('Qflg','')},C={band_summary['twomass'].get('Cflg','')})"
                    if band_summary["twomass"] else ""
                ),
                "catwise_w1_w2": (
                    f"{band_summary['catwise'].get('W1mproPM','')}/{band_summary['catwise'].get('W2mproPM','')}"
                    if band_summary["catwise"] else ""
                ),
                "ps1_g_r_i": (
                    f"{band_summary['ps1'].get('gmag','')}/{band_summary['ps1'].get('rmag','')}/{band_summary['ps1'].get('imag','')}"
                    if band_summary["ps1"] else ""
                ),
                "smss_u_g_r_i": (
                    f"{band_summary['smss'].get('uPSF','')}/{band_summary['smss'].get('gPSF','')}/{band_summary['smss'].get('rPSF','')}/{band_summary['smss'].get('iPSF','')}"
                    if band_summary["smss"] else ""
                ),
                "primary_high_energy_or_uv_hit": (
                    f"2SXPS:{decoded_flags['2sxps']['IAUName']} (Det={decoded_flags['2sxps']['Det']}, Det1/2/3={decoded_flags['2sxps']['Det_subbands']['Det1_soft']}/{decoded_flags['2sxps']['Det_subbands']['Det2_med']}/{decoded_flags['2sxps']['Det_subbands']['Det3_hard']}, NDet={decoded_flags['2sxps']['NDet']}/{decoded_flags['2sxps']['NObs']}, Ct0={decoded_flags['2sxps']['Ct0_total_counts']}, bgCt0={decoded_flags['2sxps']['bgCt0_expected_bg_counts']}, Pcst0={decoded_flags['2sxps']['Pcst0_variability_prob']}, FPO0={decoded_flags['2sxps']['FPO0_erg_cm2_s']})"
                    if "2sxps" in decoded_flags
                    else f"GALEX:FUV={decoded_flags['galex_ais'].get('FUVexp_s')}s FUVmag={vizier_results['galex_ais'][0].get('FUVmag')}, NUVmag={vizier_results['galex_ais'][0].get('NUVmag')}, Nafl={decoded_flags['galex_ais']['Nafl']}"
                ),
                "derived_luminosity_or_abs_uv": json.dumps(derived_physics),
                "gaia_neighbors_15arcsec": len(neighbors_15),
                "simbad_15arcsec_count": len(simbad_15),
                "skeptical_interpretation": interpretation,
            }
        )

    json_out.write_text(json.dumps(report, indent=2), encoding="utf-8")
    with csv_out.open("w", newline="", encoding="utf-8") as h:
        writer = csv.DictWriter(h, fieldnames=list(summary_csv_rows[0].keys()))
        writer.writeheader()
        writer.writerows(summary_csv_rows)

    for r in summary_csv_rows:
        print(f"=== {r['name']} ({r['source_id']}) ===")
        print(f"  Gaia: d={r['naive_dist_pc']} pc (plx={r['parallax_mas']}±{r['parallax_error_mas']}), G={r['phot_g_mean_mag']}, BP-RP={r['bp_rp']}, Teff={r['teff_gaia']}, RUWE={r['ruwe']}")
        print(f"  Opt/IR: 2MASS(J/H/K)={r['twomass_j_h_k']} | CatWISE(W1/W2)={r['catwise_w1_w2']} | PS1(g/r/i)={r['ps1_g_r_i']} | SMSS(u/g/r/i)={r['smss_u_g_r_i']}")
        print(f"  Hit & Flags: {r['primary_high_energy_or_uv_hit']}")
        print(f"  Physics: {r['derived_luminosity_or_abs_uv']}")
        print(f"  15\" context: Gaia_nb={r['gaia_neighbors_15arcsec']}, SIMBAD={r['simbad_15arcsec_count']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
