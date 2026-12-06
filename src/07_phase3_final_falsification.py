from __future__ import annotations

import csv
import json
import math
import warnings
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.utils.exceptions import AstropyWarning
from astroquery.vizier import Vizier
from erfa import ErfaWarning

warnings.filterwarnings("ignore", category=ErfaWarning)
warnings.filterwarnings("ignore", category=AstropyWarning)

VIZIER_SERVER = "vizier.cfa.harvard.edu"
BG_RADIUS_ARCSEC = 300.0
CAT_CHECK_RADIUS_ARCSEC = 15.0

BH10_ID = "2047645660063606144"
BH20_ID = "4794771545020267136"


def _is_present(val: Any) -> bool:
    if val is None or np.ma.is_masked(val):
        return False
    s = str(val).strip()
    return s != "" and s != "--"


def _query_bg_cone(coord: SkyCoord, catalog_id: str, radius_arcsec: float) -> Any:
    vizier = Vizier(vizier_server=VIZIER_SERVER, columns=["**"], row_limit=-1, timeout=45)
    res = vizier.query_region(coord, radius=radius_arcsec * u.arcsec, catalog=catalog_id)
    return res[0] if res and len(res) > 0 else None


def check_catalog_hits(coord: SkyCoord, catalogs: tuple[str, ...], radius_arcsec: float) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for cat in catalogs:
        try:
            tbl = _query_bg_cone(coord, cat, radius_arcsec)
            out[cat] = {"status": "ok", "hits_within_15arcsec": int(len(tbl)) if tbl is not None else 0}
        except Exception as exc:
            out[cat] = {"status": f"error:{type(exc).__name__}", "hits_within_15arcsec": None}
    return out


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    deep_path = root / "outputs" / "bh10_bh20_deep_audit.json"
    verif_path = root / "outputs" / "verification_log.json"
    astrosat_path = root / "outputs" / "astrosat_coverage_summary.csv"
    out_path = root / "outputs" / "phase3_verdict.json"

    deep = json.loads(deep_path.read_text(encoding="utf-8"))
    verif = json.loads(verif_path.read_text(encoding="utf-8"))
    with astrosat_path.open(newline="", encoding="utf-8-sig") as h:
        astrosat_by_id = {r["source_id"].strip(): r for r in csv.DictReader(h)}

    bh10_data = deep["targets"][BH10_ID]
    bh20_data = deep["targets"][BH20_ID]

    bh10_coord = SkyCoord(
        ra=float(bh10_data["gaia_dr4_source"]["ra"]) * u.deg,
        dec=float(bh10_data["gaia_dr4_source"]["dec"]) * u.deg,
        frame="icrs",
    )
    bh20_coord = SkyCoord(
        ra=float(bh20_data["gaia_dr4_source"]["ra"]) * u.deg,
        dec=float(bh20_data["gaia_dr4_source"]["dec"]) * u.deg,
        frame="icrs",
    )

    # Targeted local background density checks (300" cone around each target only)
    sxps_bg_tbl = _query_bg_cone(bh10_coord, "IX/58/2sxps", BG_RADIUS_ARCSEC)
    sxps_total_300 = int(len(sxps_bg_tbl)) if sxps_bg_tbl is not None else 0
    sxps_other_300 = max(0, sxps_total_300 - 1)
    bh10_bg_stats = {
        "cone_radius_arcsec": BG_RADIUS_ARCSEC,
        "total_2sxps_sources": sxps_total_300,
        "background_2sxps_excluding_target": sxps_other_300,
        "expected_chance_inside_err90_3p6arcsec": round(sxps_other_300 * (3.6 / BG_RADIUS_ARCSEC) ** 2, 6),
        "expected_chance_inside_xrt_9arcsec_hpr": round(sxps_other_300 * (9.0 / BG_RADIUS_ARCSEC) ** 2, 6),
        "global_126_target_2sxps_p_value": verif["catalogs"]["2sxps"]["empirical_p_value"],
    }

    galex_bg_tbl = _query_bg_cone(bh20_coord, "II/335/galex_ais", BG_RADIUS_ARCSEC)
    galex_total_300 = int(len(galex_bg_tbl)) if galex_bg_tbl is not None else 0
    galex_other_300 = max(0, galex_total_300 - 1)
    galex_fuv_300 = 0
    galex_nafl_bit0_300 = 0
    if galex_bg_tbl is not None:
        for row in galex_bg_tbl:
            if _is_present(row["FUVmag"]):
                galex_fuv_300 += 1
            if _is_present(row["Nafl"]) and (int(row["Nafl"]) & 1):
                galex_nafl_bit0_300 += 1
    bh20_bg_stats = {
        "cone_radius_arcsec": BG_RADIUS_ARCSEC,
        "total_galex_ais_sources": galex_total_300,
        "background_galex_excluding_target": galex_other_300,
        "fuv_detected_sources_in_300arcsec": galex_fuv_300,
        "sources_with_nafl_bit0_in_300arcsec": galex_nafl_bit0_300,
        "expected_chance_any_galex_inside_0p323arcsec": round(galex_other_300 * (0.3233 / BG_RADIUS_ARCSEC) ** 2, 6),
        "expected_chance_any_galex_inside_4p5arcsec_psf": round(galex_other_300 * (4.5 / BG_RADIUS_ARCSEC) ** 2, 6),
        "expected_chance_fuv_source_inside_4p5arcsec_psf": round(max(0, galex_fuv_300 - 1) * (4.5 / BG_RADIUS_ARCSEC) ** 2, 6),
        "global_126_target_galex_p_value": verif["catalogs"]["galex_ais"]["empirical_p_value"],
    }

    # Targeted external QSO & WD catalog checks within 15"
    bh10_ext = check_catalog_hits(bh10_coord, ("VII/290/catalog", "VII/294/catalog"), CAT_CHECK_RADIUS_ARCSEC)
    bh20_ext = check_catalog_hits(bh20_coord, ("VII/290/catalog", "VII/294/catalog", "J/MNRAS/508/3877/maincat"), CAT_CHECK_RADIUS_ARCSEC)

    sxps_flags = bh10_data["decoded_flags"]["2sxps"]
    galex_flags = bh20_data["decoded_flags"]["galex_ais"]
    bh10_astro = astrosat_by_id[BH10_ID]
    bh20_astro = astrosat_by_id[BH20_ID]

    verdict = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "phase": "Phase 3 Final Skeptical Falsification & Sanity Audit",
        "targets": {
            BH10_ID: {
                "name": "Gaia-BH10",
                "conservative_status": "NOT_CONFIRMED_ACCRETION",
                "confidence_level": int(bh10_data["gaia_dr4_orbit"]["confidence_level"]),
                "key_verified_facts": {
                    "distance_pc": bh10_data["derived_physics"]["naive_distance_pc"],
                    "primary_star": "sdB (Teff=15,027 K, logg=4.62, [M/H]=-1.00, Gaia phot_variable_flag=VARIABLE)",
                    "orbit": "m1=0.45 Msun, m2=8.88 Msun, P=1820.1 d, e=0.146",
                    "xray_match": "2SXPS J195054.5+354149 (sep=0.35\", Det=0 Good, Warning=0.0, NDet=2/12, Ct0=23, bgCt0=9.62, Pcst0=0.793, FPO0=3.39e-14 erg/s/cm2, Lx~2.76e31 erg/s)",
                    "astrosat_uvit_dr1": f"matches={bh10_astro['uvit_dr1_match_count']} (PRADAN={bh10_astro['pradan_http_status']}, UVIT DR1 is partial footprint)",
                    "gaia_neighbors_15arcsec": bh10_data["gaia_neighbors_within_15arcsec_count"],
                    "nearest_gaia_neighbor": "2047645660040685824 at 4.62\" (G=20.24)",
                },
                "local_background_and_catalog_checks": {
                    "swift_2sxps_300arcsec": bh10_bg_stats,
                    "external_qso_15arcsec": bh10_ext,
                },
                "what_is_ruled_out": [
                    "Swift optical loading artifact (2SXPS Warning=0.0).",
                    "Cataloged bright Milliquas QSO within 15\" (0 matches).",
                    "2MASS K-band IR excess claim (K=15.10 has Qflg=ABU upper limit and Cflg=cc0 neighbor confusion; CatWISE W1-W2=-0.016 is flat).",
                    "High-luminosity BH accretion outburst (Lx~2.76e31 erg/s is quiescent/faint, Det1=-1 soft band absorbed by NHg=5.32e21 cm^-2).",
                ],
                "falsification_checklist_not_ruled_out": [
                    {
                        "id": "sdB_wind_or_magnetic_coronal_emission",
                        "status": "NOT_RULED_OUT",
                        "detail": "Visible primary is a VARIABLE 15,027 K sdB star; weak intrinsic wind/coronal or magnetic X-ray emission at Lx~2.8e31 erg/s cannot be ruled out with 23 total photons.",
                    },
                    {
                        "id": "xrt_beam_contaminant_or_faint_agn",
                        "status": "NOT_RULED_OUT",
                        "detail": "Swift-XRT PSF is ~18\" HPD (Err90=3.6\") in a crowded Galactic field (b=+4.62 deg, 16 Gaia stars <15\", 1 at 4.62\"); an optically faint G>21 background AGN or faint coronal neighbor inside the XRT beam is not ruled out.",
                    },
                    {
                        "id": "low_photon_statistics_unconstrained_spectrum",
                        "status": "NOT_RULED_OUT",
                        "detail": f"Only ~13.4 net photons (Ct0={sxps_flags['Ct0_total_counts']} vs bgCt0={sxps_flags['bgCt0_expected_bg_counts']}) detected in 2/12 visits; spectral parameters (Gam1, kTAH) are unconstrained and 3XMM/2CSC coverage is absent.",
                    },
                    {
                        "id": "astrosat_untested_archival_coverage",
                        "status": "NOT_RULED_OUT",
                        "detail": "UVIT DR1 returned 0 sources within 150\", and AstroSat SXT/LAXPC/non-DR1 UVIT pointings remain unverified due to PRADAN HTTP 403.",
                    },
                ],
                "required_higher_resolution_data": [
                    "Chandra ACIS (<1\" astrometry) or XMM-Newton deep pointing to isolate X-ray centroid from the 4.62\" neighbor and faint field AGN, and collect >100 counts for spectral/absorption fitting.",
                    "Optical/UV time-series spectroscopy or UVIT/HST UV imaging to test whether the sdB photometric variability correlates with X-ray emission or orbital phase.",
                    "Manual AstroSat PRADAN/AstroBrowse SXT & UVIT pointing check for coordinates (297.7272, +35.6969).",
                ],
            },
            BH20_ID: {
                "name": "Gaia-BH20",
                "conservative_status": "UNVERIFIED_UV_CANDIDATE",
                "confidence_level": int(bh20_data["gaia_dr4_orbit"]["confidence_level"]),
                "key_verified_facts": {
                    "distance_pc": bh20_data["derived_physics"]["naive_distance_pc"],
                    "primary_star": "Cool G/K dwarf (Teff=5,471 K, logg=4.57, BP-RP_0=0.95, M_G0=5.96, SkyMapper u-g=0.97)",
                    "orbit": "m1=0.71 Msun, m2=7.82 Msun, P=586.0 d, e=0.432",
                    "uv_match": "GALEX J055424.9-483156 (sep=0.32\", FUV=19.125±0.131, NUV=19.369±0.099, FUV-NUV=-0.244, M_FUV~8.01, M_NUV~8.26, fS/G=0.984, nS/G=0.983, FUVexp=108 s, NUVexp=108 s, Fafl=0, Nafl=1)",
                    "astrosat_uvit_dr1": f"matches={bh20_astro['uvit_dr1_match_count']} (PRADAN={bh20_astro['pradan_http_status']}, UVIT DR1 is partial footprint)",
                    "gaia_neighbors_15arcsec": bh20_data["gaia_neighbors_within_15arcsec_count"],
                    "nearest_gaia_neighbor": "4794771472005193216 at 10.66\" (G=19.66)",
                },
                "local_background_and_catalog_checks": {
                    "galex_ais_300arcsec": bh20_bg_stats,
                    "external_qso_and_wd_15arcsec": bh20_ext,
                },
                "what_is_ruled_out": [
                    "Blending with a bright Gaia-resolved neighbor (0 Gaia stars <10.6\"; SkyMapper/2MASS/CatWISE all match a single unblended G=16.37 star).",
                    "Photospheric UV emission from the cool 5,471 K star alone (SkyMapper u-g=0.97 drops normally in near-UV/blue optical, whereas FUV=19.125 / FUV-NUV=-0.244 requires a hot or non-photospheric UV source).",
                    "Cataloged Milliquas QSO or isolated Gaia white dwarf within 15\" (0 matches).",
                ],
                "falsification_checklist_not_ruled_out": [
                    {
                        "id": "galex_edge_artifact_or_reflection",
                        "status": "NOT_RULED_OUT",
                        "detail": f"Nafl=1 (bit 0 = detector edge/window reflection near NUV) at r.fov={galex_flags['r_fov_deg']} deg in a single {galex_flags['FUVexp_s']} s AIS visit (tile={galex_flags['tile']}, img={galex_flags['img']}); {galex_nafl_bit0_300}/{galex_total_300} sources in the 300\" field carry Nafl bit 0, so raw GALEX intensity/flag maps must be inspected.",
                    },
                    {
                        "id": "single_visit_stellar_flare_or_activity",
                        "status": "NOT_RULED_OUT",
                        "detail": "AIS exposure is only 108 s in FUV and NUV; a brief chromospheric UV flare on the cool star cannot be excluded without a second UV epoch or photon-level visit lightcurve.",
                    },
                    {
                        "id": "unresolved_background_qso_or_uv_galaxy",
                        "status": "NOT_RULED_OUT",
                        "detail": "Inside GALEX's ~4.5\" PSF (chance alignment of any GALEX source <4.5\" is ~0.88%, and FUV-detected source <0.32\" is small but nonzero), an uncataloged G>21 QSO/star-forming galaxy hidden behind the G=16.37 star is not ruled out.",
                    },
                    {
                        "id": "white_dwarf_companion_not_bh_accretion",
                        "status": "NOT_RULED_OUT",
                        "detail": "Even if physically real, M_FUV~8.01 and FUV-NUV=-0.244 match a hot (~20,000-30,000 K) white dwarf companion (e.g. a hierarchical triple or WD+star system, analogous to Gaia-BH21) rather than BH accretion.",
                    },
                ],
                "required_higher_resolution_data": [
                    "MAST GALEX raw FUV/NUV intensity, count, and artifact map inspection for tile=50415 (img=2625) plus photon-level time-tagging over the 108 s visit to test for edge reflection or flare variability.",
                    "Sub-arcsecond UV imaging (HST STIS/WFC3 or AstroSat UVIT FUV/NUV at ~1.2-1.5\" PSF) to confirm exact <0.2\" coincidence with the Gaia star and check FUV-NUV repeatability.",
                    "UV/blue optical spectroscopy (e.g. HST COS/STIS or ground-based blue-arm spectrum) to distinguish hot WD Balmer/Lyman absorption, accretion emission lines, or background QSO emission lines.",
                ],
            },
        },
    }

    out_path.write_text(json.dumps(verdict, indent=2), encoding="utf-8")

    for sid in (BH10_ID, BH20_ID):
        t = verdict["targets"][sid]
        print(f"=== {t['name']} ({sid}) -> {t['conservative_status']} ===")
        print(f"  Not ruled out ({len(t['falsification_checklist_not_ruled_out'])}): {[x['id'] for x in t['falsification_checklist_not_ruled_out']]}")
        if sid == BH10_ID:
            print(f"  Local 300\" 2SXPS bg: {bh10_bg_stats['background_2sxps_excluding_target']} other sources (P_err90={bh10_bg_stats['expected_chance_inside_err90_3p6arcsec']}, P_xrt9={bh10_bg_stats['expected_chance_inside_xrt_9arcsec_hpr']})")
        else:
            print(f"  Local 300\" GALEX bg: {bh20_bg_stats['background_galex_excluding_target']} other ({bh20_bg_stats['fuv_detected_sources_in_300arcsec']} w/FUV, {bh20_bg_stats['sources_with_nafl_bit0_in_300arcsec']} Nafl&1), P_psf_fuv={bh20_bg_stats['expected_chance_fuv_source_inside_4p5arcsec_psf']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
