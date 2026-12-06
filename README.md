# Gaia DR4 Black Hole Candidates vs. AstroSat & Multi-Wavelength Archives

A reproducible, falsification-first audit of the **126** entries in ESA Gaia DR4 `gaiadr4.bh_two_body_orbit` (26 `confidence_level=1` systems plus unconfirmed/refuted candidates) cross-matched against ISRO **AstroSat UVIT DR1**, **SIMBAD**, and public UV/X-ray/optical/IR survey archives (**GALEX AIS**, **Swift 2SXPS**, **Chandra CSC 2.0**, **4XMM-DR13**, **eROSITA eRASS1**, **ROSAT 2RXS**, **2MASS**, **AllWISE/CatWISE**, **Pan-STARRS DR1**, **SkyMapper**, and **MAST GALEX** cutouts).

> **Strict Skepticism Notice:** This repository reports **no confirmed black hole accretion or AstroSat discovery**. Every candidate UV or X-ray match was subjected to proper-motion propagation, 1,000 shifted-sky chance-alignment trials, Gaia DR4 neighbor crowding checks, and artifact/flag inspection.

## Key Results Summary

- **Dataset Census:** `126` Gaia DR4 candidates (`26` `confidence_level=1`); `49/126` matched in SIMBAD (`5"` radius, PM-propagated `J2017.5 -> J2000.0`); `52/126` flagged for optical neighbor crowding/blending risk within `15"`.
- **AstroSat UVIT DR1 (`J/ApJS/275/34/uvit_dr1`):** `0/126` detections within `3"` (and `0` sources within `150"` cones). *Caveat:* UVIT DR1 covers early UVIT pointings only; AstroSat PRADAN (`/as1/`) returned HTTP 403 in this environment, so full AstroSat SXT/LAXPC/UVIT archival footprint coverage remains unverified.
- **Multi-Catalog Cross-Match (`1,000` shifted-sky trials, `30–120"` annulus):**
  - **Epoch-propagated X-ray:** `2sxps` `1` (`p=0.014`), `xmm4d13s` `0`, `erass1_m` `0`, `cat2rxs` `0`.
  - **Missing-epoch catalogs (matched at `J2017.5`):** `galex_ais` `31` (`p=0.0`, `4` with FUV), `csc2master` `2` (`p=0.0`), `uvit_dr1` `0`.
- **Priority Target Verdicts (`outputs/final_audit_summary.json`):**
  - **`Gaia-BH10` (`2047645660063606144`, `d ~ 2.61 kpc`) → `NOT_CONFIRMED_ACCRETION`:** Matches Swift `2SXPS J195054.5+354149` (`0.35"`, `Det=0` Good, `Ct0=23` vs `bgCt0=9.62`, `NDet=2/12`, `FPO0=3.39e-14 erg/s/cm^2`, `L_X ~ 2.76e31 erg/s`). However, the visible star is a `VARIABLE` `15,027 K` `sdB` star, `16` Gaia neighbors lie within `15"` (`1` at `4.62"`) inside Swift-XRT's `~18"` HPD beam, and `23` photons cannot separate BH accretion from `sdB` wind/coronal emission or a field AGN.
  - **`Gaia-BH20` (`4794771545020267136`, `d ~ 1.30 kpc`) → `UNVERIFIED_UV_CANDIDATE`:** Unblended in Gaia (`0` stars `<10.6"`; `Teff=5,471 K`, `SkyMapper u-g=0.97`) with a flat/blue `GALEX J055424.9-483156` excess (`0.32"`, `FUV=19.125±0.131`, `NUV=19.369±0.099`, `FUV-NUV=-0.244`, `M_FUV ~ 8.01`). MAST `AIS_415_sg82` (`obsid 39467`, `108 s`) shows center-pixel flags `0.0` and steady 7-slice movie counts (ruling out a `~15 s` glitch), but `Nafl=1` edge-adjacent pixels (`r.fov=0.498°`), a `>108 s` flare, an unresolved `G>21` QSO in GALEX's `~4.5"` PSF, or a non-accreting hot white dwarf companion remain open.

## 9-Step Pipeline (`src/`)

1. `src/01_fetch_gaia_bh.py` — Query ESA Gaia DR4 TAP `gaiadr4.bh_two_body_orbit` + `gaia_source` (`126` candidates).
2. `src/02_check_astrosat_coverage.py` — Cross-match against VizieR UVIT DR1 (`J/ApJS/275/34/uvit_dr1`) and probe AstroBrowse/PRADAN status.
3. `src/03_catalog_and_falsification.py` — SIMBAD + 7 VizieR UV/X-ray catalogs with PM propagation (where epochs exist) and `1,000` shifted-sky trials (`outputs/falsification_results.csv`, `outputs/verification_log.json`).
4. `src/04_inspect_hits_and_gaia_dr4.py` — Enrich all `126` candidates with Gaia DR4 orbital/photometric fields and `15"` neighbor crowding (`outputs/hit_audit.csv`).
5. `src/05_deep_falsify_top_hits.py` — Stress-test all `10` non-refuted hits across epochs `J2005`/`J2010`/`J2017.5` (`outputs/top_hits_falsification.csv`).
6. `src/06_focus_bh10_bh20.py` — Multi-band SED & ReadMe flag audit for `Gaia-BH10` and `Gaia-BH20` (`outputs/bh10_bh20_deep_audit.json`, `outputs/bh10_bh20_summary.csv`).
7. `src/07_phase3_final_falsification.py` — `300"` local background densities, Milliquas/Gaia-WD checks, and falsification checklists (`outputs/phase3_verdict.json`).
8. `src/08_check_mast_galex_bh20.py` — MAST GALEX `AIS_415_sg82` pixel-flag & 7-frame time-slice movie audit for `Gaia-BH20` (`outputs/mast_galex_bh20.json`).
9. `src/09_freeze_final_verdict.py` — Freeze final conservative summary (`outputs/final_audit_summary.json`).

## Reproducing Locally

```bat
setup_env.bat
.venv\Scripts\python.exe src\01_fetch_gaia_bh.py
.venv\Scripts\python.exe src\02_check_astrosat_coverage.py
.venv\Scripts\python.exe src\03_catalog_and_falsification.py
.venv\Scripts\python.exe src\04_inspect_hits_and_gaia_dr4.py
.venv\Scripts\python.exe src\05_deep_falsify_top_hits.py
.venv\Scripts\python.exe src\06_focus_bh10_bh20.py
.venv\Scripts\python.exe src\07_phase3_final_falsification.py
.venv\Scripts\python.exe src\08_check_mast_galex_bh20.py
.venv\Scripts\python.exe src\09_freeze_final_verdict.py
```

Raw downloads (`data_raw/`, `.fits.gz`), virtual environments (`.venv/`), and private context (`.agents/`) are excluded via `.gitignore`.
