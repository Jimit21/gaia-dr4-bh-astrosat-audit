# Project 1 Goal: Gaia DR4 Black Hole Candidates vs. ISRO AstroSat

## Scientific Objective
Cross-match the sky coordinates (RA, Dec) of ESA **Gaia DR4's 23 newly confirmed dormant black holes (26 total, including Gaia BH21 with a white dwarf companion) and 111 unconfirmed black hole candidates** (released Dec 2, 2026) against **ISRO's AstroSat** public observation archives (**UVIT** ultraviolet, **SXT** soft X-ray, **LAXPC** hard X-ray) to identify:
1. Any overlooked **Far-UV / Near-UV excess** (pointing to a hot white dwarf companion or accretion signature).
2. Any unexpected **X-ray detections or archival upper limits** on "dormant" black hole candidates.
3. Archival coverage gaps justifying an official AstroSat / XPoSat follow-up observation proposal.

## Authoritative Data Sources
- **Gaia DR4 Main Archive (TAP):** `https://gea.esac.esa.int/archive/`
- **Gaia DR4 Black Holes Release Page:** `https://www.cosmos.esa.int/web/gaia/dr4-black-holes`
- **ISRO AstroSat Hub (AstroBrowse, PRADAN, RedBook, APPS):** `https://www.issdc.gov.in/astro.html`
- **ISRO AstroSat IUCAA / UVIT Info:** `https://astrosat.iucaa.in/`
- **Published UVIT DR1 Source Catalog (ApJS, Piridi et al., arXiv:2409.01891):** Queryable via VizieR (`astroquery.vizier`).
- **Verification Databases:** SIMBAD (`astroquery.simbad`), NED, HEASARC/XMM/Swift/Chandra archives.

## Mandatory Falsification Gate (Before Calling Anything a Finding)
1. Propagate Gaia DR4 coordinates using exact proper motion (`pmra`, `pmdec`) to exact AstroSat observation epochs.
2. Run 1,000+ shifted-sky trials (30–120 arcsec) to measure chance-alignment background rate.
3. Deduplicate against SIMBAD & NASA ADS / arXiv to confirm the UV/X-ray match is not already reported.
4. Check for crowded-field blending, bright neighbors, or UVIT/SXT detector edge artifacts.
5. Save deterministic verification metrics in `outputs/verification_log.json`.
