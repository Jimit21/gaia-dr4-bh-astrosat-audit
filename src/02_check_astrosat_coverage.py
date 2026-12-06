from __future__ import annotations

import csv
import sys
import urllib.error
import urllib.request
from collections import defaultdict
from pathlib import Path

import astropy.units as u
from astropy.coordinates import SkyCoord
from astroquery.vizier import Vizier

VIZIER_CATALOG = "J/ApJS/275/34/uvit_dr1"
VIZIER_MIRROR = "vizier.cfa.harvard.edu"
MATCH_RADIUS = 3.0 * u.arcsec
PORTALS = {
    "astrobrowse": "https://astrobrowse.issdc.gov.in/astro_archive/archive/Home.jsp",
    "pradan": "https://pradan.issdc.gov.in/as1/",
}
OUTPUT_FIELDS = [
    "source_id", "ra", "dec", "pmra", "pmdec", "parallax",
    "uvit_dr1_match_count", "nearest_uvit_sep_arcsec", "matched_filters",
    "matched_fields", "matched_uvit_source_ids", "catalog_status",
    "astrobrowse_http_status", "pradan_http_status",
]


def probe(url: str) -> str:
    request = urllib.request.Request(url, headers={"User-Agent": "gaia-astrosat-coverage-check/1.0"})
    try:
        with urllib.request.urlopen(request, timeout=20) as response:
            return str(response.status)
    except urllib.error.HTTPError as exc:
        return str(exc.code)
    except Exception as exc:
        return f"unavailable:{type(exc).__name__}"


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    input_path = root / "data_raw" / "gaia_dr4_bh_candidates.csv"
    output_path = root / "outputs" / "astrosat_coverage_summary.csv"
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with input_path.open(newline="", encoding="utf-8-sig") as handle:
        candidates = list(csv.DictReader(handle))
    portal_status = {name: probe(url) for name, url in PORTALS.items()}
    grouped_hits: dict[int, list[tuple[float, str, str, str]]] = defaultdict(list)
    catalog_status = "not queried"

    try:
        vizier = Vizier(
            vizier_server=VIZIER_MIRROR,
            columns=["**"],
            row_limit=-1,
        )
        tables = vizier.get_catalogs(VIZIER_CATALOG)
        if not tables:
            raise RuntimeError("VizieR returned no tables for the requested catalog")
        table = tables[0]
        needed = {"RAJ2000", "DEJ2000", "Filter", "PIDTID", "UID"}
        if not needed.issubset(set(table.colnames)):
            raise RuntimeError(f"VizieR table missing columns: {sorted(needed - set(table.colnames))}")
        catalog_coords = SkyCoord(
            ra=table["RAJ2000"], dec=table["DEJ2000"], unit=(u.deg, u.deg), frame="icrs"
        )
        candidate_coords = SkyCoord(
            ra=[float(row["ra"]) for row in candidates] * u.deg,
            dec=[float(row["dec"]) for row in candidates] * u.deg,
            frame="icrs",
        )
        catalog_idx, candidate_idx, separations, _ = catalog_coords.search_around_sky(
            candidate_coords, MATCH_RADIUS
        )
        for cat_i, cand_i, separation in zip(catalog_idx, candidate_idx, separations):
            row = table[int(cat_i)]
            grouped_hits[int(cand_i)].append((
                float(separation.to_value(u.arcsec)),
                str(row["Filter"]), str(row["PIDTID"]), str(row["UID"]),
            ))
        catalog_status = f"ok:{len(table)} catalog rows; radius={MATCH_RADIUS.to_value(u.arcsec):g} arcsec"
    except Exception as exc:
        catalog_status = f"unavailable:{type(exc).__name__}:{str(exc).replace(',', ';')}"

    output_rows = []
    for index, source in enumerate(candidates):
        hits = sorted(grouped_hits.get(index, []))
        output_rows.append({
            "source_id": source["source_id"], "ra": source["ra"], "dec": source["dec"],
            "pmra": source["pmra"], "pmdec": source["pmdec"], "parallax": source["parallax"],
            "uvit_dr1_match_count": len(hits),
            "nearest_uvit_sep_arcsec": f"{hits[0][0]:.4f}" if hits else "",
            "matched_filters": ";".join(sorted({hit[1] for hit in hits})),
            "matched_fields": ";".join(sorted({hit[2] for hit in hits})),
            "matched_uvit_source_ids": ";".join(hit[3] for hit in hits),
            "catalog_status": catalog_status,
            "astrobrowse_http_status": portal_status["astrobrowse"],
            "pradan_http_status": portal_status["pradan"],
        })

    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS)
        writer.writeheader()
        writer.writerows(output_rows)

    matched = [row for row in output_rows if int(row["uvit_dr1_match_count"]) > 0]
    print(f"Match count: {len(matched)} of {len(output_rows)} Gaia sources have UVIT DR1 catalog detections within 3 arcsec")
    print("Hits/overlaps (source_id, match_count, nearest_sep_arcsec, filters, fields):")
    for row in matched:
        print(",".join([
            row["source_id"], str(row["uvit_dr1_match_count"]), row["nearest_uvit_sep_arcsec"],
            row["matched_filters"], row["matched_fields"],
        ]))
    print("Top rows (first 5 summary rows):")
    for row in output_rows[:5]:
        print(",".join([
            row["source_id"], str(row["uvit_dr1_match_count"]), row["nearest_uvit_sep_arcsec"],
            row["matched_filters"], row["matched_fields"], row["catalog_status"],
        ]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

