from __future__ import annotations

import csv
import io
import sys
import urllib.parse
import urllib.request
from pathlib import Path

TAP_SYNC_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
ADQL = """
SELECT b.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax
FROM gaiadr4.bh_two_body_orbit AS b
JOIN gaiadr4.gaia_source AS g ON b.source_id = g.source_id
ORDER BY b.source_id
""".strip()
OUTPUT_COLUMNS = ["source_id", "ra", "dec", "pmra", "pmdec", "parallax"]


def main() -> int:
    project_root = Path(__file__).resolve().parents[1]
    output_path = project_root / "data_raw" / "gaia_dr4_bh_candidates.csv"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    payload = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": ADQL}
    ).encode("ascii")
    request = urllib.request.Request(
        TAP_SYNC_URL,
        data=payload,
        headers={"Content-Type": "application/x-www-form-urlencoded", "User-Agent": "gaia-dr4-bh-phase1/1.0"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(request, timeout=240) as response:
            csv_text = response.read().decode("utf-8-sig")
    except Exception as exc:
        print(f"Gaia DR4 TAP query failed: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1

    reader = csv.DictReader(io.StringIO(csv_text))
    if reader.fieldnames is None or not set(OUTPUT_COLUMNS).issubset(reader.fieldnames):
        print(f"Unexpected TAP response columns: {reader.fieldnames}", file=sys.stderr)
        return 2
    rows = [{name: row[name] for name in OUTPUT_COLUMNS} for row in reader]
    with output_path.open("w", newline="", encoding="utf-8") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=OUTPUT_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Row count: {len(rows)}")
    print(f"Column names: {', '.join(OUTPUT_COLUMNS)}")
    print("First 5 rows:")
    for row in rows[:5]:
        print(",".join(row[name] for name in OUTPUT_COLUMNS))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
