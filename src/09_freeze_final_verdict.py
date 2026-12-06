from __future__ import annotations

import csv
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


BH10_ID = "2047645660063606144"
BH20_ID = "4794771545020267136"


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    outputs = root / "outputs"

    fals_rows = _read_csv(outputs / "falsification_results.csv")
    audit_rows = _read_csv(outputs / "hit_audit.csv")
    top_rows = _read_csv(outputs / "top_hits_falsification.csv")
    phase3 = json.loads((outputs / "phase3_verdict.json").read_text(encoding="utf-8"))
    mast_bh20 = json.loads((outputs / "mast_galex_bh20.json").read_text(encoding="utf-8"))

    simbad_matched = sum(1 for r in fals_rows if int(r["simbad_match_count"]) > 0)
    uv_matched = sum(1 for r in fals_rows if r["any_uv_match"] == "True")
    xray_matched = sum(1 for r in fals_rows if r["any_xray_match"] == "True")
    uvit_dr1_matched = sum(1 for r in fals_rows if int(r["uvit_dr1_match_count"]) > 0)
    crowded_count = sum(1 for r in audit_rows if r["crowding_blend_risk"] == "True")
    conf1_total = sum(1 for r in audit_rows if r["confidence_level"].strip() == "1")
    non_refuted_hits = len(top_rows)

    bh10_phase3 = phase3["targets"][BH10_ID]
    bh20_phase3 = phase3["targets"][BH20_ID]
    bh20_mast_fits = mast_bh20["inspected_small_fits_at_bh20"]

    summary: dict[str, Any] = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "audit_status": "COMPLETE_CONSERVATIVE_FREEZE",
        "dataset_census": {
            "total_gaia_dr4_candidates": len(fals_rows),
            "confidence_level_1_count": conf1_total,
            "simbad_matched_within_5arcsec_j2000_pm": simbad_matched,
            "uvit_dr1_matched_within_3arcsec": uvit_dr1_matched,
            "any_uv_matched": uv_matched,
            "any_xray_matched": xray_matched,
            "non_refuted_uv_or_xray_hits": non_refuted_hits,
            "crowding_blend_risk_within_15arcsec": crowded_count,
        },
        "priority_target_verdicts": {
            BH10_ID: {
                "name": "Gaia-BH10",
                "final_status": "NOT_CONFIRMED_ACCRETION",
                "summary": (
                    "Swift 2SXPS J195054.5+354149 (sep=0.35\", Det=0 Good, Ct0=23 vs bgCt0=9.62, "
                    "NDet=2/12, Lx~2.76e31 erg/s at d~2.61 kpc) is a real faint X-ray detection, "
                    "but BH accretion is NOT confirmed: the visible primary is a VARIABLE 15,027 K sdB star, "
                    "Swift-XRT's ~18\" HPD beam encloses 16 Gaia neighbors <15\" (nearest 4.62\"), "
                    "and AstroSat SXT/non-DR1 UVIT coverage remains unverified (PRADAN 403)."
                ),
                "not_ruled_out": [x["id"] for x in bh10_phase3["falsification_checklist_not_ruled_out"]],
                "required_next_data": bh10_phase3["required_higher_resolution_data"],
            },
            BH20_ID: {
                "name": "Gaia-BH20",
                "final_status": "UNVERIFIED_UV_CANDIDATE",
                "summary": (
                    "GALEX J055424.9-483156 (sep=0.32\", FUV=19.125±0.131, NUV=19.369±0.099, "
                    "FUV-NUV=-0.244, M_FUV~8.01 at d~1.30 kpc) is unblended in Gaia (0 stars <10.6\"). "
                    "MAST AIS_415_sg82 (obsid 39467, 108 s) shows center pixel flag 0.0 in FUV/NUV "
                    "and steady 7-slice movie counts, ruling out a ~15 s glitch. However, Nafl=1 "
                    "edge-adjacent pixels (r.fov=0.498 deg), a >108 s flare, an unresolved G>21 QSO "
                    "in GALEX's ~4.5\" PSF, or a non-accreting hot WD companion remain open."
                ),
                "mast_fits_inspected_count": len(bh20_mast_fits),
                "not_ruled_out": [x["id"] for x in bh20_phase3["falsification_checklist_not_ruled_out"]],
                "required_next_data": bh20_phase3["required_higher_resolution_data"],
            },
        },
        "other_non_refuted_hits_summary": [
            {
                "source_id": r["source_id"],
                "gaia_name": r["gaia_name"],
                "confidence_level": r["confidence_level"],
                "hit_catalog": r["hit_catalog"],
                "verdict_tier": r["verdict_tier"],
            }
            for r in top_rows
            if r["source_id"] not in (BH10_ID, BH20_ID)
        ],
        "archive_limits": {
            "astrosat_uvit_dr1": "Early UVIT pointings only (0/126 matches within 3\" or 150\" cones).",
            "pradan_as1": "HTTP 403 from this environment; full AstroSat SXT/LAXPC/UVIT footprint unverified.",
            "no_new_external_queries": True,
        },
    }

    out_path = outputs / "final_audit_summary.json"
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(
        f"Frozen final audit: {len(fals_rows)} candidates | conf=1: {conf1_total} | "
        f"non-refuted hits: {non_refuted_hits} | UVIT DR1: {uvit_dr1_matched}"
    )
    print(f"Gaia-BH10 ({BH10_ID}): {summary['priority_target_verdicts'][BH10_ID]['final_status']}")
    print(f"Gaia-BH20 ({BH20_ID}): {summary['priority_target_verdicts'][BH20_ID]['final_status']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
