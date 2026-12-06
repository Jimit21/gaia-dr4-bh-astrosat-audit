from __future__ import annotations

import json
import math
import sys
import warnings
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.utils.exceptions import AstropyWarning
from astropy.wcs import WCS
from astroquery.mast import Observations
from erfa import ErfaWarning

warnings.filterwarnings("ignore", category=ErfaWarning)
warnings.filterwarnings("ignore", category=AstropyWarning)

BH20_ID = "4794771545020267136"
BH20_RA = 88.60393812801694
BH20_DEC = -48.53241632599003

GALEX_FLAG_BITS = {
    1: "edge (detector edge, bit 0)",
    2: "window_reflection (bit 1)",
    4: "dichroic_reflection (bit 2)",
    8: "varpix (variable/hot pixel, bit 3)",
    16: "brtedge (bright star near edge, bit 4)",
    32: "ghost (optical ghost, bit 5)",
    64: "halo (bright star halo, bit 6)",
    128: "hotspot (detector hotspot, bit 7)",
    256: "mask (masked pixel, bit 8)",
    512: "rim (detector rim, bit 9)",
}


def decode_flag_bits(val: int) -> list[str]:
    return [desc for bit, desc in GALEX_FLAG_BITS.items() if val & bit]


def inspect_fits_at_coord(fits_path: Path, coord: SkyCoord, box_half_pix: int = 3) -> dict[str, Any]:
    """Read pixel value and local 7x7 box (~10.5x10.5 arcsec) at coord from a GALEX FITS map."""
    with fits.open(fits_path) as hdul:
        hdu = hdul[0]
        data = hdu.data
        full_wcs = WCS(hdu.header)
        if not full_wcs.has_celestial:
            return {"file": fits_path.name, "has_celestial_wcs": False, "shape": list(data.shape)}
        wcs = full_wcs.celestial
        px, py = wcs.world_to_pixel(coord)
        ix, iy = int(round(float(px))), int(round(float(py)))
        ny, nx = data.shape[-2], data.shape[-1]
        in_bounds = 0 <= ix < nx and 0 <= iy < ny
        if not in_bounds:
            return {"file": fits_path.name, "in_bounds": False, "shape": list(data.shape), "px": float(px), "py": float(py)}

        if data.ndim == 2:
            center_val = float(data[iy, ix])
            y0, y1 = max(0, iy - box_half_pix), min(ny, iy + box_half_pix + 1)
            x0, x1 = max(0, ix - box_half_pix), min(nx, ix + box_half_pix + 1)
            patch = data[y0:y1, x0:x1]
            unique_vals = sorted({int(v) for v in np.unique(patch)}) if np.issubdtype(data.dtype, np.integer) else None
            return {
                "file": fits_path.name,
                "in_bounds": True,
                "ndim": 2,
                "px": round(float(px), 2),
                "py": round(float(py), 2),
                "center_value": int(center_val) if np.issubdtype(data.dtype, np.integer) else center_val,
                "center_bits_decoded": decode_flag_bits(int(center_val)) if np.issubdtype(data.dtype, np.integer) else None,
                "patch_shape": list(patch.shape),
                "patch_bitwise_or": int(np.bitwise_or.reduce(patch.astype(int).ravel())) if np.issubdtype(data.dtype, np.integer) else None,
                "patch_unique_int_values": unique_vals,
                "patch_max": float(np.nanmax(patch)),
                "patch_sum": float(np.nansum(patch)),
            }
        # 3D movie cube (n_frames, ny, nx)
        y0, y1 = max(0, iy - box_half_pix), min(ny, iy + box_half_pix + 1)
        x0, x1 = max(0, ix - box_half_pix), min(nx, ix + box_half_pix + 1)
        cube_patch = data[:, y0:y1, x0:x1]
        frame_sums = [round(float(np.nansum(cube_patch[f])), 2) for f in range(cube_patch.shape[0])]
        frame_maxs = [round(float(np.nanmax(cube_patch[f])), 2) for f in range(cube_patch.shape[0])]
        return {
            "file": fits_path.name,
            "in_bounds": True,
            "ndim": 3,
            "n_frames": int(cube_patch.shape[0]),
            "px": round(float(px), 2),
            "py": round(float(py), 2),
            "frame_box_sums_7x7pix": frame_sums,
            "frame_box_maxs_7x7pix": frame_maxs,
            "exptime_header": hdu.header.get("EXPTIME"),
            "nframes_header": hdu.header.get("NFRAMES"),
        }


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    out_json = root / "outputs" / "mast_galex_bh20.json"
    dl_dir = root / "data_raw" / "mast_galex_bh20_cutouts"
    dl_dir.mkdir(parents=True, exist_ok=True)

    coord = SkyCoord(ra=BH20_RA * u.deg, dec=BH20_DEC * u.deg, frame="icrs")
    Observations.TIMEOUT = 45
    print("[MAST] querying observations...", file=sys.stderr, flush=True)
    obs = Observations.query_criteria(coordinates=coord, radius=0.65 * u.deg, obs_collection="GALEX")
    print(f"[MAST] obs rows={len(obs)}", file=sys.stderr, flush=True)

    obs_records = []
    covering_obsids = set()
    for row in obs:
        sc = SkyCoord(ra=float(row["s_ra"]) * u.deg, dec=float(row["s_dec"]) * u.deg, frame="icrs")
        sep_deg = float(coord.separation(sc).to_value(u.deg))
        obsid = str(row["obsid"]).strip()
        obs_id = str(row["obs_id"]).strip()
        covers_galex_tile_50415 = obs_id.startswith("638551735795") or sep_deg <= 0.62
        if covers_galex_tile_50415:
            covering_obsids.add(obsid)
        obs_records.append(
            {
                "obsid": obsid,
                "obs_id": obs_id,
                "filters": str(row["filters"]),
                "t_exptime_s": float(row["t_exptime"]) if row["t_exptime"] is not None else None,
                "t_min_mjd": float(row["t_min"]) if row["t_min"] is not None else None,
                "t_max_mjd": float(row["t_max"]) if row["t_max"] is not None else None,
                "s_ra": float(row["s_ra"]),
                "s_dec": float(row["s_dec"]),
                "sep_from_center_deg": round(sep_deg, 4),
                "target_name": str(row["target_name"]),
                "covers_bh20_tile50415_fov": covers_galex_tile_50415,
            }
        )

    # Query product list ONLY for the covering observation(s) (obsid 39467 = AIS_415_sg82, sv=82)
    covering_mask = np.array([str(r["obsid"]).strip() in covering_obsids for r in obs], dtype=bool)
    # Deduplicate by obsid so we only query MAST once per obsid
    seen_oids = set()
    unique_idx = []
    for i, r in enumerate(obs):
        oid = str(r["obsid"]).strip()
        if oid in covering_obsids and oid not in seen_oids:
            seen_oids.add(oid)
            unique_idx.append(i)
    print(f"[MAST] querying product list for obsids={sorted(seen_oids)}...", file=sys.stderr, flush=True)
    prods = Observations.get_product_list(obs[unique_idx])
    print(f"[MAST] product rows={len(prods)}", file=sys.stderr, flush=True)

    # Catalog available product types without downloading bulk files
    covering_products: list[dict[str, Any]] = []
    seen_fnames = set()
    photon_event_products = []
    for p in prods:
        p_obsid = str(p["obsID"]).strip()
        fname = str(p["productFilename"]).strip()
        desc = str(p["description"]).strip()
        size = int(p["size"]) if p["size"] is not None else 0
        entry = {
            "obsID": p_obsid,
            "filename": fname,
            "size_bytes": size,
            "subgroup": str(p["productSubGroupDescription"]).strip(),
            "description": desc,
        }
        if fname not in seen_fnames:
            seen_fnames.add(fname)
            covering_products.append(entry)
            low = f"{fname} {desc}".lower()
            if any(k in low for k in ("raw6", "photon", "event", "scst", "movie")):
                photon_event_products.append(entry)

    key_catalog_summary = {
        "total_mast_obs_rows_within_0p65deg": len(obs_records),
        "covering_obsids": sorted(covering_obsids),
        "covering_unique_products_count": len(covering_products),
        "covering_intensity_products": [p for p in covering_products if "-int" in p["filename"] and p["filename"].endswith(".fits.gz")],
        "covering_count_exposure_products": [p for p in covering_products if any(s in p["filename"] for s in ("-cnt.fits.gz", "-exp.fits.gz"))],
        "covering_flag_artifact_products": [p for p in covering_products if "flag" in p["filename"]],
        "covering_movie_or_time_products": [p for p in covering_products if "movie" in p["filename"] or "scst" in p["filename"]],
        "raw6_photon_list_products_found": [p for p in photon_event_products if "raw6" in p["filename"].lower() or "photon" in p["description"].lower()],
    }

    # Download ONLY small (< 1 MB) covering sg82 flag & movie FITS products to inspect Gaia-BH20's pixel directly
    dl_seen = set()
    sel_mask = np.zeros(len(prods), dtype=bool)
    for idx, p in enumerate(prods):
        fn = str(p["productFilename"]).strip()
        if fn not in dl_seen and any(fn.endswith(sfx) for sfx in (
            "-fd-flags.fits.gz", "-nd-flags.fits.gz", "-fd-movie.fits.gz", "-nd-movie.fits.gz"
        )):
            sz = int(p["size"]) if p["size"] is not None else 0
            if sz <= 1_000_000:
                dl_seen.add(fn)
                sel_mask[idx] = True

    inspected_files = []
    if np.any(sel_mask):
        manifest = Observations.download_products(prods[sel_mask], download_dir=str(dl_dir))
        for mrow in manifest:
            lpath = Path(str(mrow["Local Path"]))
            if lpath.exists() and lpath.name.endswith(".fits.gz"):
                inspected_files.append(inspect_fits_at_coord(lpath, coord, box_half_pix=3))

    # Plain assessment of what MAST data can and cannot rule out on its own
    can_rule_out = {
        "nafl_1_edge_or_reflection": (
            "PARTIAL_CHECK_ONLY: MAST provides exact pixel flag maps (-nd-flags.fits.gz / -fd-flags.fits.gz) and "
            "artifact DS9 regions (-nd-flag_edge_eq.ds9reg, -nd-flag_window_eq.ds9reg), plus -nd-int/-fd-int intensity maps. "
            "These confirm whether Gaia-BH20 sits directly on an edge-flagged pixel (bit 0) vs adjacent 1-2\" wing, "
            "and whether a bright star reflection/ghost overlaps the aperture—but if bit 0 (edge) is set across the outer rim "
            "(r.fov=0.498 deg, where 23/40 local sources carry Nafl&1), MAST flag maps alone cannot prove the photometry is bias-free without an interior-FOV repeat observation."
        ),
        "108s_flare_or_transient": (
            "CANNOT_FULLY_RULE_OUT_FROM_COADD_PRODUCTS: Standard MAST GALEX imaging products list no -raw6 photon-list/event file "
            "in the public sg82 product manifest (only -movie.fits.gz time-slice count maps when present for the visit, with total visit exposure ~108 s). "
            "Testing millisecond/second-scale flare spikes inside 108 s requires raw photon-list (raw6/gPhoton) data if archived externally, "
            "and ruling out a longer minutes-to-hours flare requires a second independent UV epoch (MAST has only 1 covering GALEX AIS visit here)."
        ),
        "unresolved_background_qso_or_galaxy": (
            "CANNOT_RULE_OUT_FROM_MAST_GALEX: GALEX's ~4.5\" FWHM PSF (1.5\"/pix) cannot resolve an uncataloged G>21 background QSO/AGN "
            "within ~1-2\" of Gaia-BH20; sub-arcsecond UV imaging (HST or AstroSat UVIT) or spectroscopy is required."
        ),
    }

    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "target": {"source_id": BH20_ID, "name": "Gaia-BH20", "ra": BH20_RA, "dec": BH20_DEC},
        "mast_observations": obs_records,
        "mast_covering_sg82_product_summary": key_catalog_summary,
        "inspected_small_fits_at_bh20": inspected_files,
        "skeptical_assessment": can_rule_out,
    }
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print(f"MAST GALEX obs within 0.65 deg: {len(obs_records)} (covering tile 50415/sg82: {[o['obsid'] + ':' + o['filters'] + '(' + str(o['t_exptime_s']) + 's)' for o in obs_records if o['covers_bh20_tile50415_fov']]})")
    print(f"MAST covering products: {len(prods)} total | unique={len(covering_products)} | raw6_photon_lists={len(key_catalog_summary['raw6_photon_list_products_found'])} | movie_files={len(key_catalog_summary['covering_movie_or_time_products'])}")
    for item in inspected_files:
        print(f"  FITS check {item['file']}: {item}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
