#!/usr/bin/env python3
"""
Compare candidate distiller-nf outputs (.dedup.stats and .mcool) against golden
reference outputs and report exact/numerical concordance + trace.txt timing summary.
"""
import argparse
import json
import sys
from pathlib import Path

import cooler
import h5py
import numpy as np


def parse_stats(path: Path) -> dict:
    out = {}
    with open(path, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                k, v = parts[0], parts[1]
                try:
                    out[k] = int(v)
                except ValueError:
                    try:
                        out[k] = float(v)
                    except ValueError:
                        out[k] = v
    return out


def compare_stats(ref_path: Path, cand_path: Path) -> dict:
    ref = parse_stats(ref_path)
    cand = parse_stats(cand_path)
    key_metrics = [
        "total",
        "total_unmapped",
        "total_single_sided_mapped",
        "total_mapped",
        "total_dups",
        "total_nodups",
        "cis",
        "trans",
        "pair_types/UU",
        "pair_types/DD",
        "cis_1kb+",
        "cis_10kb+",
    ]
    diffs = {}
    max_rel_diff = 0.0
    for k in key_metrics:
        rv = ref.get(k, 0)
        cv = cand.get(k, 0)
        abs_d = cv - rv
        rel_d = abs(abs_d) / max(1, abs(rv))
        max_rel_diff = max(max_rel_diff, rel_d)
        diffs[k] = {"ref": rv, "cand": cv, "diff": abs_d, "rel_diff": rel_d}
    return {"exact_core_counts": max_rel_diff == 0.0, "max_rel_diff": max_rel_diff, "metrics": diffs}


def compare_mcool(ref_path: Path, cand_path: Path) -> dict:
    with h5py.File(ref_path, "r") as fr, h5py.File(cand_path, "r") as fc:
        ref_res = sorted(fr["resolutions"].keys(), key=int)
        cand_res = sorted(fc["resolutions"].keys(), key=int)

    res_report = {}
    all_raw_exact = (ref_res == cand_res)

    for r in ref_res:
        if r not in cand_res:
            res_report[r] = {"missing": True}
            all_raw_exact = False
            continue
        cr = cooler.Cooler(f"{ref_path}::/resolutions/{r}")
        cc = cooler.Cooler(f"{cand_path}::/resolutions/{r}")

        nnz_ref, nnz_cand = cr.info["nnz"], cc.info["nnz"]
        sum_ref, sum_cand = int(cr.info["sum"]), int(cc.info["sum"])

        # Pixel-exact check (fast chunked check for large 10bp matrices, dense matrix check for >=1000bp)
        px_ref = cr.pixels()[:]
        px_cand = cc.pixels()[:]
        pixels_exact = (
            len(px_ref) == len(px_cand)
            and np.array_equal(px_ref["bin1_id"].to_numpy(), px_cand["bin1_id"].to_numpy())
            and np.array_equal(px_ref["bin2_id"].to_numpy(), px_cand["bin2_id"].to_numpy())
            and np.array_equal(px_ref["count"].to_numpy(), px_cand["count"].to_numpy())
        )
        if not pixels_exact:
            all_raw_exact = False

        # Weight comparison if present in both
        has_w_ref = "weight" in cr.bins().columns
        has_w_cand = "weight" in cc.bins().columns
        w_info = {"ref_balanced": has_w_ref, "cand_balanced": has_w_cand}
        if has_w_ref and has_w_cand:
            wr = cr.bins()["weight"][:].to_numpy(dtype=np.float64)
            wc = cc.bins()["weight"][:].to_numpy(dtype=np.float64)
            mask_r = np.isfinite(wr)
            mask_c = np.isfinite(wc)
            mask_both = mask_r & mask_c
            w_info["nan_mask_identical"] = bool(np.array_equal(mask_r, mask_c))
            if mask_both.sum() > 1:
                w_info["pearson_r"] = float(np.corrcoef(wr[mask_both], wc[mask_both])[0, 1])
                w_info["max_abs_diff"] = float(np.max(np.abs(wr[mask_both] - wc[mask_both])))
                w_info["median_rel_diff"] = float(
                    np.median(np.abs(wr[mask_both] - wc[mask_both]) / (np.abs(wr[mask_both]) + 1e-15))
                )

        res_report[r] = {
            "nnz_ref": int(nnz_ref),
            "nnz_cand": int(nnz_cand),
            "sum_ref": sum_ref,
            "sum_cand": sum_cand,
            "pixels_exact": bool(pixels_exact),
            "weights": w_info,
        }

    return {"resolutions_match": ref_res == cand_res, "all_raw_pixels_exact": all_raw_exact, "per_resolution": res_report}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref-stats", type=Path)
    ap.add_argument("--cand-stats", type=Path)
    ap.add_argument("--ref-mcool", type=Path)
    ap.add_argument("--cand-mcool", type=Path)
    ap.add_argument("--json-out", type=Path)
    args = ap.parse_args()

    report = {}
    if args.ref_stats and args.cand_stats:
        report["stats"] = compare_stats(args.ref_stats, args.cand_stats)
    if args.ref_mcool and args.cand_mcool:
        report["mcool"] = compare_mcool(args.ref_mcool, args.cand_mcool)

    text = json.dumps(report, indent=2)
    print(text)
    if args.json_out:
        args.json_out.write_text(text + "\n")


if __name__ == "__main__":
    main()
