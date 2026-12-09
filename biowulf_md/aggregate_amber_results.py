#!/usr/bin/env python3
"""Aggregate Biowulf 250 ns AMBER MD cpptraj + MM/GBSA outputs into a compact JSON summary.

Uses only Python 3 standard library (zero external packages required on Biowulf).
"""
import argparse
import csv
import json
import math
from pathlib import Path

VARIANTS = ["WT", "R539Q", "P582L", "T497M"]
POCKET_RES_AMBER = {
    76, 77, 78, 79, 80, 114, 118, 119, 120, 121, 122,
    143, 144, 145, 146, 203, 206, 228, 229, 230, 231, 232, 233, 234, 235, 236,
}


def read_col2(path: Path):
    vals = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) >= 2:
            vals.append(float(parts[1]))
    return vals


def mean_sd(xs):
    n = len(xs)
    if n == 0:
        return 0.0, 0.0
    m = sum(xs) / n
    var = sum((x - m) ** 2 for x in xs) / max(1, n - 1) if n > 1 else 0.0
    return m, math.sqrt(var)


def parse_pocket_sasa(resout_path: Path, eq_start_idx=1000):
    """Parse cpptraj per-residue SASA (rows=frames or columns=residues) over equilibrated window."""
    if not resout_path.exists():
        return None
    lines = [l.strip() for l in resout_path.read_text().splitlines() if l.strip()]
    if not lines:
        return None
    header = lines[0].lstrip("#").split()
    # Identify column indices corresponding to pocket residues
    col_indices = []
    for idx, tok in enumerate(header):
        # cpptraj resout headers are either residue numbers or Res:Num
        num_str = tok.split(":")[-1]
        if num_str.isdigit() and int(num_str) in POCKET_RES_AMBER:
            col_indices.append(idx)
    if not col_indices:
        # Fallback: assume column 0 is Frame and columns 1..239 are residues 1..239
        col_indices = [r for r in sorted(POCKET_RES_AMBER)]

    frame_sums = []
    for l in lines[1:]:
        if l.startswith("#"):
            continue
        parts = l.split()
        if len(parts) <= max(col_indices):
            continue
        frame_sums.append(sum(float(parts[i]) for i in col_indices))
    if not frame_sums:
        return None
    eq_vals = frame_sums[eq_start_idx:] if len(frame_sums) > eq_start_idx else frame_sums
    m, s = mean_sd(eq_vals)
    return round(m, 2), round(s, 2)


def parse_mmpbsa(final_dat: Path, per_frame_csv: Path):
    dg_mean, dg_sd = None, None
    if per_frame_csv.exists():
        # MMPBSA.py -eo CSV contains DELTA TOTAL section
        in_delta = False
        deltas = []
        for line in per_frame_csv.read_text().splitlines():
            if "DELTA ENERGY TERMS" in line or "DELTA" in line and "TOTAL" in line:
                in_delta = True
                continue
            if in_delta:
                if not line.strip() or line.startswith("Frame"):
                    continue
                parts = line.split(",")
                try:
                    deltas.append(float(parts[-1]))
                except ValueError:
                    if deltas:
                        break
        if deltas:
            m, s = mean_sd(deltas)
            dg_mean, dg_sd = round(m, 2), round(s, 2)

    if dg_mean is None and final_dat.exists():
        for line in final_dat.read_text().splitlines():
            if line.strip().startswith("DELTA TOTAL"):
                parts = line.split()
                if len(parts) >= 4:
                    dg_mean = round(float(parts[2]), 2)
                    dg_sd = round(float(parts[3]), 2)
                break
    return dg_mean, dg_sd


def analyze_replicate(ana_dir: Path, var: str, rep: int):
    d688_files = sorted(ana_dir.glob("dist_539_*_688.dat"))
    d497_files = sorted(ana_dir.glob("dist_539_*_497.dat"))
    if not d688_files:
        return None

    d688_cols = [read_col2(p) for p in d688_files]
    n_frames = min(len(c) for c in d688_cols)
    d688_min = [min(col[i] for col in d688_cols) for i in range(n_frames)]

    d497_cols = [read_col2(p) for p in d497_files]
    d497_min = [min(col[i] for col in d497_cols) for i in range(min(len(c) for c in d497_cols))]

    # Full 250 ns (0-250 ns) and equilibrated window (50-250 ns: frames 1000..end)
    eq_idx = min(1000, n_frames // 5)
    d688_eq = d688_min[eq_idx:]
    d497_eq = d497_min[eq_idx:]

    rmsd_core = read_col2(ana_dir / "rmsd_core.dat")
    rmsd_clasp = read_col2(ana_dir / "rmsd_clasp.dat")
    clasp_eq = rmsd_clasp[eq_idx:] if len(rmsd_clasp) > eq_idx else rmsd_clasp

    pocket_sasa_file = ana_dir / "sasa_pocket.dat"
    if pocket_sasa_file.exists():
        sasa_vals = read_col2(pocket_sasa_file)
        sasa_eq = sasa_vals[eq_idx:] if len(sasa_vals) > eq_idx else sasa_vals
        sasa_m, sasa_s = mean_sd(sasa_eq)
        sasa_res = (round(sasa_m, 2), round(sasa_s, 2))
    else:
        sasa_res = parse_pocket_sasa(ana_dir / "sasa_per_res.dat", eq_start_idx=eq_idx)
    dg_mean, dg_sd = parse_mmpbsa(
        ana_dir / "mmpbsa_FINAL_RESULTS.dat",
        ana_dir / "mmpbsa_per_frame.csv",
    )

    # Downsample traces every 10 frames (0.5 ns resolution = 500 pts) to keep JSON small
    stride = max(1, n_frames // 500)

    return {
        "variant": var,
        "replicate": rep,
        "n_frames_total": n_frames,
        "ns_per_frame": 0.05,
        "total_ns": round(n_frames * 0.05, 1),
        "eq_window_ns": [round(eq_idx * 0.05, 1), round(n_frames * 0.05, 1)],
        "d_539_T688_all_mean": round(mean_sd(d688_min)[0], 3),
        "d_539_T688_all_sd": round(mean_sd(d688_min)[1], 3),
        "hb_539_T688_all_pct": round(100.0 * sum(1 for x in d688_min if x <= 3.5) / len(d688_min), 1),
        "d_539_T688_eq_mean": round(mean_sd(d688_eq)[0], 3),
        "d_539_T688_eq_sd": round(mean_sd(d688_eq)[1], 3),
        "hb_539_T688_eq_pct": round(100.0 * sum(1 for x in d688_eq if x <= 3.5) / len(d688_eq), 1),
        "d_539_T497_eq_mean": round(mean_sd(d497_eq)[0], 3),
        "hb_539_T497_eq_pct": round(100.0 * sum(1 for x in d497_eq if x <= 3.5) / len(d497_eq), 1),
        "core_rmsd_eq_mean": round(mean_sd(rmsd_core[eq_idx:])[0], 3) if rmsd_core else None,
        "clasp_rmsd_eq_mean": round(mean_sd(clasp_eq)[0], 3) if clasp_eq else None,
        "clasp_rmsd_eq_max": round(max(clasp_eq), 3) if clasp_eq else None,
        "pocket_sasa_eq_mean": sasa_res[0] if sasa_res else None,
        "pocket_sasa_eq_sd": sasa_res[1] if sasa_res else None,
        "mmgbsa_dG_mean": dg_mean,
        "mmgbsa_dG_sd": dg_sd,
        "d_539_T688_trace_0p5ns": [round(d688_min[i], 2) for i in range(0, n_frames, stride)],
        "clasp_rmsd_trace_0p5ns": [round(rmsd_clasp[i], 2) for i in range(0, min(n_frames, len(rmsd_clasp)), stride)],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=Path("."))
    args = ap.parse_args()

    res_root = args.root / "results"
    reps = []
    summary = {}

    for var in VARIANTS:
        var_reps = []
        for rep in (1, 2, 3):
            ana_dir = res_root / var / f"rep{rep}"
            if ana_dir.exists():
                r = analyze_replicate(ana_dir, var, rep)
                if r is not None:
                    reps.append(r)
                    var_reps.append(r)
        if var_reps:
            hb_eq = [r["hb_539_T688_eq_pct"] for r in var_reps]
            d_eq = [r["d_539_T688_eq_mean"] for r in var_reps]
            crmsd = [r["clasp_rmsd_eq_mean"] for r in var_reps if r["clasp_rmsd_eq_mean"] is not None]
            dgs = [r["mmgbsa_dG_mean"] for r in var_reps if r["mmgbsa_dG_mean"] is not None]
            summary[var] = {
                "n_replicates": len(var_reps),
                "hb_539_T688_eq_pct_reps": hb_eq,
                "hb_539_T688_eq_pct_mean": round(mean_sd(hb_eq)[0], 1),
                "hb_539_T688_eq_pct_sd": round(mean_sd(hb_eq)[1], 1),
                "d_539_T688_eq_mean": round(mean_sd(d_eq)[0], 2),
                "clasp_rmsd_eq_mean": round(mean_sd(crmsd)[0], 2) if crmsd else None,
                "mmgbsa_dG_mean": round(mean_sd(dgs)[0], 2) if dgs else None,
                "mmgbsa_dG_sd": round(mean_sd(dgs)[1], 2) if dgs else None,
            }

    if "WT" in summary and summary["WT"]["mmgbsa_dG_mean"] is not None:
        wt_dg = summary["WT"]["mmgbsa_dG_mean"]
        for var, s in summary.items():
            if s["mmgbsa_dG_mean"] is not None:
                s["mmgbsa_ddG_vs_WT"] = round(s["mmgbsa_dG_mean"] - wt_dg, 2)

    out_path = res_root / "tmem168_biowulf_md_summary.json"
    out_path.write_text(json.dumps({"summary": summary, "replicates": reps}, indent=2))
    print(f"Wrote {out_path} ({len(reps)} replicates)")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
