#!/usr/bin/env python3
"""
Post-process ERF 100-Hz canopy & trunk-wake point probes (probe_*.log) across
Stage A (Unheated Spin-up), Stage B (Heating ON: Line 1 Trunks-Only vs Line 2 Trunks+Floor),
and Stage C (Heating OFF / Washout).

Usage:
    # Inspect Stage A spin-up spectra at z = 0.6h (e.g. t = 12..30 s):
    python3 analyze_trunk_wake_spectra.py --run-dir . --station z06h --single-window 12.0 30.0

    # Full 3-stage analysis on Line 1 or Line 2 (e.g. z02h, z06h, z10h, z15h, z20h, z06h_w, z06h_g):
    python3 analyze_trunk_wake_spectra.py --run-dir . --station z06h_w --fmin 0.8 --fmax 8.0
"""

import argparse
import glob
import os
import re
import numpy as np
from scipy import signal, stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


DEFAULT_PHASES = [
    ("Stage A: All Surface Fluxes OFF", 12.0, 29.5),
    ("Stage B: Surface Heating ON",     35.0, 57.5),
    ("Stage C: Surface Heating OFF",    63.0, 85.5),
]


def natural_key(path):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", os.path.basename(path))]


def load_probe(path):
    cols = None
    with open(path, "r") as f:
        for line in f:
            if line.startswith("#"):
                cols = line.lstrip("#").strip().split()
                break
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data[None, :]
    _, rev_idx = np.unique(data[::-1, 0], return_index=True)
    data = data[(len(data) - 1) - rev_idx]
    if cols is None:
        cols = ["time", "volfrac", "x_velocity", "y_velocity", "z_velocity", "theta", "scalar", "qv"]
    return cols, data


def compute_welch_slope(t, series_list, t_lo, t_hi, f_lo, f_hi):
    psd_accum = []
    freqs_ref = None
    for y_full in series_list:
        mask = (t >= t_lo) & (t <= t_hi)
        if np.sum(mask) < 256:
            continue
        ts = t[mask]
        ys = signal.detrend(y_full[mask], type="linear")
        dt = np.median(np.diff(ts))
        fs = 1.0 / dt
        nperseg = min(len(ys) // 2, int(round(10.0 * fs)))
        f, pxx = signal.welch(ys, fs=fs, window="hann", nperseg=nperseg, noverlap=nperseg // 2)
        if freqs_ref is None:
            freqs_ref = f
        psd_accum.append(pxx)
    if not psd_accum:
        return None, None, np.nan, np.nan
    mean_psd = np.mean(psd_accum, axis=0)
    fit_mask = (freqs_ref >= f_lo) & (freqs_ref <= f_hi) & (mean_psd > 0)
    res = stats.linregress(np.log10(freqs_ref[fit_mask]), np.log10(mean_psd[fit_mask]))
    return freqs_ref, mean_psd, res.slope, res.stderr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", default=".")
    ap.add_argument("--station", default="z06h",
                    help="Probe group tag: z02h, z06h, z10h, z15h, z20h, z06h_w, z06h_g, w, g, or all")
    ap.add_argument("--fmin", type=float, default=0.8, help="Lower fit frequency [Hz]")
    ap.add_argument("--fmax", type=float, default=8.0, help="Upper fit frequency [Hz]")
    ap.add_argument("--single-window", nargs=2, type=float, default=None,
                    metavar=("T_LO", "T_HI"), help="Analyze a single time window [T_LO, T_HI]")
    ap.add_argument("--out", default="erf_canopy_spectral_proof.png")
    args = ap.parse_args()

    if args.station == "all":
        pattern = os.path.join(args.run_dir, "probe_*.log")
    elif args.station in ("w", "g"):
        pattern = os.path.join(args.run_dir, f"probe_z*h_{args.station}*.log")
    else:
        pattern = os.path.join(args.run_dir, f"probe_{args.station}*.log")
    files = sorted(glob.glob(pattern), key=natural_key)
    if not files:
        raise FileNotFoundError(f"No probe logs matching {pattern}")

    t_ref = None
    u_s, v_s, w_s, th_list, qv_list, sc_list = [], [], [], [], [], []
    for fp in files:
        cols, arr = load_probe(fp)
        idx = {c: i for i, c in enumerate(cols)}
        t_ref = arr[:, idx["time"]]
        u_s.append(arr[:, idx["x_velocity"]])
        v_s.append(arr[:, idx["y_velocity"]])
        w_s.append(arr[:, idx["z_velocity"]])
        th_list.append(arr[:, idx["theta"]])
        qv_list.append(arr[:, idx["qv"]])
        sc_list.append(arr[:, idx["scalar"]])

    phases = [(f"Window [{args.single_window[0]:.1f}, {args.single_window[1]:.1f} s]",
               args.single_window[0], args.single_window[1])] if args.single_window else DEFAULT_PHASES

    fig, axes = plt.subplots(1, len(phases), figsize=(5.4 * len(phases), 4.8), squeeze=False)
    axes = axes[0]
    species = [
        ("3D TKE (Velocity)", None, "#1f2937"),
        ("theta (Heat)", th_list, "#dc2626"),
        ("qv (Water Vapor)", qv_list, "#2563eb"),
        ("Passive Control (Always OFF)", sc_list, "#059669"),
    ]

    print(f"\n=== Probe Group {args.station} ({len(files)} probes) | Fit band [{args.fmin}, {args.fmax}] Hz ===")
    for ax, (phase_title, t0, t1) in zip(axes, phases):
        print(f"\n{phase_title} [{t0:.1f}, {t1:.1f} s]:")
        for label, s_list, color in species:
            if s_list is None:
                f, pu, _, _ = compute_welch_slope(t_ref, u_s, t0, t1, args.fmin, args.fmax)
                _, pv, _, _ = compute_welch_slope(t_ref, v_s, t0, t1, args.fmin, args.fmax)
                _, pw, _, _ = compute_welch_slope(t_ref, w_s, t0, t1, args.fmin, args.fmax)
                if f is None:
                    continue
                psd = 0.5 * (pu + pv + pw)
                fit_m = (f >= args.fmin) & (f <= args.fmax) & (psd > 0)
                reg = stats.linregress(np.log10(f[fit_m]), np.log10(psd[fit_m]))
                slope, se = reg.slope, reg.stderr
            else:
                f, psd, slope, se = compute_welch_slope(t_ref, s_list, t0, t1, args.fmin, args.fmax)
                if f is None:
                    continue
            norm_idx = np.argmin(np.abs(f - args.fmin))
            ax.loglog(f[1:], psd[1:] / psd[norm_idx], lw=1.8, color=color,
                      label=f"{label}: {slope:.2f} +/- {se:.2f}")
            print(f"  {label:30s}: slope = {slope:+.3f} +/- {se:.3f}")

        f_ref = np.linspace(args.fmin, args.fmax, 50)
        ax.loglog(f_ref, (f_ref / args.fmin) ** (-5.0 / 3.0), "k--", lw=1.4, label="-5/3 (-1.67) Ref")
        ax.axvspan(args.fmin, args.fmax, color="#fef3c7", alpha=0.35)
        ax.set_xlim(0.2, 35.0)
        ax.set_xlabel("Frequency [Hz]")
        ax.set_title(phase_title, fontsize=10.5, fontweight="bold")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(fontsize=7.8, loc="lower left")

    axes[0].set_ylabel("Normalized PSD E(f) / E(f_min)")
    fig.tight_layout()
    out_path = os.path.join(args.run_dir, args.out)
    fig.savefig(out_path, dpi=220)
    print(f"\nSaved figure to {out_path}")


if __name__ == "__main__":
    main()
