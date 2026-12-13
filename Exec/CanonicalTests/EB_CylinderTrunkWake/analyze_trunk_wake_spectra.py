#!/usr/bin/env python3
"""
Post-process ERF 100-Hz cylinder wake point probes (probe_*.log) across the three
experimental phases and test whether surface scalar flux flattens the wake-band
spectral slope from -5/3 (~ -1.67) toward ~ -1.45.

Usage on Perlmutter or local workstation:
    python3 analyze_trunk_wake_spectra.py --run-dir . --fmin 0.6 --fmax 6.0
"""

import argparse
import glob
import os
import numpy as np
from scipy import signal, stats
import matplotlib.pyplot as plt


PHASES = [
    ("Phase 1: Both OFF (Night Baseline)", 25.0, 59.5),
    ("Phase 2: Heat ON, qv OFF (Sunlit Bark)", 65.0, 97.0),
    ("Phase 3: Heat OFF, qv ON (Reversibility)", 102.5, 134.5),
]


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
    # Deduplicate and enforce strictly increasing timestamps across restarts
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
    ap.add_argument("--station", default="wake_x2.5D",
                    help="Probe station tag, e.g. up_x-2.2D, wake_x1.5D, wake_x2.5D, wake_x3.5D, wake_x4.5D")
    ap.add_argument("--fmin", type=float, default=0.6, help="Lower wake-band frequency [Hz]")
    ap.add_argument("--fmax", type=float, default=6.0, help="Upper wake-band frequency [Hz]")
    ap.add_argument("--out", default="erf_trunk_wake_spectral_proof.png")
    args = ap.parse_args()

    station_tag = args.station if ("wake_" in args.station or "up_" in args.station or "sh" in args.station) else f"wake_{args.station}"
    pattern = os.path.join(args.run_dir, f"probe_{station_tag}_z*.log")
    files = sorted(glob.glob(pattern))
    if not files:
        raise FileNotFoundError(f"No probe logs matching {pattern}")

    t_ref = None
    tke_list, th_list, qv_list, sc_list = [], [], [], []
    for fp in files:
        cols, arr = load_probe(fp)
        idx = {c: i for i, c in enumerate(cols)}
        t_ref = arr[:, idx["time"]]
        u = arr[:, idx["x_velocity"]]
        v = arr[:, idx["y_velocity"]]
        w = arr[:, idx["z_velocity"]]
        tke_list.append(0.5 * ((u - u.mean())**2 + (v - v.mean())**2 + (w - w.mean())**2))
        th_list.append(arr[:, idx["theta"]])
        qv_list.append(arr[:, idx["qv"]])
        sc_list.append(arr[:, idx["scalar"]])

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), sharey=False)
    species = [
        ("u^2+v^2+w^2 (Velocity)", tke_list, "#1f2937"),
        ("theta (Heat)", th_list, "#dc2626"),
        ("qv (Water Vapor)", qv_list, "#2563eb"),
        ("Passive Control (Always OFF)", sc_list, "#059669"),
    ]

    print(f"\n=== Wake Station {args.station} ({len(files)} spanwise probes) | Fit band [{args.fmin}, {args.fmax}] Hz ===")
    for ax, (phase_title, t0, t1) in zip(axes, PHASES):
        print(f"\n{phase_title} [{t0:.1f}, {t1:.1f} s]:")
        for label, s_list, color in species:
            if "Velocity" in label:
                # Sum component PSDs for true 3D TKE spectrum
                u_s = [load_probe(fp)[1][:, load_probe(fp)[0].index("x_velocity")] for fp in files]
                v_s = [load_probe(fp)[1][:, load_probe(fp)[0].index("y_velocity")] for fp in files]
                w_s = [load_probe(fp)[1][:, load_probe(fp)[0].index("z_velocity")] for fp in files]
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
            ax.loglog(f, psd / psd[norm_idx], lw=1.8, color=color,
                      label=f"{label}: slope = {slope:.2f} +/- {se:.2f}")
            print(f"  {label:30s}: slope = {slope:+.3f} +/- {se:.3f}")

        f_ref = np.linspace(args.fmin, args.fmax, 50)
        ax.loglog(f_ref, (f_ref / args.fmin) ** (-5.0 / 3.0), "k--", lw=1.4, label="-5/3 (-1.67) Ref")
        ax.axvspan(args.fmin, args.fmax, color="#fef3c7", alpha=0.35)
        ax.set_xlim(0.2, 30.0)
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
