# EB Cylinder Trunk-Wake Spectral Slope Experiment (NERSC Perlmutter)

This case tests and proves biophysical scalar-wake spectral selectivity around a vertical trunk cylinder (`D = 0.10 m`) in real air (`nu = 1.50e-5 m^2/s`, `Pr = 0.71`, `Sc = 0.62`, `Re_D = 2,400`) inside a single-level uniform DNS triply periodic box (`1.152 m x 0.576 m x 0.480 m` = `11.52 D x 5.76 D x 4.80 D`, `768 x 384 x 320 = 94.37M` isotropic `1.50 mm` cells, `amr.max_level = 0`) using ERF's `Anelastic` + Embedded Boundary (`EB`) solver with low-dissipation `Blended_3rd4th` (`20%` upwinding) advection.

Large-scale turbulence (`L_0 ~ 0.24 - 0.48 m >> D`) is continuously driven by a periodic sinusoidal ("Kolmogorov") vertical wind shear `U_target(z) = U_0 + dU_shear * cos(2*pi*z / L_z)` (`|U_0| = 0.36 m/s`, `|dU_shear| = 0.16 m/s`, `L_x = 2.4 * L_z` near peak Kelvin-Helmholtz growth rate), while 48 virtual 100-Hz probes sample both symmetric peak-shear inflection planes (`z = 0.120 m` and `z = 0.360 m`).

## Experimental Design (Single 100 s Run)

- **0 – 16 s (Spin-up):** Develops 3-D cylinder wake turbulence (including Mode-A & Mode-B structures across the full cylinder height) and a stationary `-5/3` Obukhov-Corrsin scalar cascade driven by weak background vertical gradients (`erf.bg_dtheta_dz`, `erf.bg_dqv_dz`, `erf.bg_dscal_dz`).
- **16 – 44 s (Phase 1 — Night Baseline):** Both surface heat flux and `qv` flux are `OFF`. Velocity (`TKE`) wake band is flattened by wake vortex shedding while `theta`, `qv`, and `scalar` remain at `-5/3`.
- **44 – 72 s (Phase 2 — Sunlit Bark):** Surface sensible heat flux (`erf.eb_th_flux`) switches `ON` while `qv` flux stays `OFF`. `theta` wake-band spectrum flattens from `-5/3` toward `~ -1.45`, while `qv` and `scalar` remain at `-5/3`.
- **72 – 100 s (Phase 3 — Flip / Reversibility):** Surface heat flux switches `OFF` and `qv` flux (`erf.eb_qv_flux`) switches `ON`. `theta` relaxes back to `-5/3` while `qv` flattens!

## 1. Compile on NERSC Perlmutter

```bash
git clone -b feature/eb-cylinder-trunk-wake https://github.com/wang1202/ERF.git
cd ERF
mkdir -p MyBuild && cd MyBuild
bash ../Exec/CanonicalTests/EB_CylinderTrunkWake/build_perlmutter.sh
```

## 2. Submit Batch Job on Perlmutter

Edit `#SBATCH --account=YOUR_NERSC_ACCOUNT_g` at the top of `Exec/CanonicalTests/EB_CylinderTrunkWake/job.sh`, then submit (either from `MyBuild` or from `ERF`):

```bash
sbatch ../Exec/CanonicalTests/EB_CylinderTrunkWake/job.sh
```

The script automatically stages `erf_exec`, `inputs`, and `analyze_trunk_wake_spectra.py` into `$PSCRATCH/ERF_CylinderTrunkWake` and resumes from the latest `chk*` checkpoint if resubmitted.

## 3. Analyze 100-Hz Probe Spectra

```bash
cd $PSCRATCH/ERF_CylinderTrunkWake
python3 analyze_trunk_wake_spectra.py --run-dir . --station x2.5D --fmin 0.6 --fmax 6.0
```
