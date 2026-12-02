# EB Cylinder Trunk-Wake Spectral Slope Experiment (NERSC Perlmutter)

This case tests and proves biophysical scalar-wake spectral selectivity around a vertical trunk cylinder (`D = 0.10 m`) in real air (`nu = 1.50e-5 m^2/s`, `Pr = 0.71`, `Sc = 0.62`, `Re_D = 2,400`) inside a triply periodic box (`1.60 m x 0.80 m x 0.80 m` = `16 D x 8 D x 8 D`) using ERF's multi-level `Anelastic` + Embedded Boundary (`EB`) solver.

Large-scale turbulence (`L_0 ~ 0.4 - 0.8 m >> D`) is continuously driven by a periodic sinusoidal ("Kolmogorov") vertical wind shear `U_target(z) = U_0 + dU_shear * cos(2*pi*z / L_z)` (`|U_0| = 0.36 m/s`, `|dU_shear| = 0.20 m/s`, `L_x = 2 * L_z` at peak Kelvin-Helmholtz growth rate), while 3-level static AMR (`dx = 5.0 mm -> 2.5 mm -> 1.25 mm`) and 28 virtual 100-Hz probes are focused around the maximum-shear inflection plane `z = L_z / 4 = 0.20 m`.

## Experimental Design (Single 135 s Run)

- **0 – 25 s (Spin-up):** Develops 3-D cylinder wake turbulence and a stationary `-5/3` Obukhov-Corrsin scalar cascade driven by weak background vertical gradients (`erf.bg_dtheta_dz`, `erf.bg_dqv_dz`, `erf.bg_dscal_dz`).
- **25 – 60 s (Phase 1 — Night Baseline):** Both surface heat flux and `qv` flux are `OFF`. Velocity (`TKE`) wake band is flattened by wake vortex shedding while `theta`, `qv`, and `scalar` remain at `-5/3`.
- **60 – 97.5 s (Phase 2 — Sunlit Bark):** Surface sensible heat flux (`erf.eb_th_flux`) switches `ON` while `qv` flux stays `OFF`. `theta` wake-band spectrum flattens from `-5/3` toward `~ -1.45`, while `qv` and `scalar` remain at `-5/3`.
- **97.5 – 135 s (Phase 3 — Flip / Reversibility):** Surface heat flux switches `OFF` and `qv` flux (`erf.eb_qv_flux`) switches `ON`. `theta` relaxes back to `-5/3` while `qv` flattens!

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
