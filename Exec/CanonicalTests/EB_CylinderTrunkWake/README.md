# Sparse Multi-Trunk Open-Channel Canopy DNS (NERSC Perlmutter)

This case tests biophysical scalar-wake spectral selectivity across a sparse array of **6 surface-mounted vertical trunks** (`d = 5.0 cm`, `h = 14.0 cm`, shedding vortex perturbations at `f_s ~ 1.0 Hz`) in real air (`nu = 1.50e-5 m^2/s`, `Pr = 0.71`, `Sc = 0.62`, bulk wind `U_bulk = 0.36 m/s`) inside a single-level open-channel DNS domain (`1.152 m x 0.576 m x 0.480 m`, `768 x 384 x 320 = 94.37M` uniform `1.50 mm` cells, `amr.max_level = 0`):

- **Boundaries:** Lateral (`x, y`) Periodic, Bottom (`zlo`) `NoSlipWall`, Top (`zhi`) `SlipWall` (free-slip adiabatic lid).
- **Forcing:** Spatially uniform horizontal pressure-gradient driving (`U_bulk = 0.36 m/s` along `+x`), plus a weak scalar source restricted strictly to the upper outer layer (`z > 0.30 m`, cosine-tapered over `[0.26, 0.34 m]`, identically `0` below `z = 0.26 m`).
- **Accelerated Spin-Up Initialization (`t = 0`):** Rough-wall + canopy log-law `U(z)`, 3-D streak/hairpin velocity modes, and Kolmogorov-weighted (`-5/3`) multi-scale wavy perturbations in `theta`, `qv`, and `scalar`.

## Branched Two-Line Experimental Design

1. **Stage A — Shared Spin-Up (`0 – 30 s`, `inputs_stageA_spinup`, `$PSCRATCH/ERF_Canopy_StageA`):**
   - Zero heat and zero moisture flux on all trunks and lower surface.
2. **Line 1 — Trunks Only (`30 – 86 s`, `inputs_line1_trunks`, `$PSCRATCH/ERF_Canopy_Line1_Trunks`):**
   - **Stage B (`30 – 58 s`):** Heating `ON` on the 6 trunks only (`eb_th_flux = 0.060 K m/s`, `zlo_th_flux = 0.0`).
   - **Stage C (`58 – 86 s`):** Heating `OFF` on all surfaces (washout / reversibility).
3. **Line 2 — Trunks + Lower Surface (`30 – 86 s`, `inputs_line2_both`, `$PSCRATCH/ERF_Canopy_Line2_Both`):**
   - **Stage B (`30 – 58 s`):** Equal heating per unit area `ON` on both the 6 trunks (`eb_th_flux = 0.060`) and the open bottom floor (`zlo_th_flux = 0.060`).
   - **Stage C (`58 – 86 s`):** Heating `OFF` on all surfaces.

## Running on NERSC Perlmutter

```bash
cd MyBuild/EB_CylinderTrunkWake

# 1. Run shared Stage A spin-up first (0 -> 30 s, ~4.5 h on 16 GPU nodes):
sbatch job_stageA_spinup.sh

# 2. After inspecting Stage A, launch both Stage B/C lines in parallel:
sbatch job_line1_trunks.sh
sbatch job_line2_both.sh
```

## Spectral Analysis (`48` 100-Hz Probes)

Stations: `wake2D` (`12` near-wake probes), `wake4D` (`6` mid-wake probes), `gap` (`12` inter-trunk open-floor probes), `ctop` (`9` canopy-top shear-layer probes at `z = 15.5 cm`), and `outer` (`9` outer-layer probes at `z = 23.0 cm`):

```bash
python3 analyze_trunk_wake_spectra.py --run-dir $PSCRATCH/ERF_Canopy_StageA --station wake2D --single-window 12.0 30.0 --fmin 0.8 --fmax 8.0
```
