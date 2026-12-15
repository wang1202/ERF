# Sparse 6-Tree 3-D Branching Open-Channel Canopy DNS (NERSC Perlmutter)

This case tests biophysical scalar-wake spectral selectivity across a sparse stand of **6 surface-mounted 3-D leafless branching trees** (`eb2.geometry = "trees"`, `114` smooth-union tapered capsules, `h ~ 21.5 – 24.3 cm`: Order-0 trunks `d = 5.2 -> 2.3 cm` [`~1 Hz`], Order-1 primary boughs `d = 2.2 -> 1.3 cm` [`~3 – 4 Hz`], and Order-2 secondary twigs `d = 1.1 -> 0.75 cm` [`~6 – 8 Hz`]) in real air (`nu = 1.50e-5 m^2/s`, `Pr = 0.71`, `Sc = 0.62`, bulk wind `U_bulk = 0.36 m/s`) inside a single-level open-channel DNS domain (`1.152 m x 0.576 m x 0.480 m`, `768 x 384 x 320 = 94.37M` uniform `1.50 mm` cells, `amr.max_level = 0`):

- **Boundaries:** Lateral (`x, y`) Periodic, Bottom (`zlo`) `NoSlipWall`, Top (`zhi`) `SlipWall` (free-slip adiabatic lid).
- **Forcing:** Spatially uniform horizontal pressure-gradient driving (`U_bulk = 0.36 m/s` along `+x`), plus a weak scalar source restricted strictly to the upper outer layer (`z > 0.34 m`, cosine-tapered over `[0.30, 0.38 m]`, identically `0` below `z = 0.30 m`).
- **Accelerated Spin-Up Initialization (`t = 0`):** Rough-wall + canopy log-law `U(z)`, 3-D streak/hairpin velocity modes, and Kolmogorov-weighted (`-5/3`) multi-scale wavy perturbations in `theta`, `qv`, and `scalar`.

## Branched Two-Line Experimental Design

1. **Stage A — Shared Spin-Up (`0 – 30 s`, `inputs_stageA_spinup`, `$PSCRATCH/ERF_Canopy_StageA`):**
   - Zero heat and zero moisture flux on all 3-D trees and lower surface.
2. **Line 1 — 3-D Trees Only (`30 – 86 s`, `inputs_line1_trunks`, `$PSCRATCH/ERF_Canopy_Line1_Trunks`):**
   - **Stage B (`30 – 58 s`):** Heating `ON` on all 6 3-D branching trees (`eb_th_flux = 0.060 K m/s`, `zlo_th_flux = 0.0`).
   - **Stage C (`58 – 86 s`):** Heating `OFF` on all surfaces (washout / reversibility).
3. **Line 2 — 3-D Trees + Lower Surface (`30 – 86 s`, `inputs_line2_both`, `$PSCRATCH/ERF_Canopy_Line2_Both`):**
   - **Stage B (`30 – 58 s`):** Equal heating per unit area `ON` on both the 6 3-D trees (`eb_th_flux = 0.060`) and the open bottom floor (`zlo_th_flux = 0.060`).
   - **Stage C (`58 – 86 s`):** Heating `OFF` on all surfaces.

## Running on NERSC Perlmutter

```bash
cd MyBuild/EB_CylinderTrunkWake

# 1. Run shared Stage A spin-up first (0 -> 30 s on 16 GPU nodes):
sbatch job_stageA_spinup.sh

# 2. After inspecting Stage A, launch both Stage B/C lines in parallel:
sbatch job_line1_trunks.sh
sbatch job_line2_both.sh
```

## Spectral Analysis (`48` 100-Hz Probes)

Stations: `trunk` (`12` trunk/fork wake probes at `z = 5.5, 10.5 cm`), `crown` (`12` branch/twig wake probes at `z = 15.5, 20.0 cm`), `gap` (`6` open-floor aisle probes at `z = 4.5 cm`), `ctop` (`9` crown-top shear-layer probes at `z = 25.5 cm`), and `outer` (`9` outer-layer probes at `z = 29.5 cm`):

```bash
python3 analyze_trunk_wake_spectra.py --run-dir $PSCRATCH/ERF_Canopy_StageA --station crown --single-window 12.0 30.0 --fmin 0.8 --fmax 10.0
```
