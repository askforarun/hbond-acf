# Standalone dry DP8 cellulose

The system contains 32 finite cellulose chains, each with eight glucose residues (four cellobiose units): 256 residues and 5,472 atoms. The force field is CHARMM36 and the simulation engine is GROMACS 2026.1. Signac and ParmEd are not used.

The initial aligned I-beta structure was generated with CelluloseForge using four layers, eight chains per layer and 12 Å initial padding in the transverse and longitudinal directions. The preparation is a periodic bulk NPT simulation. Density, dimensions and structural relaxation require assessment before interpreting the configuration as an equilibrated material.

The unchanged reference files in `protocol_reference/` originate from the hydrogel workflow. The reference shell script maps `eq_step_00` through `eq_step_20` onto stages 1 through 21. Source hashes and adaptations are recorded in `protocol_provenance.json`.

Execution order:

1. Energy minimization.
2. All 21 reference temperature/pressure stages, retaining their durations and velocity-generation schedule.
3. Additional 2 ns NPT equilibration at 600 K and 1 bar, with velocity generation at this transition.
4. Separate **300 ps NPT production** at 600 K and 1 bar, continuing the equilibration checkpoint without regenerating velocities.

The cellulose MDPs use CHARMM36 force switching from 1.0 to 1.2 nm, a PME cutoff of 1.2 nm, no dispersion correction and finite molecules. The unconstrained **1 fs timestep** is retained. The current production file, `mdp/production_600K_300ps_0p004ps.mdp`, saves coordinates every **0.004 ps (4 fs)**. The XTC contains **75,001 frames**, including the initial frame. This fixed-topology model does not represent chemical degradation. The older `production_600K.mdp` describes the historical 2 ns/0.02 ps protocol and is not used for the current tutorial production.

Batch execution from this folder uses:

```bash
sbatch submit.slurm
```

The starting structure and topology are under `build/system/`, together with the CHARMM36 files that the topology includes and their attribution file, `forcefield.doc`. The force-field files keep their own terms. `GMX_BIN` selects the GROMACS executable. A complete rerun requires an `output/` folder without the files from the data release; otherwise, the released production input is used instead of a newly prepared one. Repeating only the 300 ps production is possible from the released `.tpr`.

`run.sh` selects the current production stage, skips completed stages and resumes interrupted stages from checkpoints. It does not bypass preprocessing warnings. The current analysis inputs are `output/production_600K_300ps_0p004ps.tpr` and its matching XTC. Stationarity and observation-window sensitivity require assessment before interpreting finite-time correlations. The production record is continuous; it does not provide independent replicas.

## Tutorial analysis

The analysis command, executed from the repository root, is:

```bash
python analysis/sampling_v2/analyze.py cellulose
```

Native MDAnalysis selects hydroxyl hydrogens with `name HO*` and acceptors with `name O*`. The experiment uses the first nominal 30 ps, subsampled to 4, 8, 20, 40, 100 and 200 fs with matched physical starting times. Results are written to `results/sampling_v2/cellulose/`. The memory benchmark makes the full 300 ps record available but requests only three short ACF passes. Its settings and figure-reproduction commands are described in the root README.
