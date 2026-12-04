# Standalone dry DP8 cellulose

32 finite cellulose chains, each containing eight glucose residues (four cellobiose units): 256 residues and 5,472 atoms. CHARMM36; GROMACS 2026.1. No signac or ParmEd is used.

The initial aligned I-beta structure was generated with CelluloseForge at `/mnt/scratch/users/ass2009/cellulose-forge-a8e641e`, with four layers, eight chains per layer, and 12 angstrom initial padding in the transverse and longitudinal directions. This is a periodic bulk NPT simulation, not a restrained surface or a claimed equilibrated amorphous structure. Inspect density, dimensions and structural relaxation before accepting production data.

The unchanged reference files in `protocol_reference/` come from `hydrogel_simulation/workspace/1180c166f2e323e3e0efb9efd5931fbe/`. The original shell script maps `eq_step_00` through `eq_step_20` MDPs onto stages 1 through 21. Source hashes and adaptations are in `protocol_provenance.json`.

Execution order:

1. Energy minimization.
2. All 21 reference temperature/pressure stages, retaining their durations and velocity-generation schedule.
3. Additional 2 ns NPT at 600 K and 1 bar, generating 600 K velocities at this transition.
4. Separate 2 ns NPT production at 600 K and 1 bar, continuing the equilibration checkpoint without regenerating velocities.

The cellulose MDPs use CHARMM36 force switching from 1.0 to 1.2 nm, PME cutoff 1.2 nm, no dispersion correction and finite molecules. The reference unconstrained 1 fs timestep is retained. Production coordinates are written every 0.02 ps; other stages every 5 ps or 1 ps. The 600 K stage is a fixed-topology model: chemical degradation is not represented.

Run from this folder with `sbatch submit.slurm`. `run.sh` skips completed stages and resumes interrupted stages from their checkpoints. It does not bypass preprocessing warnings. After production, use native MDAnalysis with the topology and matching trajectory. Assess stationarity and observation-window sensitivity before interpreting finite-time correlations. Production is one continuous record, not independent replicas. No modulus relationship is assumed.

## Current tutorial production

The completed replacement record is 300 ps saved every 0.004 ps, using `output/production_600K_300ps_0p004ps.tpr` and its matching XTC. The preceding 2 ns production description documents the historical run; the current tutorial uses the separate 300 ps continuation. Native MDAnalysis selects hydroxyl hydrogens with `name HO*` and acceptors with `name O*`, retaining every saved frame. From the repository root, run `python examples/compare_acf_conventions.py cellulose` or `python analysis/fine_sampling/analyze.py cellulose`. Outputs are under `cellulose/native_acfs/`. No custom detector, occupancy reference or custom correlation estimator is used. The initial 50, 100, 150 and 300 ps records are analysed separately without averaging across separate observation windows.
