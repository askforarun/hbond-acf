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

## Version-2 tutorial analysis

The current input is the completed 300 ps record saved every 0.004 ps. Water coordinates are under `water/output_0p004ps/`; cellulose uses the production TPR and matching XTC named `production_600K_300ps_0p004ps` under `cellulose/output/`.

From the repository root, run `python analysis/sampling_v2/analyze.py cellulose`. The new experiment uses the first nominal 30 ps, subsampled to 4, 8, 20, 40, 100 and 200 fs with matched physical starting times. Results are under `results/sampling_v2/cellulose/`. A separate memory benchmark uses the complete 300 ps record; see the root README. The earlier observation-window plots have been removed from the active manuscript.
