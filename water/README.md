# Standalone TIP3P water run

520 CHARMM-modified TIP3P waters (1,560 atoms), 300 K NVT in a periodic cubic
box. The local `inputs/system.xml` preserves the original PME and CHARMM
Lennard–Jones force-switch implementation; the original GROMACS-format topology
uses bundled relative force-field includes. No ParmEd, PSF conversion, or signac
is required.

The starting state is the saved 5 ns NVT endpoint from the source simulation.
Positions and velocities are preserved, with a fresh stochastic seed and an
output clock reset to zero. This is a continuation from a shared configuration,
not a claim of independent initial conditions.

The run uses OpenMM LangevinMiddle, 2 fs steps, friction 1/ps, constraint
tolerance 1e-5, and a default duration of 300 ps. A DCD frame is written every
0.1 ps (3,000 frames). Inputs and their origins are recorded in provenance.json.

```bash
sbatch submit.slurm
```

Or, within an appropriate CPU allocation:

```bash
/users/ass2009/miniconda3/envs/AmberTools25/bin/python run.py --threads 4
```

Outputs are under `output/`: trajectory.dcd, energy.csv, initial/final PDBs,
checkpoint, final state, integrator XML, and report.json. Existing output is
refused. `report.json` must say `completed` before analysis. A 0.1 ps smoke test
is retained under `smoke/` and is separate from production.

## Version-2 tutorial analysis

The current input is the completed 300 ps record saved every 0.004 ps. Water coordinates are under `water/output_0p004ps/`; cellulose uses the production TPR and matching XTC named `production_600K_300ps_0p004ps` under `cellulose/output/`.

From the repository root, run `python analysis/sampling_v2/analyze.py water`. The new experiment uses the first nominal 30 ps, subsampled to 4, 8, 20, 40, 100 and 200 fs with matched physical starting times. Results are under `results/sampling_v2/water/`. A separate memory benchmark uses the complete 300 ps record; see the root README. The earlier observation-window plots have been removed from the active manuscript.
