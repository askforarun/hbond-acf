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

## Replacement high-frequency production

The local production is being replaced by a 300 ps run saved every 0.004 ps. The 0.008 ps grid is derived by selecting alternate frames from that same run. The v0.4.0 release preserves the preceding data and tutorial unchanged. Fine-sampling results are written to `fine_sampling/`; they must be inspected before updating manuscript conclusions. The comparison uses initial 50, 100, 150 and 300 ps windows, without averaging across separate observation windows.
