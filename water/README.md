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

## Current tutorial production

The completed replacement record is 300 ps at 0.004 ps frame spacing (75,000 DCD frames), under `output_0p004ps/`. The native MDAnalysis tutorial retains every stored frame. Run `python examples/compare_acf_conventions.py water` or `python analysis/fine_sampling/analyze.py water` from the repository root. Results are saved in `water/native_acfs/`; no custom detector or correlation calculator is used. The initial 50, 100, 150 and 300 ps records are analysed separately, without averaging over separate observation windows. The historical v0.4.0 release preserves earlier inputs and calculations.
