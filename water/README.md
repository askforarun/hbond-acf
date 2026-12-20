# Standalone TIP3P water run

The system contains 520 CHARMM-modified TIP3P waters (1,560 atoms) at 300 K under NVT conditions in a periodic cubic box. The local `inputs/system.xml` preserves the original PME and CHARMM Lennard–Jones force-switch implementation. The GROMACS-format topology uses relative force-field includes; ParmEd, PSF conversion and signac are not required.

The starting state is the saved 5 ns NVT endpoint from the source simulation. Positions and velocities are preserved, with a fresh stochastic seed and an output clock reset to zero. This is a continuation from a shared configuration, rather than an independent initial condition.

OpenMM LangevinMiddle integration uses a 2 fs timestep, friction of 1/ps and a constraint tolerance of 1e-5. The current defaults produce **300 ps**, with DCD frames every **0.004 ps (4 fs)**: **75,000 frames**. Inputs and their origins are recorded in `provenance.json`.

The `inputs/` folder is supplied by the water archive in the [fine-grid data release](https://github.com/askforarun/hbond-acf/releases/tag/fine-grid-data-v1), not by the source repository. Because that archive also fills `output_0p004ps/`, a new simulation requires a different `--output-dir`.

Batch execution from this folder uses:

```bash
sbatch submit.slurm
```

Execution within an existing CPU allocation uses:

```bash
/users/ass2009/miniconda3/envs/AmberTools25/bin/python run.py --threads 4
```

Outputs are written to **`output_0p004ps/`**: `trajectory.dcd`, `energy.csv`, initial/final PDBs, checkpoint, final state, integrator XML and `report.json`. A nonempty output directory is rejected. The completion report must contain `completed` before analysis. The separate 0.1 ps smoke test under `smoke/` is not a production record.

## Tutorial analysis

The analysis command, executed from the repository root, is:

```bash
python analysis/sampling_v2/analyze.py water
```

The resolution experiment uses the first nominal 30 ps, subsampled to 4, 8, 20, 40, 100 and 200 fs with matched physical starting times. Results are written to `results/sampling_v2/water/`. The memory benchmark makes the full 300 ps record available but requests only three short ACF passes. Its settings and figure-reproduction commands are described in the root README.
