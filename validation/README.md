# GROMACS triplet validation

Compare GROMACS post-processing with this package on exactly the same XTC frames and atom order. This directory contains a validation-only reader of GROMACS `-pf` output. It does not restore NDX input to the application CLI or API.

## Inputs

Download the exact public benchmark inputs from the repository root:

```bash
python examples/fetch_data.py gromacs
```

The extracted `trajectories/openmm_tip3p_1ns/` directory contains:

- `system.top`, with accessible force-field includes;
- `system.gro`, matching coordinates for building an analysis TPR;
- `trajectory.xtc`, 10,000 frames of 520 TIP3P waters.

The source DCD is retained. Both tools in this comparison use XTC to avoid mixing compressed and uncompressed coordinates.

## Reproduce

Use GROMACS 2024 or newer for the new `hbond -pf` implementation. The recorded run uses GROMACS 2026.1 and MDAnalysis 2.11.0. Activate an environment with GROMACS on PATH, and install this package's dependencies.

From the repository root:

```bash
mkdir -p trajectories/openmm_tip3p_1ns/gromacs_comparison

gmx grompp \
    -f validation/analysis.mdp \
    -c trajectories/openmm_tip3p_1ns/system.gro \
    -p trajectories/openmm_tip3p_1ns/system.top \
    -o trajectories/openmm_tip3p_1ns/gromacs_comparison/analysis.tpr \
    -po trajectories/openmm_tip3p_1ns/gromacs_comparison/mdout.mdp

OMP_NUM_THREADS=2 gmx hbond \
    -s trajectories/openmm_tip3p_1ns/gromacs_comparison/analysis.tpr \
    -f trajectories/openmm_tip3p_1ns/trajectory.xtc \
    -r 'all' -t 'all' -pf -nom \
    -cutoff 0.35 -hbr 0.35 -hba 30 -de O -ae O \
    -o trajectories/openmm_tip3p_1ns/gromacs_comparison/gromacs_triplets.ndx \
    -num trajectories/openmm_tip3p_1ns/gromacs_comparison/gromacs_counts.xvg

python validation/compare_gromacs.py --check-donor
```

`grompp` creates topology metadata for analysis. No GROMACS dynamics or minimization is run; the MDP settings do not modify the OpenMM coordinates or define how that simulation was performed. `-nom` retains hydrogen identity, and `-pf` records separate triplets for every frame.

## Geometry and interpretation

Both tools use a 3.5 Å donor–acceptor cutoff, oxygen donors/acceptors, bonded water hydrogens, and periodic boundaries. Angles differ:

| Calculation | Angle vertex | Criterion |
|---|---|---|
| GROMACS native | Donor | A–D–H at most 30° |
| Package / MDAnalysis native | Hydrogen | D–H–A greater than 150° |
| Matched-geometry diagnostic | Donor | A–D–H at most 30°, calculated with MDAnalysis distance routines |

The 30° and 150° thresholds are not equivalent because they use different vertices. Native triplet disagreement alone does not identify a software bug. The shared-library matched-geometry regression check tests whether topology, indexing, periodic boundaries, and geometric contact detection agree after aligning the angle definition. The package now offers the donor criterion through `--angle-definition donor`; its default remains hydrogen-centered. With `--check-donor`, the validation script checks the donor option against the shared-library matched-geometry regression calculation.

See the official [GROMACS hbond options](https://manual.gromacs.org/2026.1/onlinehelp/gmx-hbond.html) and [MDAnalysis hydrogen-bond implementation](https://docs.mdanalysis.org/2.11.0/_modules/MDAnalysis/analysis/hydrogenbonds/hbond_analysis.html).

## Recorded result: 520 waters, 10,000 XTC frames

The [saved result](openmm_tip3p_1ns_results.json) records input hashes, event metrics, and example mismatches.

| Comparison | GROMACS events | Comparison events | Shared events | Event Jaccard | Identical frames |
|---|---:|---:|---:|---:|---:|
| Native MDAnalysis geometry | 8,713,173 | 6,588,154 | 6,588,154 | 75.6114% | 0 / 10,000 |
| Matched donor-angle geometry | 8,713,173 | 8,713,175 | 8,713,173 | >99.9999% | 9,998 / 10,000 |

Every native MDAnalysis event appears in GROMACS; GROMACS reports 2,125,019 additional events under its broader donor-angle criterion. After matching angle geometry, the unique triplet pools agree exactly (382,534 triplets). Two event differences remain:

- Frame 2505, triplet `(304, 306, 1303)`: D–A distance approximately 3.50000011 Å, at the 3.5 Å boundary.
- Frame 3364, triplet `(1255, 1257, 1186)`: A–D–H angle approximately 29.9999433°, at the 30° boundary.

These near-threshold discrepancies are consistent with floating-point differences between the implementations. The result supports agreement for this TIP3P system after matching geometry; native definitions remain distinct. The implemented `--angle-definition donor` option was also checked on all 10,000 frames and reproduced these matched-geometry totals: see [donor-option results](donor_option_validation.json). No ACF comparison is claimed here.

## Outputs

Generated outputs are written under the local data directory and excluded from version control:

- `gromacs_triplets.ndx`: exact GROMACS triplets per frame;
- `gromacs_counts.xvg`: GROMACS count/time reference;
- `mdanalysis_triplets.tsv.gz`: package triplets on the same XTC frames;
- `per_frame.tsv`: counts, shared and source-specific events, and Jaccard scores;
- `summary.json`: aggregate event and unique-triplet overlap, example disagreements with distances and both angles, software versions, and input hashes.

Frame numbers are 0-based and atom indices are 1-based. The script checks all frame indices and cross-checks the parsed GROMACS counts and times against its XVG output. Native and matched comparisons report identical-frame counts as well as event overlap.

## Portable local archive

Run `python validation/package_water_inputs.py` to prepare
`trajectories/openmm_tip3p_1ns/water_validation_inputs.tar.gz`.
It bundles the XTC, exact GROMACS NDX reference, relative topology includes and
force-field files, scripts, results, and a per-file SHA256 manifest.
The original absolute-include topology is retained as `original_system.top`;
the portable `system.top` has a different hash because its include paths changed.
The trajectory and reference NDX bytes are unchanged. Extract the archive,
install requirements.txt, and run the reproduction commands from its root.
This is a local preparation, not a public deposit or DOI.

## Further checks

- `python validation/inspect_water_provenance.py` records the original simulation
  settings and checks the local DCD excerpt against three source frames; it needs
  access to the original local source directory.
- `python validation/inspect_boundary_events.py` records full-search and single-pair
  search results, later distances, and float32/float64 geometry diagnostics for the
  two residual events. GROMACS source predicates are linked in the JSON.
- `python validation/compare_compression.py` compares exact DCD/XTC event sets with
  the same topology and geometry, distinguishing net counts from changed events.
- `compare_gromacs.py` reads the GROMACS version from the recorded log and now
  writes `donor_option_validation.json` directly when `--check-donor` is selected. Its direct MDAnalysis geometry
  check shares distance routines with the application; GROMACS is the independent
  implementation.

The same-topology compression check found 29,415 DCD-only and 28,961 XTC-only
frame–triplet events, a symmetric difference of 58,376. The net count change is
only 454. These are distinct quantities. See `compression_comparison.json`.

For bounded runs, use `--start-frame` and exclusive `--stop-frame` with separate
`--output-dir` directories, keeping `--check-donor` when verifying the application
option. Merge disjoint adjacent ranges using
`python validation/merge_comparisons.py part0 part1 ... --output-dir combined`.
The merger unions exact unique-triplet pools instead of summing their counts.
