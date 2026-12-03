<div align="center">
  <h1>💧 HBOND-ACF</h1>
  <h3>Calculate hydrogen-bond triplets. Follow their dynamics.</h3>
  <p><strong>🔬 MDAnalysis trajectories · 🔗 Topology-based donor–hydrogen pairing · 📈 Intermittent and continuous ACFs</strong></p>
  <p><strong>📦 Compressed triplet export · ⏱️ Frame-spacing checks · 🧪 Analytic and trajectory tests</strong></p>
</div>

---

# Overview

**HBOND-ACF calculates hydrogen-bond triplets and existence autocorrelation functions directly from molecular dynamics trajectories using MDAnalysis.** Use the command line or Python API to detect donor–hydrogen–acceptor contacts, export frame-resolved triplets, and calculate intermittent or continuous ACFs.

## Key Features

- **🔗 Topology-based pairing**: Assign donors to hydrogens using bond connectivity and explicit atom selections.
- **🔬 Geometric detection**: Choose a hydrogen-centered or donor-centered angle criterion, with donor–acceptor distance cutoffs and periodic boxes when present.
- **📈 Two ACF conventions**: Track reformation with intermittent correlations or uninterrupted survival with continuous correlations.
- **📦 Triplet export**: Write TSV or gzip-compressed TSV, independently of ACF calculation.
- **⏱️ Timing validation**: Infer selected-frame spacing and check supplied spacing against trajectory metadata.

## What This Tool Does

**Typical workflow:**

1. Provide a topology and a trajectory with matching atom order.
2. Select donor atoms, donor hydrogens, and acceptor atoms.
3. Detect hydrogen-bond triplets on the selected frames.
4. Export triplets, calculate an ACF, or request both outputs.

**Input → Output Mapping**

| Input | Purpose | Output |
|---|---|---|
| Topology | Atom identities and donor–hydrogen connectivity | 1-based atom triplets |
| Trajectory | Coordinates, optional periodic boxes, and frame times | Frame-resolved contacts |
| Selections and cutoffs | Define the contact population | Triplet TSV, optionally compressed |
| ACF convention and sampling settings | Define the correlation estimator | Two-column lag-time/ACF table |

## Table of Contents

- [Open Source](#open-source)
- [Research scope and evidence](#research-scope-and-evidence)
- [Citation](#citation)
- [Platform Compatibility](#platform-compatibility)
- [What You Need](#what-you-need)
- [Quick Start](#quick-start)
- [Installation](#installation)
- [Command Reference](#command-reference)
- [How It Works](#how-it-works)
- [Tutorial](#tutorial)
- [Validation](#validation)
- [Contributing](#contributing)

## Open Source

Released under the [MIT License](LICENSE).

## Research scope and evidence

The accompanying manuscript is a practical tutorial on topology-based hydrogen-bond triplets, geometric validation against GROMACS, intermittent and continuous ACFs, fixed time origins, and finite-lag comparisons. It illustrates the half-window safeguard and sampling variability without inferring bond strength or mechanical properties.

This implementation targets fixed-connectivity molecular trajectories. Donor–hydrogen pairs come from topology bonds; proximity alone does not assign them. Selections are evaluated once and retained over the selected trajectory interval. Reactive trajectories and time-dependent atom selections require a different treatment.

The test suite includes synthetic geometry, nearby unbonded donors, timing overrides, hand-calculated correlations, and command-line trajectory processing. A local OpenMM example contains 520 TIP3P waters and 10,000 frames at 0.1 ps spacing. Large trajectory inputs and their generated results are excluded from version control.

GROMACS index-file input and backend-comparison commands have been removed. The CLI does not read `.ndx` files. A successful calculation is not evidence of agreement with another hydrogen-bond definition.

## Citation

When reporting results, include the software version, MDAnalysis version, selections, cutoffs, analyzed frame interval, spacing, ACF convention, and time-origin sampling. Please also cite MDAnalysis as requested in its [citation guidance](https://www.mdanalysis.org/pages/citations/). No project DOI is specified in this checkout.

## Platform Compatibility

The current tests were run on Linux with Python 3.12 and MDAnalysis 2.11. Other platforms have not been verified in this checkout.

## What You Need

- **Python**: 3.10 or newer, with a compatible MDAnalysis release.
- **Dependencies**: NumPy and MDAnalysis; both are installed with the package.
- **Topology and trajectory**: MDAnalysis-readable files with identical atom order.
- **Connectivity**: Each selected hydrogen must have exactly one bonded neighbor. Its neighbor must match the donor selection to participate.
- **Frame times**: Uniformly spaced selected frames, or an explicit trusted spacing if metadata is unreliable.
- **Periodic boxes**: Needed to count contacts across periodic boundaries; without boxes, MDAnalysis uses nonperiodic geometry.

A PDB can lack bond records. Supply a topology containing explicit donor–hydrogen bonds; connectivity is not inferred or assigned by this tool.

## Quick Start

Install from this checkout, then calculate triplets from the local OpenMM dataset:

```bash
python -m pip install -e .
hbond-acf \
    --topology trajectories/openmm_tip3p_1ns/system.top \
    --trajectory trajectories/openmm_tip3p_1ns/trajectory.dcd \
    --donors-sel 'name OW' \
    --hydrogens-sel 'name HW1 HW2' \
    --acceptors-sel 'name OW' \
    --dt-ps 0.1 \
    --triplets-output results/triplets.tsv.gz
```

The `.top` is read directly by MDAnalysis with `topology_format="ITP"`; no ParmEd or PSF conversion is used. Its included `.itp` files must be accessible at the paths declared in the topology. Atom names here are `OW`, `HW1`, and `HW2`. Both `trajectory.dcd` and `trajectory.xtc` are retained. Either supplies coordinates and periodic boxes during analysis; `system.gro` is retained as the simulation’s original coordinate input.

These input files are local data, not bundled package examples. Replace the paths and selections for your system.

## Installation

### Install HBOND-ACF

From the repository root:

```bash
python -m pip install -e .
hbond-acf --help
```

Alternatively, install dependencies and run the script directly:

```bash
python -m pip install -r requirements.txt
python hbond_acf.py --help
```

MDAnalysis 2.11.x is required; this is the tested release series for the topology-pairing integration. Install optional test and plotting dependencies with `python -m pip install -e '.[dev]'`. MDAnalysis is a required dependency. There is no separate optional backend installation.

## Command Reference

| Argument | Required | Description |
|---|---|---|
| `--topology` | yes | MDAnalysis-readable topology |
| `--trajectory` | yes | MDAnalysis-readable trajectory |
| `--donors-sel` | yes | Static donor atom selection |
| `--hydrogens-sel` | yes | Static donor-hydrogen selection |
| `--acceptors-sel` | yes | Static acceptor atom selection |
| `--triplets-output` | output choice | Triplet TSV; `.gz` enables compression |
| `--output` | output choice | ACF text file; requires convention and lag window |
| `--bond-type` | for ACF | `intermittent` or `continuous` |
| `--total-lag-window-ps` | for ACF | Maximum requested lag in ps |
| `--distance-cutoff-a` | optional | Donor–acceptor cutoff in Å; default `3.5` |
| `--angle-definition` | optional | Angle vertex: `hydrogen` (default) or `donor` |
| `--angle-cutoff-deg` | optional | Default `150` for hydrogen (angle > cutoff), `30` for donor (angle ≤ cutoff) |
| `--start-frame` | optional | First frame, inclusive; default `0` |
| `--stop-frame` | optional | Last boundary, exclusive; default trajectory end |
| `--frame-step` | optional | Analyze every Nth frame; default `1` |
| `--dt-ps` | optional | Effective spacing between selected frames; otherwise inferred |
| `--trust-dt-ps` | optional | Explicitly override unreliable timing; requires `--dt-ps` |
| `--origin-spacing-ps` | optional | Approximate origin spacing; default selected-frame spacing |
| `--lag-spacing-ps` | optional | Approximate reported lag spacing; default selected-frame spacing |
| `-h`, `--help` | optional | Show command help |

Provide at least one of `--triplets-output` and `--output`. At least two selected frames are required. All times are in ps; distances are in Å; angles are in degrees.

## How It Works

1. **Load and validate** the topology, trajectory, selections, frame range, and timing.
2. **Read connectivity** from topology bonds using MDAnalysis, applying the donor selection.
3. **Detect contacts** using MDAnalysis HydrogenBondAnalysis and MDAnalysis distance/angle routines for the selected geometry. Its donor–acceptor search also excludes distances at or below 1 Å.
4. **Export triplets** with original 0-based trajectory frame numbers and 1-based atom indices. Empty frames are retained as rows with blank atom columns. Exported TSV is an output format; the CLI takes topology/trajectory inputs.
5. **Calculate correlations**, when requested, over the union of observed triplets.

### Angle definitions

Choose the angle vertex explicitly when matching another analysis:

| Option | Angle | Acceptance | Default cutoff |
|---|---|---|---|
| `--angle-definition hydrogen` | D–H–A, vertex at hydrogen | Angle > cutoff | 150° |
| `--angle-definition donor` | A–D–H, vertex at donor | Angle ≤ cutoff | 30° |

The default remains `hydrogen`, preserving existing results. For GROMACS-style geometry, add:

```bash
--angle-definition donor --angle-cutoff-deg 30
```

Both modes use topology donor–hydrogen bonds, the same donor–acceptor cutoff, and MDAnalysis periodic-boundary routines. They measure the angle at different atoms; subtracting one threshold from 180° does not make the definitions equivalent. Near-cutoff numerical differences can remain across implementations.

The Python API accepts `angle_definition="donor", angle_cutoff_deg=30`. Its original `d_h_a_angle_cutoff` keyword remains available for hydrogen-centered angles only and cannot be combined with `angle_cutoff_deg`.

CLI exports write a companion `<output>.metadata.json` for every output, with package version, top-level input SHA256 hashes, and implementation hashes, recording the selected angle definition, resolved cutoff, distance cutoff, selections, frame range, and effective spacing. ACF headers also state the geometry.

### Correlation conventions

For each triplet, let `h_i(t)` be 1 when bonded and 0 otherwise.

- **Intermittent** counts bonds present at both the origin and the later frame, allowing breaks and reformation between them.
- **Continuous** requires presence at every sampled frame between the origin and the later frame. Continuity resets independently at each origin.

Both estimators pool bonded-pair counts over eligible origins before normalization. They do not equally average separately normalized origin fractions. Every lag uses the same origin range. With `N` frames and `L = round(window_ps / dt_ps)`, origins span `0` through `N-L-1`, and `2L <= N` is required.

Origin and lag spacings round to whole frame steps, with a minimum of one frame. The final eligible origin and final requested lag are appended when the spacing would otherwise omit them. Subsampling can miss breaks between analyzed frames, especially for continuous ACFs.

### Memory

Detection retains frame-resolved triplets in memory. ACF calculation additionally allocates a dense boolean matrix with `N_frames × N_unique_triplets` elements, plus working arrays. Long diffusive water trajectories can accumulate many unique triplets. Use a bounded analysis interval or deliberate frame subsampling when memory is limited. Independently normalized interval ACFs need their bonded-origin denominators for correct pooled averaging.

## Tutorial

### CLI: triplets and an intermittent ACF

Use the first 100 frames of the local OpenMM example for a small calculation:

```bash
hbond-acf \
    --topology trajectories/openmm_tip3p_1ns/system.top \
    --trajectory trajectories/openmm_tip3p_1ns/trajectory.dcd \
    --donors-sel 'name OW' --hydrogens-sel 'name HW1 HW2' \
    --acceptors-sel 'name OW' \
    --stop-frame 100 --dt-ps 0.1 \
    --bond-type intermittent --total-lag-window-ps 1 \
    --output results/intermittent.txt \
    --triplets-output results/triplets_100frames.tsv.gz
```

For a continuous ACF, use `--bond-type continuous`. Output starts with two comment lines, followed by lag time in ps and ACF value.

### Python API

```python
from hbond_acf_mdanalysis import read_mdanalysis_frames, write_triplets_tsv
from hbond_acf import compute_hbond_acf_from_frames, union_hbond_triplets

frames, dt_ps = read_mdanalysis_frames(
    "trajectories/openmm_tip3p_1ns/system.top",
    "trajectories/openmm_tip3p_1ns/trajectory.dcd",
    donors_sel="name OW", hydrogens_sel="name HW1 HW2",
    acceptors_sel="name OW", stop=100,
)
write_triplets_tsv("results/triplets.tsv.gz", frames)
result = compute_hbond_acf_from_frames(
    frames, triplets=union_hbond_triplets(frames), dt_ps=dt_ps,
    sample_time_ps=1.0, bond_type="intermittent",
)
print(result["time_ps"], result["acf"])
```

The core frame-based estimator remains available for in-memory Python workflows. It assumes that the caller supplies ordered, uniformly spaced frames.

## Validation

Run the suite without a test-runner dependency:

```bash
python test_hbond_acf.py
```

Or use pytest if installed:

```bash
python -m pytest -q
```

Tests cover exact toy-trajectory ACF values, continuous/intermittent invariants, topology pairing, absent connectivity, invalid timing, frame mapping, compressed exports, and CLI outputs. Removed NDX input and comparison flags are explicitly rejected.

For a separate comparison against GROMACS post-processing on the same XTC frames, see [GROMACS triplet validation](validation/README.md). It reports exact triplet overlap and distinguishes the tools' different angle definitions. NDX parsing is confined to that validation script.

## Contributing

Include a small reproducible case for changes to detection or normalization. Keep topology and trajectory atom order consistent, state geometry and timing assumptions, and run the test suite. Avoid committing large trajectory files or generated analysis results.


The CLI does not estimate bootstrap uncertainty. Comparisons require an assessment of temporal dependence and observation-window sensitivity.

## MDAnalysis-first tutorial

The manuscript is **Hydrogen-Bond Analysis with MDAnalysis: A Practical Tutorial on Geometry, Correlations and Sampling**. It starts with native detection and `lifetime()`; the CLI and fixed-origin estimator are optional extensions.

```bash
python examples/native_mdanalysis.py --topology water/inputs/system.top \
  --trajectory water/output_0p004ps/trajectory.dcd \
  --step 2 --stop 7500 --tau-max 250 --window-step 125
```

These settings analyse 30 ps at 0.008 ps spacing, with a 2 ps maximum lag and 1 ps origin spacing. The script uses topology donor-H bonds by leaving native `donors_sel=None`. Native `lifetime()` is sufficient for continuous survival alone. If endpoint-only intermittent and continuous ACFs are compared directly, using our implementation for both keeps time origins and pooling consistent; native continuous survival remains a validation reference.

## Why use HBOND-ACF alongside MDAnalysis?

MDAnalysis supplies the trajectory readers, geometry routines, and `HydrogenBondAnalysis.lifetime()`. HBOND-ACF adds an explicit donor-centred angle option alongside the native hydrogen-centred criterion, a recorded same-frame GROMACS geometric check, pooled intermittent endpoint correlations with fixed time origins, and frame-resolved triplet export through a small CLI. It does not replace MDAnalysis or claim a new hydrogen-bond detector.

`lifetime(intermittency=0)` calculates continuous saved-frame survival. Positive `intermittency` fills gaps up to a specified number of frames; it is not the same as counting only endpoint presence with arbitrarily many intervening breaks. Native `lifetime()` averages per-origin fractions with lag-dependent available origins; this tool pools bonded counts over one fixed origin set. Therefore native curves need not be numerically identical.

### Continuous example and lifetime validation

```bash
hbond-acf --topology water/inputs/system.top \
    --trajectory water/output_0p004ps/trajectory.dcd \
    --donors-sel 'name OW' --hydrogens-sel 'name HW1 HW2' \
    --acceptors-sel 'name OW' --angle-definition hydrogen \
    --stop-frame 7500 --frame-step 2 --bond-type continuous \
    --total-lag-window-ps 2 --origin-spacing-ps 1 --output results/continuous.dat
python validation/validate_lifetime.py
```

The validation uses actual MDAnalysis `lifetime()` calls on identical water contact records and a synthetic constant-count case. The water example agrees exactly after the native per-origin survival fractions are restricted to the fixed origin list and weighted by the initial bond counts. The measured native difference is recorded in the validation JSON; the synthetic case agrees directly. These results validate the continuous survival operation under matched conventions, not universal equivalence of default estimators. See `validation/lifetime_comparison/results.json`.

## AI-use disclosure

OpenAI Codex assisted with software development, analysis scripts, tests, and manuscript drafting and revision. Scientific interpretation and final verification remain the author's responsibility. This statement requires author review before submission; it does not claim that an independent human audit has already been completed.

## Public code and example data

Repository: https://github.com/askforarun/hbond-acf

Version v0.4.0 release: https://github.com/askforarun/hbond-acf/releases/tag/v0.4.0

The release includes compact examples, the complete 300 ps water record plus cellulose on the tutorial 0.2 ps analysis grid, and the exact GROMACS benchmark inputs. The raw 0.02 ps cellulose trajectory is not included. Archives contain relative topology includes and SHA256 manifests. These are GitHub release deposits, with no DOI assigned.

```bash
gh release download v0.4.0 --repo askforarun/hbond-acf \
  --pattern 'hbond-acf-worked-records.tar.gz'
tar -xzf hbond-acf-worked-records.tar.gz
python validation/validate_lifetime.py \
  --trajectory water/output/trajectory.dcd --frame-step 1 \
  --stop-frame 300 --tau-max 20 --origin-step 1
```

Extract the compact example-data archive to use `example_data/water/system.top` and `example_data/water/example.dcd`. These small coordinate examples are shorter than the manuscript records. The separate worked-record archive supports the manuscript window-length exercise.

### Choosing between estimators

Neither estimator is universally better. Native MDAnalysis `lifetime()` uses more available origins at short lags and averages per-origin fractions. HBOND-ACF uses the same origins at every lag and pools counts, weighting origins by their initial bond populations. MDAnalysis supports `tau_max`, so users can also choose a half-record maximum lag there. HBOND-ACF's half-window safeguard is an explicit restriction, not a missing MDAnalysis feature or a guarantee of accuracy. The tutorial comparison uses the same continuous observable and contact records and states differences in record duration, origins and normalization.

The latest stable MDAnalysis release checked on 4 December 2026 is 2.11.0, already used by the tested environment.

The v0.4.0 archives are historical coarse-grid examples. The current manuscript figures use replacement 0.004 ps production records analysed at 0.008 ps; their numerical tables are in the repository, but those replacement coordinate trajectories have not yet been added to a versioned public data release. The historical archive alone does not reproduce the current fine-grid figures.

### What each validation checks

- **Endpoint-only intermittent ACF:** analytical Markov predictions and a separate matrix calculation with the same origins. Positive MDAnalysis `intermittency` is not a direct reference for this observable.
- **Continuous saved-frame survival:** analytical/matrix checks and native `lifetime(intermittency=0)`, with origins and normalization matched when equality is asserted.
- **Geometric triplets:** an independent GROMACS comparison on the same coordinates with matched angle definitions.

For `ON → OFF → OFF → ON`, endpoint-only recurrence counts the final ON state. A one-frame gap tolerance does not bridge the absence; a two-frame tolerance does. A regression test records this distinction.
