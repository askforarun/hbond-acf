<div align="center">
  <h1>💧 HBOND-ACF</h1>
  <h3>Hydrogen-bond analysis with MDAnalysis</h3>
  <p><strong>Native MDAnalysis tutorial · Explicit geometry · Triplet export · Intermittent and continuous ACFs</strong></p>
</div>

---

## Overview

This repository accompanies **Hydrogen-Bond Analysis with MDAnalysis: A Practical Tutorial on Geometry, Correlations and Sampling**. The tutorial starts with native MDAnalysis detection and `lifetime()`. HBOND-ACF is an optional CLI and Python extension for donor-centred geometry, frame-resolved exports, and pooled correlations with fixed time origins.

Native MDAnalysis `lifetime()` does not provide endpoint-only intermittent recurrence. GROMACS 2026.1 [`gmx hbond`](https://manual.gromacs.org/2026.1/onlinehelp/gmx-hbond.html) has no ACF output; the separate [`hbond-legacy`](https://manual.gromacs.org/2026.1/onlinehelp/gmx-hbond-legacy.html) retains `-ac`. The optional estimator addresses that workflow gap.

The tool uses MDAnalysis internally for trajectory reading and contact geometry. It does not claim a new hydrogen-bond detector or a universally better estimator.

## Contents

- [Installation](#installation)
- [Public inputs and quick start](#public-inputs-and-quick-start)
- [Choosing the observable](#choosing-the-observable)
- [Optional CLI](#optional-cli)
- [Command reference](#command-reference)
- [Validation](#validation)
- [Reproducing the figures](#reproducing-the-figures)
- [Sampling and limitations](#sampling-and-limitations)
- [Data and provenance](#data-and-provenance)
- [AI-use disclosure](#ai-use-disclosure)

## Installation

Python **3.11 or newer** is required. MDAnalysis is restricted to the tested **2.11 series**. NumPy is required; the development extra adds plotting and pytest.

```bash
git clone https://github.com/askforarun/hbond-acf.git
cd hbond-acf
python -m pip install -e '.[dev]'
```

Released under the [MIT License](LICENSE). Included third-party force-field data retain their own attribution and terms.

## Public inputs and quick start

**Prepared v0.5.0 data release (public upload pending)** contains separate water and cellulose archives, approximately **1.2 GB and 1.5 GB**. Each contains a full 300 ps production record saved every **0.004 ps**, topology inputs and SHA256 manifests.

### Five-minute quick start: already public, 8.6 MB

From the repository root:

```bash
python examples/fetch_data.py quickstart
python examples/native_mdanalysis.py
python validation/validate_lifetime.py
```

This downloads the already published v0.4.0 compact archive. No new release or private input is needed. Both scripts default to:

| Setting | Value |
|---|---|
| Topology | `example_data/water/system.top`, read as ITP |
| Trajectory | `example_data/water/example.dcd` |
| Analysed interval | 300 stored frames, nominally 30 ps |
| Frame interval | 0.1 ps, `step=1` |
| Maximum lag | 20 frames = 2 ps |
| Origin spacing | 1 frame = 0.1 ps |
| Result | `results/native_continuous.csv` and metadata |

The coarse compact example teaches the API; it does not establish temporal convergence of continuous survival. Advanced figures use 0.004 ps frames. Native topology bonds assign donor–hydrogen pairs when `donors_sel=None`. Optional `--triplets-output results/native_hbonds.csv.gz` exports native rows with zero-based indices, omitting empty frames.

### Fine-grid examples

The prepared v0.5.0 water/cellulose archives match the advanced plots, but their public upload is pending. Once available:

```bash
python examples/fetch_data.py water
python examples/native_mdanalysis.py \
  --topology water/inputs/system.top \
  --trajectory water/output_0p004ps/trajectory.dcd \
  --step 1 --stop 7500 --tau-max 500 --window-step 250
```

This uses 30 ps at 0.004 ps spacing with a 2 ps maximum lag and 1 ps origin spacing. The downloader checks SHA256 hashes and refuses to overwrite conflicting files. Local archive verification is supported through `--archive` and `--checksums`.

## Choosing the observable

| Observable | Meaning | Implementation |
|---|---|---|
| Continuous survival | Present at every analysed frame | Native `lifetime(intermittency=0)` or this tool's `continuous` |
| Gap-tolerant survival | Short absences are filled before evaluating survival | Native `lifetime(intermittency=k)` |
| Endpoint-only intermittent correlation | Present initially and at the endpoint; intervening breaks unrestricted | This tool's `intermittent` |

**Positive MDAnalysis `intermittency` is not a direct reference for endpoint-only intermittent correlation.** For `ON → OFF → OFF → ON`, endpoint recurrence counts the final ON state. A one-frame gap tolerance does not bridge that absence; a two-frame tolerance does.

For continuous survival alone, native MDAnalysis is sufficient. When intermittent and continuous curves are compared directly, calculating both from the same triplets with the same origins and normalization separates the observable from estimator choices. `examples/compare_acf_conventions.py` implements this comparison and selects chemically appropriate hydrogens.

**Cellulose selections:** native topology-based detection must not use `name H*` indiscriminately: that includes carbon-bound hydrogens. The supplied native cellulose example selects `name HO*` and checks for exactly one bonded oxygen neighbour. Atom names must be checked for other topologies.

## Optional CLI

HBOND-ACF offers explicit hydrogen-centred or donor-centred angle definitions, topology-filtered donor–hydrogen pairing, fixed-origin pooled ACFs and one-based triplet export with empty frames retained.

```bash
hbond-acf \
  --topology water/inputs/system.top \
  --trajectory water/output_0p004ps/trajectory.dcd \
  --donors-sel 'name OW' --hydrogens-sel 'name HW1 HW2' \
  --acceptors-sel 'name OW' \
  --stop-frame 7500 --frame-step 1 \
  --angle-definition hydrogen --angle-cutoff-deg 150 \
  --bond-type intermittent --total-lag-window-ps 2 \
  --origin-spacing-ps 1 --output results/intermittent.dat \
  --triplets-output results/triplets.tsv.gz
```

Changing `--bond-type` to `continuous` selects uninterrupted saved-frame survival. For repeated ACFs, the Python API can reuse the same detected frames rather than rerunning detection. GROMACS NDX records are not application inputs; a separate validation-only reader handles them.

## Command reference

| Option | Meaning |
|---|---|
| `--topology`, `--trajectory` | Matching atom order and topology connectivity |
| `--donors-sel`, `--hydrogens-sel`, `--acceptors-sel` | Explicit selections |
| `--angle-definition hydrogen` | Default: D–H–A > cutoff, default 150° |
| `--angle-definition donor` | A–D–H ≤ cutoff, default 30° |
| `--angle-cutoff-deg` | Override the angle cutoff |
| `--distance-cutoff-a` | D–A cutoff, default 3.5 Å; neighbour search excludes ≤1 Å |
| `--start-frame`, `--stop-frame`, `--frame-step` | Source frame selection; stop is exclusive |
| `--dt-ps` | Selected-frame interval; checked against metadata |
| `--trust-dt-ps` | Explicitly override inconsistent trajectory timing |
| `--triplets-output` | TSV or `.tsv.gz`, including empty frames |
| `--output` | Two-column lag/ACF table with geometry headers |
| `--bond-type` | `intermittent` or `continuous` |
| `--total-lag-window-ps` | Maximum ACF lag, required for ACF output |
| `--origin-spacing-ps`, `--lag-spacing-ps` | Time controls, each defaulting to the analysed frame interval |

Each CLI output has a metadata JSON containing package version, input/code hashes, selections, geometry and sampling settings. ACF output requires both a bond type and an explicit maximum lag; there is no automatic lag choice.

## Validation

```bash
python test_hbond_acf.py
python preprint_hbond_baseline/validate_markov.py
python validation/validate_lifetime.py
```

- **Endpoint-only intermittent ACF:** stationary Markov predictions and a separate Boolean-matrix calculation. The reference constructs origin and lag lists independently; it does not import application sampling helpers.
- **Continuous survival:** the analytical/matrix checks above plus actual native MDAnalysis `lifetime(intermittency=0)` calls. Restricting native per-origin fractions to the application origins and weighting initial populations reproduces the pooled calculation to numerical tolerance. Native defaults need not match because their origin sets and normalization differ.
- **Triplet geometry:** an independent [GROMACS comparison](validation/README.md) on exactly the same XTC and atom order. Matching the angle definition leaves two near-cutoff event differences in the tested 520-water record. This validates geometry there, not cross-tool ACF equivalence or every molecular system.

## Reproducing the figures

After fetching the fine-grid water data (pending publication):

```bash
python validation/validate_lifetime.py \
  --topology water/inputs/system.top \
  --trajectory water/output_0p004ps/trajectory.dcd \
  --frame-step 1 --stop-frame 7500 --tau-max 500 \
  --origin-step 250 --output-dir validation/lifetime_comparison
python preprint_hbond_baseline/plot_continuous_lifetime.py
python preprint_hbond_baseline/plot_gromacs_comparison.py
```

The GROMACS figure reads the public recorded totals. To regenerate those totals, fetch its exact inputs with `python examples/fetch_data.py gromacs`, install GROMACS 2026.1, and follow [validation/README.md](validation/README.md).

For the paired observables and initial-window examples:

```bash
python examples/fetch_data.py cellulose
python examples/compare_acf_conventions.py water
python examples/compare_acf_conventions.py cellulose
python preprint_hbond_baseline/plot_acf_conventions.py
python analysis/fine_sampling/analyze.py water
python analysis/fine_sampling/analyze.py cellulose
python preprint_hbond_baseline/plot_tutorial_acfs.py
```

Analysis scripts recompute results from coordinates; plot scripts redraw those results. Full-record detection/matrix calculations can require substantial memory; the supplied batch settings request 64 GB. Worked-window curves use one initial window per duration, without averaging across separate trajectory windows or shaded bands.

## Sampling and limitations

Native MDAnalysis `lifetime()` supports a maximum lag through `tau_max` in analysed frame steps. It uses available origins at each lag and averages per-origin fractions. This tool uses a fixed origin list and pools bonded counts, weighting origins by initial bond populations. **Neither is universally better.**

With `N` frames and maximum lag `L`, this implementation requires `2L <= N`, keeping eligible origins `0…N-L-1`. This half-window rule is an implementation safeguard, not a unique capability, convergence proof or accuracy guarantee. Origin/lag spacings round to whole frame steps; the last eligible origin and requested final lag are retained.

Continuous survival depends on temporal resolution. The primary native example uses every stored 0.004 ps frame (`step=1`). Deliberately using 0.008 ps instead increased the truncated 0–2 ps continuous-ACF area by **3.05% for water and 5.48% for cellulose** in the recorded sensitivity check ([values](validation/frame_resolution.json)); these are not universal bond lifetimes. Nearby origins and coupled triplets are not independent replicates. A smooth tail does not establish a long-time plateau, bond energy or elastic modulus. The CLI does not estimate uncertainty.

## Data and provenance

[Public repository](https://github.com/askforarun/hbond-acf) · [v0.5.0 inputs](https://github.com/askforarun/hbond-acf/releases/tag/v0.5.0) · [Paper](preprint_hbond_baseline/main.pdf)

Water uses the CHARMM-modified TIP3P OpenMM model at 300 K. Dry cellulose comprises 32 finite DP8 chains at 600 K after the documented 21-step protocol and 2 ns NPT equilibration. Production is 300 ps for both. These are different materials and conditions, not a controlled temperature comparison. The fixed-topology cellulose model does not simulate chemical degradation. Provenance and source settings accompany the archives and scripts.

No archival DOI has been assigned. GitHub release assets provide versioned downloads but are not a Zenodo deposit.

## AI-use disclosure

OpenAI Codex assisted with software, analysis scripts, tests, and manuscript drafting and revision. Anthropic Claude supplied review and reproducibility feedback; xAI Grok supplied earlier review feedback. Scientific interpretation, verification and the final text remain the author's responsibility.
