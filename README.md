# Blink and You Miss It: Frame Spacing, Lag Time and Memory in Hydrogen-Bond Correlation Analysis


The tutorial examines **sampling, the half-lag rule and memory use** through numerical examples calculated with native MDAnalysis.

The examples address three practical choices:

1. **Frame resolution:** One saved trajectory is analysed at intervals of 4, 8, 20, 40, 100 and 200 fs. Intermittent and continuous ACFs are compared using matched physical starting times.
2. **Maximum lag:** The native intermittent ACF is shown alongside the number of starting points that can contribute. Retaining only half the record's lag range preserves more eligible origins; it does not change the curve over the retained range or guarantee convergence.
3. **Memory use:** Fresh-process peak memory is measured with a trajectory reader and with all coordinates loaded into memory, using identical native ACF settings. Coordinate storage, retained contact events and working arrays are considered separately.

**Tutorial policy:** every main ACF and lifetime example follows `maximum lag <= half the analysed record span`, rounded down to an available frame. The analysis helper checks this limit. The full-lag curve is the sole explicitly labelled diagnostic exception, used to illustrate the loss of origin support. This policy retains native MDAnalysis averaging; contributing origins still vary with lag.

All contact detection and correlation calculations use native **MDAnalysis 2.11**. No custom detector or correlation estimator is introduced. `sample_time` is a native run-duration parameter; it is different from the saved-frame interval.

## Reproduction of molecular results

Dependencies are installed with:

```bash
python -m pip install -r requirements.txt
```

The two trajectory archives (3 GB in total) are available from the [fine-grid data release](https://github.com/askforarun/hbond-acf/releases/tag/fine-grid-data-v1). The following commands retrieve them and extract the inputs into the repository root:

```bash
base=https://github.com/askforarun/hbond-acf/releases/download/fine-grid-data-v1
curl -LO $base/hbond-acf-fine-water.tar
curl -LO $base/hbond-acf-fine-cellulose.tar
curl -LO $base/SHA256SUMS
sed -n '/hbond-acf-fine-.*\.tar$/p' SHA256SUMS | sha256sum -c -
tar -xf hbond-acf-fine-water.tar
tar -xf hbond-acf-fine-cellulose.tar
```

The analysis commands are:

```bash
python analysis/sampling_v2/analyze.py water
python analysis/sampling_v2/analyze.py cellulose
python analysis/sampling_v2/memory.py water reader --output-dir results/sampling_v2/memory
python analysis/sampling_v2/memory.py water memory --output-dir results/sampling_v2/memory
python analysis/sampling_v2/memory.py cellulose reader --output-dir results/sampling_v2/memory
python analysis/sampling_v2/memory.py cellulose memory --output-dir results/sampling_v2/memory
python analysis/sampling_v2/export_curves.py
python analysis/sampling_v2/plot.py
```

Alternatively, `sbatch analysis/sampling_v2/submit.slurm` requests 32 GiB for the local batch workflow. Each memory measurement runs in a fresh process. The script makes every frame of the 300 ps input available, but requests only three short ACF passes (1503 scheduled frame visits before possible early stopping) in both storage modes. The plotting script checks that both storage modes produce the same ACF.

The recalculated numerical outputs are under `results/sampling_v2/`. The small figure inputs are bundled under **`data/sampling_v2/`**, with checksums. A fresh source copy can redraw every figure without trajectories:

```bash
python analysis/sampling_v2/plot.py
```

The 350,000-atom coordinate budget is calculated by the plotter; a saved estimate file is not required. The option `--data-dir results/sampling_v2` selects freshly recalculated outputs for plotting; `export_curves.py` refreshes the bundled tables. The option `--output-dir` selects a separate folder for redrawn figures. The manuscript and regenerated figures are under `preprint_hbond_baseline/`. Old figure files are not reused.

## What “lifetime” means here

The reported quantity is the **area under the continuous-survival curve from 0 to 2 ps**, evaluated by trapezoidal integration. It is a finite-time lifetime estimate, without a fitted tail or extrapolation. Its sensitivity to frame spacing is part of the result. The 4 fs case is the finest available grid, not an established exact lifetime. Intermittent ACFs are shown to explain the initial decay; their area is not presented as a mean uninterrupted bond lifetime.

## Inputs and limitations

The water example contains 520 waters at 300 K; the dry cellulose example contains 32 DP8 chains at 600 K. Both have 300 ps records saved every 4 fs. These are examples of analysis choices, not a controlled comparison of chemistry or temperature. The resolution and lag-limit experiments use the first nominal 30 ps of each record. Molecular selections are water `name HW1 HW2` / `name OW`, and cellulose `name HO*` / `name O*`. Topology bonds identify the hydrogen's donor. Carbon-bound hydrogens are excluded from these cellulose curves.

The two ACF conventions use the same native `HydrogenBondAutoCorrel`, H–A < 2.5 Å, D–H–A > 150°, and periodic boundaries. Native normalization and starting-point schedules are retained. `HydrogenBondAnalysis.lifetime()` uses a different distance definition and is not substituted midway through a comparison.

The full fine-grid coordinates are public in the [fine-grid data release](https://github.com/askforarun/hbond-acf/releases/tag/fine-grid-data-v1). The older compact example can be retrieved with `python examples/fetch_data.py quickstart`, but its 0.1 ps frames **cannot reproduce the new 4 fs resolution experiment**. Native API demonstration scripts under `examples/` and supporting geometry/synthetic checks under `validation/` are retained as utilities, not the structure of the new manuscript.

No fitted infinite-time baseline, modulus inference, new calculator or superiority over MDAnalysis is claimed. Coarser sampling is deliberately introduced to measure its effect; it is not a memory fix that preserves the continuous observable.

## Large-system memory budgets

The event-history implementation accompanying [Sridhar, Macromolecules (2026)](https://doi.org/10.1021/acs.macromol.6c02082) is the source of the dense-history case study. The dimensional budgets below are estimates. They are not memory measurements reported in that publication.

An event-history algorithm can require a dense Boolean array of **frames × distinct observed triplets**. NumPy Boolean entries occupy one byte in this representation. A 12,500-frame record with one million distinct triplets therefore needs **11.64 GiB for that array alone**, before parsed events, Python objects and continuous-survival temporaries. This is an illustrative budget, not a measured large-system result.

The tutorial discusses dense history storage separately from the measured native-MDAnalysis coordinate-reader comparison.

The following command estimates payloads before allocation:

```bash
python analysis/sampling_v2/memory_budget.py --frames 12500 --triplets 1000000 --origin-bonds 10000
```

The helper performs integer arithmetic only and enforces the half-lag limit. It reports array payloads rather than promising a peak-RAM value. Large-system extensions can consider sparse histories, triplet batches or temporal chunks with boundary overlap, while preserving contact identity, the original origin schedule and normalization. These are implementation considerations; no additional correlation calculator is supplied.

## The 350,000-atom case in Figure 4

Figure 4a shows measured peak memory for the water and cellulose workflows. Figure 4b is an estimate: storing the positions of 350,000 atoms for 300 ps at 4 fs spacing needs **315 GB (293.4 GiB)**, before any other memory. It was not measured.

## Supporting checks

```bash
python -m pytest tests -q
```

Scripts use the [repository licence](LICENSE). Force-field inputs retain their own terms. AI assistance with scripts and drafting is disclosed in the manuscript; scientific interpretation and final verification remain the author's responsibility.
