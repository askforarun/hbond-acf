<div align="center">
  <h1>💧 Hydrogen-Bond Analysis with MDAnalysis</h1>
  <h3>A practical tutorial on geometry, correlations and sampling</h3>
  <p><strong>Native MDAnalysis · Triplet export · Intermittent and continuous correlations</strong></p>
</div>

---

## Overview

This repository accompanies **Hydrogen-Bond Analysis with MDAnalysis: A Practical Tutorial on Geometry, Correlations and Sampling**. All hydrogen-bond detection and correlation calculations use native **MDAnalysis 2.11**. The previous custom calculator and installable package have been removed; earlier implementations remain in Git history and historical releases.

MDAnalysis already supplies both continuous and intermittent correlations through [`HydrogenBondAutoCorrel`](https://docs.mdanalysis.org/2.11.0/documentation_pages/analysis/hbond_autocorrel.html). Its separate `HydrogenBondAnalysis.lifetime()` method calculates continuous or gap-tolerant survival. The tutorial explains these choices, their different geometry controls, and a same-frame geometric comparison with GROMACS.

## Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [Choosing the observable](#choosing-the-observable)
- [Geometry and connectivity](#geometry-and-connectivity)
- [Maximum time and sampling](#maximum-time-and-sampling)
- [Worked examples](#worked-examples)
- [Checks and limitations](#checks-and-limitations)
- [Data and manuscript](#data-and-manuscript)
- [AI-use disclosure](#ai-use-disclosure)

## Installation

Python 3.11 or newer is recommended. The dependency file selects the tested MDAnalysis 2.11 series and installs plotting and test dependencies.

```bash
git clone https://github.com/askforarun/hbond-acf.git
cd hbond-acf
python -m pip install -r requirements.txt
```

There is no `hbond-acf` command or custom calculation package to install. The repository scripts demonstrate native APIs and save their outputs.

## Quick start

The existing public example archive is approximately 8.6 MB:

```bash
python examples/fetch_data.py quickstart
python examples/native_autocorrelation.py
```

This runs both continuous and intermittent native autocorrelations on 300 water frames at 0.1 ps spacing. Results appear in `results/native_autocorrelation/acf.csv`, with MDAnalysis version, geometry and sampling settings in `metadata.json`. The example uses a 2 ps maximum separation and 10 native starting points. It demonstrates the API, not convergence of a continuous lifetime at this relatively coarse frame spacing.

The separate native detection and `lifetime()` example also exports triplets:

```bash
python examples/native_mdanalysis.py \
    --triplets-output results/native_hbonds.csv.gz
```

Exported native columns are frame, donor, hydrogen, acceptor, distance and angle. Atom indices are **zero-based**; frames with no contacts have no rows. This example uses its own stated geometry and estimator, so its curve is not an exact numerical cross-check of `HydrogenBondAutoCorrel`.

## Choosing the observable

| Native calculation | What is counted? |
|---|---|
| `HydrogenBondAutoCorrel(..., bond_type="intermittent", time_cut=None)` | Contacts present at the origin and again at the specified time, allowing intervening breaks. |
| `HydrogenBondAutoCorrel(..., bond_type="continuous")` | Contacts remaining present at every analysed frame since the origin. |
| `HydrogenBondAnalysis.lifetime(intermittency=0)` | Continuous survival of detected hydrogen–acceptor pairs. |
| `HydrogenBondAnalysis.lifetime(intermittency=k)` | Gaps of up to `k` analysed frames are filled before survival is calculated. |

Intermittent correlation describes recurrence at a later time. Gap-tolerant survival describes persistence of a bonding episode under a specified interruption tolerance. They need not agree. For ON–OFF–OFF–ON, recurrence counts the final ON state, while survival bridges the gap only when the permitted tolerance is at least two frames. None of these observables alone measures bond energy or elastic modulus.

## Geometry and connectivity

The two native MDAnalysis APIs use **different distance definitions**:

| API and tutorial settings | Distance | Angle |
|---|---|---|
| `HydrogenBondAutoCorrel` | H–A < 2.5 Å | D–H–A > 150° |
| `HydrogenBondAnalysis` | D–A ≤ 3.5 Å, native lower-distance exclusion | D–H–A > 150° |
| GROMACS geometry example | D–A ≤ 3.5 Å | A–D–H ≤ 30° |

These explicitly chosen tutorial cutoffs are not interchangeable defaults. In particular, the two angle vertices do not define equivalent contact sets. The [GROMACS comparison](validation/README.md) illustrates this with identical coordinates; it is not a correlation-equivalence test.

Topology bonds determine donor–hydrogen connectivity. GROMACS `.top` inputs are loaded directly with `topology_format="ITP"` and accessible includes; no ParmEd, PSF conversion or water connectivity helper is needed. DCD and XTC are supported through MDAnalysis readers when topology atom ordering matches.

Water selections are `name HW1 HW2` and `name OW`. The cellulose examples use `name HO*` and `name O*`, excluding carbon-bound hydrogens. `find_hydrogen_donors()` constructs donors aligned with the selected hydrogens. The example script checks each selected hydrogen has one O/N donor; other donor chemistry requires an appropriate selection and adaptation of this example check.

## Maximum time and sampling

For both ACFs:

```bash
python examples/native_autocorrelation.py --max-time-ps 5 --nruns 20
```

`--max-time-ps` is a convenience control for native `sample_time` and `nsamples`, not a custom estimator. It selects every stored frame up to the requested separation rounded down to the available grid. The native stop is exclusive; requesting separations 0 through 2 ps on a 0.1 ps grid requires 21 points. The script records the actual returned time grid.

Native MDAnalysis does **not** impose a half-record rule. A maximum time below half the record can be a useful sampling choice, but it does not prove convergence or independent sampling. `nruns` sets the number of native starting points, distributed through the record. Later runs may be truncated, so fewer origins can contribute at long times. Native averaging is over per-run normalized curves, not the former custom pooled estimator. There is no additional averaging over separate observation windows in the tutorial plots.

For the separate `lifetime()` API, `tau_max` sets maximum separation in analysed frame steps and `window_step` controls origin spacing. Every stored frame should be analysed (`step=1`) for continuous survival; subsampling can miss interruptions. Plot labels **Time (ps)** mean separation from the time origin, not absolute simulation time.

## Worked examples

Local fine-grid inputs comprise separate 300 ps water (300 K) and dry DP8 cellulose (600 K) records saved every 0.004 ps. Both ACF conventions now use native `HydrogenBondAutoCorrel`, with the same H–A cutoff and hydrogen-centred angle. The first 30 ps illustrates continuous versus intermittent behaviour. Initial records of 50, 100, 150 and 300 ps illustrate observation-length sensitivity.

```bash
python examples/compare_acf_conventions.py water
python examples/compare_acf_conventions.py cellulose
python analysis/fine_sampling/analyze.py water
python analysis/fine_sampling/analyze.py cellulose
python preprint_hbond_baseline/plot_acf_conventions.py
python preprint_hbond_baseline/plot_tutorial_acfs.py
```

These longer analyses use 30 native starting points per record and may take substantial time and memory. Their coordinates must be present locally: public upload of the prepared fine-grid archives is still pending. The quick start above is already public and does not require these files. Native analysis outputs are written under `water/native_acfs/` and `cellulose/native_acfs/`. Nested observation windows are not independent replicates; their spread is not an uncertainty estimate.

## Checks and limitations

```bash
python -m pytest tests -q
python preprint_hbond_baseline/validate_markov.py
```

The analytical demonstration generates coordinates encoding independent ON/OFF contacts, runs the native correlation API, and compares it with known switching-model predictions. A direct matrix count checks the same single origin independently, using a tolerance appropriate for native float32 outputs. These are checks of the documented workflow, not validation of a separate calculator or proof of molecular convergence.

The GROMACS comparison is reproduced with native `HydrogenBondAnalysis`; see [validation instructions](validation/README.md). It concerns geometric sensitivity on one water system, not validation of cellulose or ACF equality across programs.

Frame spacing, geometry, starting points and normalization all affect results. Tail smoothness does not establish a long-time plateau. Repeated or suitably blocked records are needed to assess uncertainty with temporal dependence. Native trajectory loading and distance calculations still consume memory; no claim of unlimited scalability is made. No fitted lifetime, bond strength or mechanical modulus is inferred here.

## Data and manuscript

The tutorial source is [main.tex](preprint_hbond_baseline/main.tex), with a compiled PDF alongside it. Existing v0.4.0 example data remain available from GitHub releases. Historical release code and outputs document the previous calculator and should not be used as native-only results. No new PyPI upload or data-archive publication is part of this revision. Included third-party force fields retain their original terms; repository scripts are covered by [LICENSE](LICENSE).

## AI-use disclosure

OpenAI Codex assisted with scripts, testing and manuscript drafting. Anthropic Claude provided review and reproducibility feedback; xAI Grok provided earlier review feedback. Scientific verification, interpretation and the final text remain the author's responsibility.
