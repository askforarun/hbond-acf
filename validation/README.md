# Native MDAnalysis and GROMACS geometry comparison

This comparison uses native `HydrogenBondAnalysis` on exactly the same XTC frames as GROMACS. Its reference-file parser only reads exported GROMACS triplets; no custom detector is used. The differing native angle definitions are deliberately retained. This is a demonstration of geometry sensitivity, not an exact-equivalence test.

The existing 1 ns benchmark must be present in `trajectories/openmm_tip3p_1ns/`, with `system.top`, force-field includes, `system.gro`, and `trajectory.xtc`. The prepared new archive's public upload is pending; an earlier benchmark is also preserved in the historical v0.4.0 release. The compact public quick-start data are a separate example.

## Reproduce

Use GROMACS 2024 or newer for the new `hbond -pf` implementation. The recorded run uses GROMACS 2026.1 and MDAnalysis 2.11.0. Activate an environment with GROMACS on PATH, and install requirements.txt.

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

python validation/compare_gromacs.py
```

`grompp` creates topology metadata for analysis. No GROMACS dynamics or minimization is run; the MDP settings do not modify the OpenMM coordinates or define how that simulation was performed. `-nom` retains hydrogen identity, and `-pf` records separate triplets for every frame.

## Geometry and interpretation

Both methods use a 3.5 Å donor–acceptor cutoff and topology-bonded water hydrogens. Native MDAnalysis uses D–H–A >150° (vertex at H); GROMACS uses A–D–H ≤30° (vertex at D). The thresholds are not complementary definitions of the same contact set. The result therefore illustrates sensitivity to geometric choices, not a failure of either program.

The native-MDAnalysis rerun confirms 8,713,173 GROMACS events and 6,588,154 MDAnalysis events, all shared. The script calculates the MDAnalysis events directly using `HydrogenBondAnalysis`, with `donors_sel=None`. Its outputs are saved in `validation/native_gromacs/`, including `summary.json`, `per_frame.tsv` and a compressed triplet table. The script checks frame indices, times and counts against the GROMACS XVG reference. Exported comparison atom indices are one-based; source frame labels are zero-based.

This comparison does not test the H–A geometry used by `HydrogenBondAutoCorrel`, does not demonstrate ACF agreement, and does not validate other molecules. Old matched-donor results in historical releases belong to the removed custom implementation.

See the official [MDAnalysis detector documentation](https://docs.mdanalysis.org/2.11.0/documentation_pages/analysis/hydrogenbonds.html) and [GROMACS options](https://manual.gromacs.org/2026.1/onlinehelp/gmx-hbond.html).
