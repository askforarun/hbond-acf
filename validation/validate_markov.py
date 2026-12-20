"""Check native MDAnalysis correlations against known switching probabilities.

Synthetic coordinates encode separated O-H...O contacts. No custom hydrogen-bond
or correlation implementation is used to produce the measured curves.
"""
from pathlib import Path
import json
import numpy as np
import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
from MDAnalysis.analysis.hydrogenbonds.hbond_autocorrel import HydrogenBondAutoCorrel


def coordinate_universe(states):
    states = np.asarray(states, dtype=bool)
    nframes, nbonds = states.shape
    xyz = np.zeros((nframes, 3 * nbonds, 3), dtype=np.float32)
    base = np.arange(nbonds) * 10.
    xyz[:, 0::3, 0] = base
    xyz[:, 1::3, 0] = base + 1.
    xyz[:, 2::3, 0] = base + np.where(states, 2.8, 6.)
    u = mda.Universe.empty(3 * nbonds)
    u.add_TopologyAttr('names', ['O', 'H', 'O'] * nbonds)
    u.add_TopologyAttr('bonds', [(3*i, 3*i+1) for i in range(nbonds)])
    u.load_new(xyz, format=MemoryReader, dt=1.)
    return u


def native_curves(states, max_steps):
    u = coordinate_universe(states)
    measured = {}
    for kind in ['continuous', 'intermittent']:
        analysis = HydrogenBondAutoCorrel(
            u, donors=u.atoms[0::3], hydrogens=u.atoms[1::3],
            acceptors=u.atoms[2::3], bond_type=kind,
            dist_crit=2.5, angle_crit=150, pbc=False, time_cut=None,
            sample_time=np.nextafter(float(max_steps+1), np.inf),
            nsamples=max_steps+1, nruns=1,
        )
        analysis.run()
        measured[kind] = analysis.solution['results'].copy()
    return measured


def main():
    rng = np.random.default_rng(614802)
    nrecords, nframes, nbonds, max_steps = 100, 100, 40, 40
    retained = .90
    output = dict(MDAnalysis=mda.__version__, seed=614802, independent_records=nrecords,
                  bonds_per_record=nbonds, retained_probability=retained,
                  origin='frame zero only; nruns=1', cases=[])
    max_matrix_error = 0.
    for p in [.2, .5, .8]:
        records = {kind: [] for kind in ['continuous', 'intermittent']}
        for _ in range(nrecords):
            states = np.empty((nframes, nbonds), dtype=bool)
            states[0] = rng.random(nbonds) < p
            for t in range(1, nframes):
                states[t] = np.where(rng.random(nbonds) < retained,
                                     states[t-1], rng.random(nbonds) < p)
            measured = native_curves(states, max_steps)
            initial = states[0]
            reference = {
                'intermittent': states[:max_steps+1, initial].mean(axis=1),
                'continuous': np.logical_and.accumulate(states[:max_steps+1, initial], axis=0).mean(axis=1),
            }
            for kind in records:
                error = float(np.max(np.abs(measured[kind]-reference[kind])))
                max_matrix_error = max(max_matrix_error, error)
                if error > 2e-7:
                    raise AssertionError(f'{kind} matrix difference: {error}')
                records[kind].append(measured[kind])
        lag = np.arange(max_steps+1)
        predictions = {'intermittent': p+(1-p)*retained**lag,
                       'continuous': (retained+(1-retained)*p)**lag}
        case = dict(p=p, curves={})
        for kind, samples in records.items():
            samples = np.asarray(samples, dtype=float)
            mean = samples.mean(axis=0)
            se = samples.std(axis=0, ddof=1)/np.sqrt(nrecords)
            difference = np.abs(mean-predictions[kind])
            passed = bool(np.all(difference <= 5*se+2e-7))
            if not passed:
                raise AssertionError(f'{kind}, p={p}: analytical tolerance exceeded')
            case['curves'][kind] = dict(mean=mean.tolist(), standard_error=se.tolist(),
                                       analytical=predictions[kind].tolist(), passed=passed)
        output['cases'].append(case)
    output['maximum_matrix_absolute_error'] = max_matrix_error
    output['matrix_tolerance'] = 2e-7
    output['analytical_check'] = 'All lags within five record-based standard errors plus float32 tolerance'
    dest = Path(__file__).with_name('markov_results.json')
    dest.write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({k:v for k,v in output.items() if k!='cases'}, indent=2))


if __name__ == '__main__':
    main()
