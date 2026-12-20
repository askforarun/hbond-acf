"""Resolution and lag-limit experiments using native MDAnalysis only."""
import argparse
import hashlib
import json
from pathlib import Path

import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds.hbond_autocorrel import (
    HydrogenBondAutoCorrel, find_hydrogen_donors,
)
import numpy as np
from scipy.integrate import trapezoid

ROOT = Path(__file__).resolve().parents[2]


def inputs(name):
    if name == 'water':
        return (ROOT/'water/inputs/system.top', ROOT/'water/output_0p004ps/trajectory.dcd',
                'name HW1 HW2', 'name OW', {'topology_format': 'ITP'})
    return (ROOT/'cellulose/output/production_600K_300ps_0p004ps.tpr',
            ROOT/'cellulose/output/production_600K_300ps_0p004ps.xtc',
            'name HO*', 'name O*', {})


def native(u, kind, hyd, acc, max_steps, nruns=30, *, full_lag_diagnostic=False):
    half_limit = (len(u.trajectory)-1)//2
    if not isinstance(max_steps, (int, np.integer)) or max_steps < 1 or max_steps >= len(u.trajectory):
        raise ValueError('Maximum lag must be a positive integer below the frame count')
    if max_steps > half_limit and not full_lag_diagnostic:
        raise ValueError(
            f'Tutorial half-lag rule: maximum {half_limit} frame steps for '
            f'{len(u.trajectory)} frames; longer lags are reserved for the labelled diagnostic'
        )
    h = u.select_atoms(hyd)
    if not len(h) or any(len(a.bonded_atoms) != 1 or
                         not a.bonded_atoms[0].name.startswith(('O', 'N')) for a in h):
        raise ValueError('A nonempty selection of hydrogens bonded to one O/N is required')
    ac = HydrogenBondAutoCorrel(
        u, hydrogens=h, donors=find_hydrogen_donors(h), acceptors=u.select_atoms(acc),
        bond_type=kind, time_cut=None, dist_crit=2.5, angle_crit=150, pbc=True,
        sample_time=np.nextafter((max_steps+1)*u.trajectory.dt, np.inf),
        nsamples=max_steps+1, nruns=nruns,
    )
    ac.run()
    time = ac.solution['time'].copy()
    curve = ac.solution['results'].copy()
    # Read native schedules for reporting; no origin selection is modified.
    starts = ac._starts.astype(int)
    offsets = np.arange(len(time))*ac._skip
    geometric_counts = ((starts[:, None]+offsets) < ac._stops[:, None]).sum(axis=0)
    meta = dict(native_start_frames=starts.tolist(), native_stop_frames_exclusive=ac._stops.tolist(),
                native_frame_step=int(ac._skip), nruns=nruns, max_time_ps=float(time[-1]),
                half_lag_limit_steps=half_limit,
                half_lag_limit_ps=half_limit*float(u.trajectory.dt),
                half_lag_rule_enforced=not full_lag_diagnostic,
                full_lag_diagnostic=full_lag_diagnostic)
    return time, curve, geometric_counts, meta


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dataset', choices=['water', 'cellulose'])
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args()
    name = args.dataset
    top, traj, hyd, acc, kwargs = inputs(name)
    out = args.output_dir or ROOT/'results/sampling_v2'/name
    out.mkdir(parents=True, exist_ok=True)
    u = mda.Universe(str(top), str(traj), **kwargs)
    fine_dt = float(u.trajectory.dt)
    # First nominal 30 ps, with identical coordinates and topology in every case.
    frames = round(30/fine_dt)
    u.transfer_to_memory(stop=frames, step=1)
    fine_coords = u.trajectory.coordinate_array.copy()
    fine_boxes = u.trajectory.dimensions_array.copy()
    summaries = []
    for stride in [1, 2, 5, 10, 25, 50]:
        u.load_new(fine_coords[::stride].copy(), format='MEMORY', dt=fine_dt*stride,
                   dimensions=fine_boxes[::stride].copy())
        max_steps = round(2/(fine_dt*stride))
        curves = {}
        for kind in ['continuous', 'intermittent']:
            time, curve, counts, meta = native(u, kind, hyd, acc, max_steps)
            curves[kind] = curve
        np.savetxt(out/f'stride_{stride}.csv', np.c_[time, curves['continuous'], curves['intermittent'], counts],
                   delimiter=',', header='time_ps,continuous,intermittent,scheduled_origins', comments='')
        integral = float(trapezoid(curves['continuous'].astype(float), time.astype(float)))
        summaries.append(dict(stride=stride, analyzed_frame_interval_ps=fine_dt*stride,
                              continuous_area_0_to_2ps=integral,
                              continuous_at_2ps=float(curves['continuous'][-1]),
                              first_nonzero_time_ps=float(time[1]),
                              continuous_at_first_nonzero_time=float(curves['continuous'][1]),
                              intermittent_at_first_nonzero_time=float(curves['intermittent'][1]),
                              sampling=meta))
        print(name, stride, integral, flush=True)
    baseline = summaries[0]['continuous_area_0_to_2ps']
    for row in summaries:
        row['area_change_percent_vs_4fs'] = 100*(row['continuous_area_0_to_2ps']/baseline-1)
    u.load_new(fine_coords, format='MEMORY', dt=fine_dt, dimensions=fine_boxes)
    time, curve, counts, meta = native(u, 'intermittent', hyd, acc, frames-1, full_lag_diagnostic=True)
    np.savetxt(out/'full_lag.csv', np.c_[time, curve, counts], delimiter=',',
               header='time_ps,intermittent,scheduled_origins', comments='')
    np.savetxt(out/'resolution_summary.csv',
               [[x['analyzed_frame_interval_ps'], x['continuous_area_0_to_2ps'], x['area_change_percent_vs_4fs']] for x in summaries],
               delimiter=',', header='frame_interval_ps,continuous_area_0_to_2ps,area_change_percent_vs_4fs', comments='')
    summary = dict(MDAnalysis=mda.__version__, numpy=np.__version__, dataset=name,
                   topology=str(top.relative_to(ROOT)), trajectory=str(traj.relative_to(ROOT)),
                   topology_sha256=hashlib.sha256(top.read_bytes()).hexdigest(),
                   analyzed_frames_at_full_resolution=frames, dt_ps=fine_dt,
                   hydrogens=hyd, acceptors=acc, distance='H-A <2.5 A', angle='D-H-A >150 degrees',
                   nruns=30, record='first nominal 30 ps; no averaging across separate records',
                   origin_matching='Native starting times are compared across resolutions in the checks below.',
                   lifetime_definition='Trapezoidal continuous-survival area over 0-2 ps; no fitted or extrapolated tail',
                   reference='4 fs is the finest available grid, not proven temporal convergence',
                   resolution=summaries, full_lag_sampling=meta)
    starts_ps = [np.array(x['sampling']['native_start_frames'])*x['analyzed_frame_interval_ps'] for x in summaries]
    if not all(np.allclose(starts_ps[0], other, rtol=0, atol=1e-5) for other in starts_ps):
        raise AssertionError('Native starting times differ across the subsampling experiment')
    summary['origin_matching'] = 'All 30 native starting times match across frame intervals to 1e-5 ps.'
    if not np.all(np.isfinite(curve)) or np.any((curve < -1e-7) | (curve > 1+1e-7)):
        raise AssertionError('Invalid full-lag ACF')
    (out/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print('Completed', name, flush=True)


if __name__ == '__main__':
    main()
