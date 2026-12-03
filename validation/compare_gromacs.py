"""Validation-only GROMACS -pf comparison; the application does not read NDX.

Run after gmx grompp and gmx hbond -pf -nom (commands in README.md).
Compare native MDAnalysis D-H-A >150 degrees with GROMACS A-D-H <=30,
then regression-check matching geometry using the same MDAnalysis distance routines. GROMACS is the independent implementation.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.distances import capped_distance, calc_angles, calc_bonds

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hbond_acf_mdanalysis import frames_from_universe


def gromacs_frames(path):
    """Stream validation reference frames, requiring consecutive frame numbers."""
    frame, tokens, expected = None, [], 0
    with Path(path).open() as handle:
        for line in handle:
            line = line.strip()
            if line.startswith('['):
                if frame is not None:
                    if frame != expected or len(tokens) % 3:
                        raise ValueError('Malformed or nonconsecutive GROMACS frame')
                    yield frame, {tuple(tokens[i:i+3]) for i in range(0, len(tokens), 3)}
                    expected += 1
                match = re.fullmatch(r'\[\s*hbonds_.+_frame_(\d+)\s*\]', line)
                frame = int(match[1]) if match else None
                tokens = []
            elif frame is not None and line and not line.startswith(';'):
                tokens.extend(map(int, line.split()))
    if frame is not None:
        if frame != expected or len(tokens) % 3:
            raise ValueError('Malformed last GROMACS frame')
        yield frame, {tuple(tokens[i:i+3]) for i in range(0, len(tokens), 3)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('trajectories/openmm_tip3p_1ns'))
    parser.add_argument('--check-donor', action='store_true', help='Also rerun the application donor detector (extra runtime).')
    parser.add_argument('--output-dir', type=Path, help='Write outputs separately from reference files.')
    parser.add_argument('--start-frame', type=int, default=0)
    parser.add_argument('--stop-frame', type=int)
    args = parser.parse_args()
    source = args.data
    reference_dir = source / 'gromacs_comparison'
    output = args.output_dir or reference_dir
    output.mkdir(parents=True,exist_ok=True)
    u = mda.Universe(str(source/'system.top'), str(source/'trajectory.xtc'), topology_format='ITP')
    oxygens = u.select_atoms('name OW')
    hydrogens = u.select_atoms('name HW1 HW2')
    donor_indices = np.array([h.bonded_atoms[0].index for h in hydrogens])
    donors = u.atoms[donor_indices]
    start_frame=args.start_frame
    stop_frame=args.stop_frame if args.stop_frame is not None else len(u.trajectory)
    if not 0 <= start_frame < stop_frame <= len(u.trajectory):
        raise ValueError('Invalid comparison frame range')
    import itertools
    reference = iter(itertools.islice(gromacs_frames(reference_dir/'gromacs_triplets.ndx'),start_frame,None))
    totals = {key: dict(reference=0, comparison=0, shared=0, frames_identical=0)
              for key in ['native_mdanalysis', 'matched_gromacs_geometry']}
    pools = {key: set() for key in ['gromacs', 'native_mdanalysis', 'matched_gromacs_geometry']}
    examples = {key: [] for key in totals}
    fields = ['frame', 'time_ps', 'gromacs', 'native_mdanalysis', 'native_shared',
              'native_gromacs_only', 'native_mdanalysis_only', 'native_jaccard',
              'matched_geometry', 'matched_shared', 'matched_gromacs_only',
              'matched_mdanalysis_only', 'matched_jaccard']
    with (output/'per_frame.tsv').open('w') as handle, gzip.open(output/'mdanalysis_triplets.tsv.gz','wt') as contacts:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        triplets_writer = csv.writer(contacts, delimiter='\t')
        triplets_writer.writerow(['frame','donor_atom','hydrogen_atom','acceptor_atom'])
        for start in range(start_frame, stop_frame, 100):
            stop = min(start+100, stop_frame)
            native_frames, _ = frames_from_universe(
                u, donors_sel='name OW', hydrogens_sel='name HW1 HW2',
                acceptors_sel='name OW', start=start, stop=stop,
                d_a_cutoff=3.5, d_h_a_angle_cutoff=150,
            )
            donor_frames = None
            if args.check_donor:
                donor_frames, _ = frames_from_universe(
                    u, donors_sel='name OW', hydrogens_sel='name HW1 HW2',
                    acceptors_sel='name OW', start=start, stop=stop,
                    angle_definition='donor', angle_cutoff_deg=30,
                )
            for index, (_, native) in enumerate(native_frames, start):
                ts = u.trajectory[index]
                number, gmx = next(reference)
                if number != index:
                    raise ValueError('Frame mapping differs')
                pairs = capped_distance(donors.positions, oxygens.positions, max_cutoff=3.5,
                                        min_cutoff=1., box=ts.dimensions, return_distances=False)
                d = donors[pairs[:,0]]
                h = hydrogens[pairs[:,0]]
                a = oxygens[pairs[:,1]]
                adh = np.rad2deg(calc_angles(a.positions,d.positions,h.positions,box=ts.dimensions))
                matched = {tuple(int(v)+1 for v in row) for row in
                           np.column_stack([d.indices,h.indices,a.indices])[adh<=30]}
                if donor_frames is not None:
                    assert matched == set(donor_frames[index-start][1]), 'Donor option differs from shared-library geometry'
                native = set(native)
                triplets_writer.writerows((index,*triplet) for triplet in sorted(native))
                pools['gromacs'].update(gmx)
                row = dict(frame=index,time_ps=f'{ts.time:.8f}',gromacs=len(gmx))
                for key, events, prefix in [('native_mdanalysis',native,'native'),
                                             ('matched_gromacs_geometry',matched,'matched')]:
                    shared = gmx & events
                    union = gmx | events
                    t = totals[key]
                    t['reference'] += len(gmx)
                    t['comparison'] += len(events)
                    t['shared'] += len(shared)
                    t['frames_identical'] += int(gmx==events)
                    pools[key].update(events)
                    count_key = 'native_mdanalysis' if prefix=='native' else 'matched_geometry'
                    row.update({count_key:len(events),prefix+'_shared':len(shared),
                                prefix+'_gromacs_only':len(gmx-events),
                                prefix+('_mdanalysis_only'):len(events-gmx),
                                prefix+'_jaccard':len(shared)/len(union) if union else 1.})
                    for side, diff in [('gromacs_only',gmx-events),('mdanalysis_only',events-gmx)]:
                        for triplet in sorted(diff)[:max(0,20-len(examples[key]))]:
                            dp,hp,ap=u.atoms[np.array(triplet)-1].positions
                            examples[key].append(dict(frame=index,side=side,triplet=triplet,
                                da_angstrom=float(calc_bonds(dp,ap,box=ts.dimensions)),
                                dha_degrees=float(np.rad2deg(calc_angles(dp,hp,ap,box=ts.dimensions))),
                                adh_degrees=float(np.rad2deg(calc_angles(ap,dp,hp,box=ts.dimensions)))))
                writer.writerow(row)
            if stop % 1000 == 0:
                print(f'Compared {stop}/{len(u.trajectory)} frames',flush=True)
    if stop_frame == len(u.trajectory) and next(reference,None) is not None:
        raise ValueError('Extra GROMACS frames')
    xvg = np.loadtxt(reference_dir/'gromacs_counts.xvg',comments=['#','@'])[start_frame:stop_frame]
    table = np.genfromtxt(output/'per_frame.tsv',names=True,delimiter='\t')
    assert len(xvg)==stop_frame-start_frame
    assert np.array_equal(xvg[:,1],table['gromacs'])
    assert np.allclose(xvg[:,0],table['time_ps'],rtol=0,atol=.00051)
    for key, t in totals.items():
        t['gromacs_only']=t['reference']-t['shared']
        t['mdanalysis_only']=t['comparison']-t['shared']
        t['event_jaccard']=t['shared']/(t['reference']+t['comparison']-t['shared'])
        t['gromacs_unique_triplets']=len(pools['gromacs'])
        t['mdanalysis_unique_triplets']=len(pools[key])
        t['unique_triplet_jaccard']=len(pools['gromacs']&pools[key])/len(pools['gromacs']|pools[key])
    log = (reference_dir/'hbond.log').read_text()
    match = re.search(r'GROMACS - gmx hbond, ([^\s]+)', log)
    if not match:
        raise ValueError('Cannot determine GROMACS version from hbond.log')
    summary = dict(frames=stop_frame-start_frame,frame_range=[start_frame,stop_frame],atoms=len(u.atoms),mdanalysis_version=mda.__version__,
        gromacs_version=match[1],trajectory='trajectory.xtc',
        periodic_boundaries=True,donor_acceptor_cutoff_angstrom=3.5,
        gromacs_angle='A-D-H <=30 degrees (vertex at donor)',
        mdanalysis_angle='D-H-A >150 degrees (vertex at hydrogen)',
        matched_geometry='MDAnalysis capped_distance and calc_angles; A-D-H <=30 degrees',
        note='Shared-MDAnalysis-routine regression check of the donor-angle option; GROMACS is the independent reference.',
        comparisons=totals,mismatch_examples=examples,
        input_sha256={name:hashlib.sha256((source/name).read_bytes()).hexdigest()
                      for name in ['system.top','trajectory.xtc']})
    verification = dict(frames=stop_frame-start_frame, gromacs_events=totals['matched_gromacs_geometry']['reference'],
                        donor_mode_events=totals['matched_gromacs_geometry']['comparison'],
                        shared_events=totals['matched_gromacs_geometry']['shared'],
                        identical_frames=totals['matched_gromacs_geometry']['frames_identical'])
    if args.check_donor:
        (output/'donor_option_validation.json').write_text(json.dumps(verification,indent=2)+'\n')
    with gzip.open(output/'triplet_pools.json.gz','wt') as handle:
        json.dump({key:sorted(pool) for key,pool in pools.items()},handle)
    (output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(totals,indent=2))


if __name__=='__main__':
    main()
