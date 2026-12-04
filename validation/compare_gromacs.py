"""Compare native HydrogenBondAnalysis with GROMACS on identical frames.

This reference-file reader is only for the geometry comparison, not a detector.
Different native angle vertices are intentionally retained and reported.
"""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import re
import MDAnalysis as mda
import numpy as np
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis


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
    parser.add_argument('--output-dir', type=Path, default=Path('validation/native_gromacs'))
    parser.add_argument('--start-frame', type=int, default=0)
    parser.add_argument('--stop-frame', type=int)
    args = parser.parse_args()
    source, output = args.data, args.output_dir
    reference_dir = source/'gromacs_comparison'
    output.mkdir(parents=True, exist_ok=True)
    u = mda.Universe(str(source/'system.top'), str(source/'trajectory.xtc'), topology_format='ITP')
    start_frame = args.start_frame
    stop_frame = args.stop_frame if args.stop_frame is not None else len(u.trajectory)
    if not 0 <= start_frame < stop_frame <= len(u.trajectory):
        raise ValueError('Invalid frame range')
    reference = iter(itertools.islice(gromacs_frames(reference_dir/'gromacs_triplets.ndx'), start_frame, None))
    totals = dict(reference=0, comparison=0, shared=0, frames_identical=0)
    pools = {'gromacs': set(), 'native_mdanalysis': set()}
    fields = ['frame','time_ps','gromacs','native_mdanalysis','shared','gromacs_only','mdanalysis_only']
    with (output/'per_frame.tsv').open('w') as handle, gzip.open(output/'mdanalysis_triplets.tsv.gz','wt') as contacts:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t');writer.writeheader()
        triplets = csv.writer(contacts, delimiter='\t');triplets.writerow(['frame','donor_1based','hydrogen_1based','acceptor_1based'])
        for start in range(start_frame, stop_frame, 100):
            stop = min(start+100, stop_frame)
            hba = HydrogenBondAnalysis(u, donors_sel=None, hydrogens_sel='name HW1 HW2',
                acceptors_sel='name OW', d_a_cutoff=3.5, d_h_a_angle_cutoff=150,
                update_selections=False).run(start=start, stop=stop, step=1)
            frames = {i: set() for i in range(start,stop)}
            for frame,d,h,a,*_ in hba.results.hbonds:
                frames[int(frame)].add((int(d)+1,int(h)+1,int(a)+1))
            for i, native in frames.items():
                number, gmx = next(reference)
                if number != i:raise ValueError('Frame mapping differs')
                shared = len(native & gmx)
                totals['reference'] += len(gmx);totals['comparison'] += len(native)
                totals['shared'] += shared;totals['frames_identical'] += int(gmx == native)
                pools['gromacs'].update(gmx);pools['native_mdanalysis'].update(native)
                writer.writerow(dict(frame=i,time_ps=u.trajectory[i].time,gromacs=len(gmx),
                    native_mdanalysis=len(native),shared=shared,gromacs_only=len(gmx-native),mdanalysis_only=len(native-gmx)))
                triplets.writerows((i,*t) for t in sorted(native))
            if stop % 1000 == 0:print(f'Compared {stop} frames',flush=True)
    table = np.atleast_1d(np.genfromtxt(output/'per_frame.tsv',names=True,delimiter='\t'))
    xvg = np.loadtxt(reference_dir/'gromacs_counts.xvg',comments=['#','@'])[start_frame:stop_frame]
    assert len(xvg) == stop_frame-start_frame
    assert np.array_equal(xvg[:,1], table['gromacs'])
    assert np.allclose(xvg[:,0], table['time_ps'], rtol=0, atol=.00051)
    totals['gromacs_only'] = totals['reference']-totals['shared']
    totals['mdanalysis_only'] = totals['comparison']-totals['shared']
    totals['event_jaccard'] = totals['shared']/(totals['reference']+totals['comparison']-totals['shared'])
    totals['gromacs_unique_triplets'] = len(pools['gromacs'])
    totals['mdanalysis_unique_triplets'] = len(pools['native_mdanalysis'])
    summary = dict(frames=stop_frame-start_frame, frame_range=[start_frame,stop_frame],
        mdanalysis_version=mda.__version__, comparisons={'native_mdanalysis':totals},
        distance='donor-acceptor <=3.5 A', mdanalysis_angle='D-H-A >150 degrees',
        gromacs_angle='A-D-H <=30 degrees',
        note='Native definitions differ; this demonstrates geometric sensitivity, not numerical equivalence or ACF validation.',
        input_sha256={name:hashlib.sha256((source/name).read_bytes()).hexdigest() for name in ['system.top','trajectory.xtc']})
    (output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__ == '__main__':main()
