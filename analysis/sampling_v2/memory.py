"""Measure each native workflow in a fresh process; Linux peak RSS includes imports."""
import argparse
import json
from pathlib import Path
import resource
import time
import MDAnalysis as mda
from analyze import inputs, native

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('dataset', choices=['water', 'cellulose'])
p.add_argument('storage', choices=['reader', 'memory'])
p.add_argument('--output-dir', type=Path, required=True)
a = p.parse_args()
top, traj, hyd, acc, kwargs = inputs(a.dataset)
started = time.perf_counter()
u = mda.Universe(str(top), str(traj), **kwargs)
if a.storage == 'memory':
    u.transfer_to_memory()
load_seconds = time.perf_counter()-started
load_peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
analysis_started = time.perf_counter()
t, c, counts, meta = native(u, 'continuous', hyd, acc, round(2/u.trajectory.dt), nruns=3)
a.output_dir.mkdir(parents=True, exist_ok=True)
result = dict(dataset=a.dataset, storage=a.storage, MDAnalysis=mda.__version__, atoms=len(u.atoms),
              frames=len(u.trajectory), position_payload_bytes=12*len(u.atoms)*len(u.trajectory),
              peak_rss_after_loading_bytes=load_peak,
              peak_rss_after_analysis_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
              loading_seconds=load_seconds, analysis_seconds=time.perf_counter()-analysis_started,
              sampling=meta, time_ps=t.tolist(), continuous=c.tolist(),
              scheduled_frames_in_requested_passes=sum(int(stop-start) for start,stop in zip(meta['native_start_frames'],meta['native_stop_frames_exclusive'])),
              sampling_note='All trajectory frames are available; only three short native passes are requested. '
                            'Continuous mode may stop early when all initial contacts have broken.',
              note='Fresh Linux process; peak RSS includes imports, topology, positions and working arrays. '
                   'Timing depends on file caches and hardware. Geometry and native origins match across storage modes.')
(a.output_dir/f'{a.dataset}_{a.storage}.json').write_text(json.dumps(result, indent=2)+'\n')
print(a.dataset,a.storage,result['peak_rss_after_analysis_bytes'],flush=True)
