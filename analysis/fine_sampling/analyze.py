"""Native MDAnalysis HAC on initial observation windows; no custom estimator."""
from pathlib import Path
import sys,argparse,json
import numpy as np
import MDAnalysis as mda
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'examples'))
from native_autocorrelation import run_native
p=argparse.ArgumentParser();p.add_argument('dataset',choices=['water','cellulose']);a=p.parse_args();name=a.dataset
if name=='water':top=ROOT/'water/inputs/system.top';traj=ROOT/'water/output_0p004ps/trajectory.dcd';hyd='name HW1 HW2';acc='name OW';kw={'topology_format':'ITP'}
else:top=ROOT/'cellulose/output/production_600K_300ps_0p004ps.tpr';traj=ROOT/'cellulose/output/production_600K_300ps_0p004ps.xtc';hyd='name HO*';acc='name O*';kw={}
out=ROOT/name/'native_acfs';out.mkdir(exist_ok=True)
for duration in [50,100,150,300]:
    u=mda.Universe(str(top),str(traj),**kw);frames=min(len(u.trajectory),round(duration/u.trajectory.dt));u.transfer_to_memory(stop=frames,step=1)
    curves,meta=run_native(u,hyd,acc,max_time_ps=10. if name=='water' else 20.,nruns=30)
    np.savetxt(out/f'window_{duration}ps.csv',np.c_[curves['continuous']['time_ps'],curves['intermittent']['acf'],curves['continuous']['acf']],delimiter=',',header='time_ps,intermittent,continuous',comments='')
    meta['nominal_observation_ps']=duration;(out/f'window_{duration}ps.metadata.json').write_text(json.dumps(meta,indent=2)+'\n');print(name,duration,'complete',flush=True)
    del u
