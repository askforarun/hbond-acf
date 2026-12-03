"""Fine/coarse HB ACF comparison on identical 300 ps molecular trajectories."""
from pathlib import Path
import argparse,sys,json,hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from hbond_acf import compute_hbond_acf_from_frames,union_hbond_triplets
from hbond_acf_mdanalysis import read_mdanalysis_frames
p=argparse.ArgumentParser();p.add_argument('dataset',choices=['water','cellulose']);a=p.parse_args();name=a.dataset
if name=='water':
 top=ROOT/'water/inputs/system.top';traj=ROOT/'water/output_0p004ps/trajectory.dcd';don='name OW';hyd='name HW1 HW2';maxlag=10.;origin=.504
else:
 top=ROOT/'cellulose/output/production_600K_300ps_0p004ps.tpr';traj=ROOT/'cellulose/output/production_600K_300ps_0p004ps.xtc';don='name O*';hyd='name H*';maxlag=20.;origin=1.
out=ROOT/name/'fine_sampling';out.mkdir(exist_ok=True)
frames,dt=read_mdanalysis_frames(top,traj,donors_sel=don,hydrogens_sel=hyd,acceptors_sel=don,angle_definition='donor',angle_cutoff_deg=30)
print(name,'detection complete:',len(frames),'frames, dt',dt,flush=True)
report=dict(dataset=name,status='running',input_topology=str(top),input_trajectory=str(traj),fine_dt_ps=dt,observed_frames=len(frames),geometry='donor angle <=30 degrees, D-A <=3.5 A; lower distance exclusion 1 A',prefix_windows_ps=[50,100,150,300],origin_spacing_ps=origin,maximum_intermittent_lag_ps=maxlag,continuous_maximum_lag_ps=2.,continuous_origin_spacing_ps=.104,comparison='0.008 ps is every second frame of 0.004 ps, not an independent simulation; requested origin spacings are multiples of both frame intervals; the appended final eligible origin may differ by one fine frame',code_sha256={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in [Path(__file__),ROOT/'hbond_acf.py',ROOT/'hbond_acf_mdanalysis.py']})
(out/'metadata.json').write_text(json.dumps(report,indent=2)+'\n')
for stride in [1,2]:
 selected=frames[::stride];spacing=dt*stride;tag='0p004ps' if stride==1 else '0p008ps'
 for length in [50,100,150,300]:
  window=selected[:min(len(selected),round(length/spacing))];pool=union_hbond_triplets(window)
  result=compute_hbond_acf_from_frames(window,triplets=pool,dt_ps=spacing,sample_time_ps=maxlag,origin_spacing_ps=origin,lag_spacing_ps=spacing,bond_type='intermittent')
  np.savetxt(out/f'intermittent_{length}ps_{tag}.csv',np.c_[result['time_ps'],result['acf']],delimiter=',',header='lag_ps,ACF',comments='');print(name,tag,length,'ps intermittent complete',flush=True)
 window=selected[:min(len(selected),round(300/spacing))];pool=union_hbond_triplets(window)
 result=compute_hbond_acf_from_frames(window,triplets=pool,dt_ps=spacing,sample_time_ps=2.,origin_spacing_ps=.104,lag_spacing_ps=spacing,bond_type='continuous')
 np.savetxt(out/f'continuous_300ps_{tag}.csv',np.c_[result['time_ps'],result['acf']],delimiter=',',header='lag_ps,ACF',comments='');print(name,tag,'continuous complete',flush=True)
report['status']='completed';(out/'metadata.json').write_text(json.dumps(report,indent=2)+'\n')
