"""Window-resolved intermittent ACF tutorial; no reference subtraction."""
from pathlib import Path
import sys,json,csv,argparse,gzip
import numpy as np
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from hbond_acf import union_hbond_triplets,compute_hbond_acf_from_frames
from hbond_acf_mdanalysis import read_mdanalysis_frames,write_triplets_tsv
p=argparse.ArgumentParser();p.add_argument('dataset',choices=['water','cellulose']);args=p.parse_args();name=args.dataset
if name=='water':
 top=ROOT/'water/inputs/system.top';traj=ROOT/'water/output/trajectory.dcd';step=1;don='name OW';hyd='name HW1 HW2';lengths=[50,100,150,300];maxlag=10.;origin=.5;dt=.1
else:
 top=ROOT/'cellulose/output/production_600K.tpr';traj=ROOT/'cellulose/output/production_600K.xtc';step=10;don='name O*';hyd='name H*';lengths=[250,500,1000,2000];maxlag=50.;origin=1.;dt=.2
if name=='cellulose' and not traj.exists():
 top=ROOT/'cellulose/inputs/system.top';traj=ROOT/'cellulose/output/production_600K_0p2ps.xtc';step=1
out=ROOT/name/'tutorial_acfs';out.mkdir(exist_ok=True);cache=ROOT/name/'hbond_tail/triplets.tsv.gz'
if cache.exists():
 records={}
 with gzip.open(cache,'rt') as f:
  for row in csv.DictReader(f,delimiter='\t'):
   # The TSV header uses frame/donor/hydrogen/acceptor column names.
   vals=list(row.values());frame=int(vals[0]);records.setdefault(frame,[])
   if vals[1]:records[frame].append(tuple(map(int,vals[1:4])))
 frames=[(f'frame_{k}',v) for k,v in sorted(records.items())]
else:
 frames,dt=read_mdanalysis_frames(top,traj,donors_sel=don,hydrogens_sel=hyd,acceptors_sel=don,step=step,angle_definition='donor',angle_cutoff_deg=30)
 write_triplets_tsv(out/'triplets.tsv.gz',frames)
rows=[]
for length in lengths:
 size=min(len(frames),round(length/dt))
 for j,start in enumerate(range(0,len(frames)-size+1,size)):
  window=frames[start:start+size];pool=union_hbond_triplets(window)
  result=compute_hbond_acf_from_frames(window,triplets=pool,dt_ps=dt,sample_time_ps=maxlag,origin_spacing_ps=origin,lag_spacing_ps=dt,bond_type='intermittent')
  np.savetxt(out/f'window_{length}ps_{j}.csv',np.c_[result['time_ps'],result['acf']],delimiter=',',header='lag_ps,C_int',comments='')
  rows.append(dict(nominal_window_ps=length,window_index=j,frames=size,observed_span_ps=(size-1)*dt,C_int_endpoint=float(result['acf'][-1])));print(name,length,j,flush=True)
with (out/'window_summary.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(out/'metadata.json').write_text(json.dumps(dict(dt_ps=dt,lag_spacing_ps=dt,maximum_lag_ps=maxlag,origin_spacing_ps=origin,geometry='donor angle <=30 degrees, D-A <=3.5 A',triplets_source=str(cache),frames=len(frames),status='completed'),indent=2)+'\n')
