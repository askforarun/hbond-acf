"""Compare actual MDAnalysis lifetime() with fixed-origin pooled survival."""
from pathlib import Path
import sys,json
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from hbond_acf import compute_hbond_acf_from_frames,union_hbond_triplets
from hbond_acf_mdanalysis import frames_from_hbond_rows
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis
from MDAnalysis.lib.correlations import autocorrelation
from MDAnalysis.analysis.results import Results

def compare(hba,dt,L,origin_step=1):
 frames=frames_from_hbond_rows(hba.results.hbonds,hba.frames);pool=union_hbond_triplets(frames)
 app=compute_hbond_acf_from_frames(frames,triplets=pool,dt_ps=dt,sample_time_ps=L*dt,origin_spacing_ps=origin_step*dt,bond_type='continuous')
 native=hba.lifetime(tau_max=L,window_step=origin_step,intermittency=0)
 sets=[{frozenset((h-1,a-1)) for d,h,a in trips} for _,trips in frames]
 # Stable donor-H connectivity makes triplet and H/A identity equivalent here.
 assert all(len(s)==len(set(ts)) for s,(_,ts) in zip(sets,frames))
 _,mean,_=autocorrelation(sets,L,window_step=origin_step)
 np.testing.assert_allclose(native[1],mean,atol=1e-12,rtol=0)
 from hbond_acf import _select_time_origins
 starts=[int(i) for i in _select_time_origins(np.arange(len(frames)-L),dt_ps=dt,origin_spacing_ps=origin_step*dt) if sets[i]]
 weights=np.array([len(sets[s]) for s in starts])
 # Evaluate the native library at each required origin, avoiding an expensive
 # all-origin pass only to discard nearly all of its fractions afterwards.
 fractions=[]
 for start in starts:
  _,survival,_=autocorrelation(sets[start:start+L+1],L,window_step=L+1)
  fractions.append(survival)
 matched=np.average(np.asarray(fractions),axis=0,weights=weights)
 np.testing.assert_allclose(app['acf'],matched,atol=1e-12,rtol=0)
 return np.c_[app['time_ps'],app['acf'],native[1],matched]

def toy_check():
 hba=object.__new__(HydrogenBondAnalysis);hba.step=1;hba.frames=np.arange(12);hba.results=Results()
 # One permanent contact plus a contact alternating identity: count=2 in every frame.
 rows=[]
 for f in hba.frames:
  rows.extend([[f,0,1,2,3,180],[f,3,4,5 if f%2 else 6,3,180]])
 hba.results.hbonds=np.array(rows);data=compare(hba,1.,4)
 np.testing.assert_allclose(data[:,1],data[:,2],atol=1e-12,rtol=0)
 np.testing.assert_allclose(data[:,1],[1,.5,.5,.5,.5],atol=1e-12,rtol=0)
 return data

def main():
 import MDAnalysis as mda
 import argparse
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--topology',default=str(ROOT/'example_data/water/system.top'))
 parser.add_argument('--trajectory',default=str(ROOT/'example_data/water/example.dcd'))
 parser.add_argument('--frame-step',type=int,default=1)
 parser.add_argument('--stop-frame',type=int,default=300)
 parser.add_argument('--tau-max',type=int,default=20)
 parser.add_argument('--origin-step',type=int,default=1)
 parser.add_argument('--output-dir',type=Path,default=ROOT/'validation/lifetime_quickstart')
 args=parser.parse_args()
 toy=toy_check();u=mda.Universe(args.topology,args.trajectory,topology_format='ITP')
 hba=HydrogenBondAnalysis(u,donors_sel=None,hydrogens_sel='name HW1 HW2',acceptors_sel='name OW',d_a_cutoff=3.5,d_h_a_angle_cutoff=150,update_selections=False).run(stop=args.stop_frame,step=args.frame_step)
 dt=float(u.trajectory.dt*args.frame_step)
 data=compare(hba,dt,args.tau_max,args.origin_step);out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
 for name,array in [('water',data),('toy',toy)]:np.savetxt(out/f'{name}.csv',array,delimiter=',',header='lag_ps,application_fixed_pooled,lifetime_native,lifetime_matched_pooled',comments='')
 result=dict(MDAnalysis=mda.__version__,water_frames=len(hba.frames),frame_spacing_ps=dt,maxlag_ps=args.tau_max*dt,origin_spacing_ps=args.origin_step*dt,geometry='hydrogen-centred >150 degrees; D-A 3.5 A',native_max_abs_difference=float(np.max(abs(data[:,1]-data[:,2]))),matched_max_abs_difference=float(np.max(abs(data[:,1]-data[:,3]))),toy_native_max_abs_difference=float(np.max(abs(toy[:,1]-toy[:,2]))),meaning='Native lifetime uses equal-origin normalization and lag-dependent origin sets. Reweighting its per-origin survival fractions on application origins reproduces pooled fixed-origin survival. No identity merging occurs with stable donor-H connectivity; no universal default-output equivalence is claimed.')
 (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
