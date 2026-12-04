"""Compare endpoint recurrence and continuous survival on identical native HB records."""
from pathlib import Path
import argparse,sys,json
import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from hbond_acf import compute_hbond_acf_from_frames,union_hbond_triplets
from hbond_acf_mdanalysis import frames_from_hbond_rows

def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('dataset',choices=['water','cellulose']);args=parser.parse_args();name=args.dataset
 if name=='water':top=ROOT/'water/inputs/system.top';traj=ROOT/'water/output_0p004ps/trajectory.dcd';hyd='name HW1 HW2';acc='name OW';kwargs={'topology_format':'ITP'}
 else:top=ROOT/'cellulose/output/production_600K_300ps_0p004ps.tpr';traj=ROOT/'cellulose/output/production_600K_300ps_0p004ps.xtc';hyd='name HO*';acc='name O*';kwargs={}
 u=mda.Universe(str(top),str(traj),**kwargs)
 selected=u.select_atoms(hyd)
 if not len(selected):raise ValueError('No selected hydrogens')
 for h in selected:
  if len(h.bonded_atoms)!=1 or not h.bonded_atoms[0].name.startswith('O'):raise ValueError('Selected hydrogen lacks exactly one oxygen donor')
 hba=HydrogenBondAnalysis(u,donors_sel=None,hydrogens_sel=hyd,acceptors_sel=acc,d_a_cutoff=3.5,d_h_a_angle_cutoff=150,update_selections=False).run(stop=7500,step=1)
 frames=frames_from_hbond_rows(hba.results.hbonds,hba.frames);pool=union_hbond_triplets(frames);dt=float(u.trajectory.dt)
 result={kind:compute_hbond_acf_from_frames(frames,triplets=pool,dt_ps=dt,sample_time_ps=2.,origin_spacing_ps=1.,lag_spacing_ps=dt,bond_type=kind) for kind in ['intermittent','continuous']}
 out=ROOT/name/'paired_acfs';out.mkdir(exist_ok=True)
 np.savetxt(out/'comparison.csv',np.c_[result['intermittent']['time_ps'],result['intermittent']['acf'],result['continuous']['acf']],delimiter=',',header='lag_ps,intermittent,continuous',comments='')
 meta=dict(dataset=name,MDAnalysis=mda.__version__,frames=len(frames),frame_interval_ps=dt,step=1,maximum_lag_ps=2.,origin_spacing_ps=1.,donors='topology bonds; oxygen-neighbour check',hydrogens=hyd,acceptors=acc,angle='hydrogen-centred >150 degrees',distance_A=3.5,normalization='same fixed-origin pooled estimator for both',observed_span_ps=(len(frames)-1)*dt)
 (out/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta,flush=True)
if __name__=='__main__':main()
