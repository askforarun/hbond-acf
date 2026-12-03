"""Native MDAnalysis hydrogen-bond detection and continuous saved-frame survival."""
from pathlib import Path
import argparse,json
import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--topology',default='water/inputs/system.top')
 parser.add_argument('--trajectory',default='water/output_0p004ps/trajectory.dcd')
 parser.add_argument('--step',type=int,default=2)
 parser.add_argument('--stop',type=int,default=7500)
 parser.add_argument('--tau-max',type=int,default=250,help='Maximum lag in analysed frame steps')
 parser.add_argument('--window-step',type=int,default=125,help='Origin spacing in analysed frame steps')
 parser.add_argument('--output',type=Path,default=Path('results/native_continuous.csv'))
 parser.add_argument('--triplets-output',type=Path,help='Optional native six-column HB array; .gz compresses')
 args=parser.parse_args()
 if min(args.step,args.tau_max,args.window_step)<1:parser.error('Step and lag controls must be positive')
 kwargs={'topology_format':'ITP'} if Path(args.topology).suffix.lower() in {'.top','.itp'} else {}
 u=mda.Universe(args.topology,args.trajectory,**kwargs)
 # donors_sel=None obtains donor-H pairs from topology bonds rather than a distance selection.
 hba=HydrogenBondAnalysis(u,donors_sel=None,hydrogens_sel='name HW1 HW2',acceptors_sel='name OW',d_a_cutoff=3.5,d_h_a_angle_cutoff=150,update_selections=False).run(stop=args.stop,step=args.step)
 if len(hba.frames)<=args.tau_max:parser.error('tau-max must be below the analysed frame count')
 dt=float(u.trajectory.dt*args.step)
 lifetime=hba.lifetime(tau_max=args.tau_max,window_step=args.window_step,intermittency=0)
 args.output.parent.mkdir(parents=True,exist_ok=True)
 np.savetxt(args.output,np.c_[lifetime[0]*dt,lifetime[1]],delimiter=',',header='lag_ps,continuous_survival',comments='')
 if args.triplets_output:
  args.triplets_output.parent.mkdir(parents=True,exist_ok=True)
  np.savetxt(args.triplets_output,hba.results.hbonds,delimiter=',',header='source_frame,donor_0based,hydrogen_0based,acceptor_0based,distance_A,angle_deg',comments='')
 metadata=dict(MDAnalysis=mda.__version__,frames=len(hba.frames),dt_ps=dt,maximum_lag_ps=args.tau_max*dt,origin_spacing_ps=args.window_step*dt,angle='hydrogen-centred >150 degrees',distance_A=3.5,donor_assignment='topology bonds; donors_sel=None',normalization='native mean of per-origin survival fractions',origins='all eligible origins at each lag, window_step subsampling',intermittency=0,notes='No uncertainty estimate, fitted lifetime, or strength inference. Native HB rows are zero-based and omit empty frames.')
 Path(str(args.output)+'.metadata.json').write_text(json.dumps(metadata,indent=2)+'\n');print(json.dumps(metadata,indent=2))
if __name__=='__main__':main()
