"""Continuous survival: fixed origins on 60 ps versus native lifetime() on 30 ps."""
from pathlib import Path
import argparse,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1];OUT=Path(__file__).resolve().parent

def calculate():
 import MDAnalysis as mda
 from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis
 sys.path.insert(0,str(ROOT))
 from hbond_acf import compute_hbond_acf_from_frames,union_hbond_triplets
 from hbond_acf_mdanalysis import frames_from_hbond_rows
 top=ROOT/'water/inputs/system.top';traj=ROOT/'water/output_0p004ps/trajectory.dcd'
 u=mda.Universe(str(top),str(traj),topology_format='ITP')
 hba=HydrogenBondAnalysis(u,donors_sel='name OW',hydrogens_sel='name HW1 HW2',acceptors_sel='name OW',d_a_cutoff=3.5,d_h_a_angle_cutoff=150,update_selections=False).run(stop=15000,step=2)
 print('Detection complete',len(hba.frames),'frames',flush=True)
 dt=.008;frames=frames_from_hbond_rows(hba.results.hbonds,hba.frames);nshort=3750;L=nshort-1;spacing=125
 app=compute_hbond_acf_from_frames(frames,triplets=union_hbond_triplets(frames),dt_ps=dt,sample_time_ps=L*dt,origin_spacing_ps=spacing*dt,lag_spacing_ps=dt,bond_type='continuous')
 # The native method receives exactly the first half of the same contact record.
 hba.frames=hba.frames[:nshort];last=hba.frames[-1];hba.results.hbonds=hba.results.hbonds[hba.results.hbonds[:,0]<=last]
 native=hba.lifetime(tau_max=L,window_step=spacing,intermittency=0)
 np.testing.assert_allclose(app['time_ps'],native[0]*dt,atol=1e-12,rtol=0)
 np.savetxt(OUT/'origin_sampling_curves.csv',np.c_[app['time_ps'],app['acf'],native[1]],delimiter=',',header='lag_ps,application_fixed_60ps,native_lifetime_30ps',comments='')
 report=dict(MDAnalysis=mda.__version__,system='520-water CHARMM-modified TIP3P, 300 K',source_trajectory=str(traj.relative_to(ROOT)),trajectory_frame_step=2,frame_spacing_ps=dt,application_record_frames=len(frames),native_record_frames=nshort,application_record_span_ps=(len(frames)-1)*dt,native_record_span_ps=(nshort-1)*dt,maximum_lag_ps=L*dt,origin_spacing_ps=1.,geometry='same HBA contact record: hydrogen-centred angle >150 degrees, D-A <=3.5 A',identity='triplets and H/A pairs equivalent for stable donor-H connectivity',convention='continuous, no gap tolerance',application_origins='fixed; count-pooling normalization; final eligible origin included',native_origins='lag-dependent; mean of per-origin fractions; native lifetime() window_step=125',max_abs_difference=float(np.max(abs(app['acf']-native[1]))),endpoint_application=float(app['acf'][-1]),endpoint_native=float(native[1,-1]),conclusion='Record duration, origin set and weighting differ. This is a comparison of stated conventions, not a controlled isolation of one effect or proof that either estimator is better. Long lags do not necessarily produce visible noise; continuous survival can be identically zero.',record_averaging=False,error_bands=False)
 (OUT/'origin_sampling_results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)

def plot():
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 d=np.loadtxt(OUT/'origin_sampling_curves.csv',delimiter=',',skiprows=1)
 fig,ax=plt.subplots(figsize=(8,4))
 ax.plot(d[:,0],d[:,1],label='Fixed-origin pooled ACF: 60 ps record',color='C0',lw=1.5)
 ax.plot(d[:,0],d[:,2],'--',label='Native MDAnalysis lifetime(): 30 ps record',color='C1',lw=1.2)
 ax.set(xlabel='Lag (ps)',ylabel='Continuous ACF',title='Same water trajectory, 0.008 ps frame spacing',xlim=(-.3,30.3))
 ax.set_yscale('symlog',linthresh=1e-4);ax.set_ylim(-2.5e-5,1.1);ax.set_xticks(np.arange(0,31,5));ax.grid(alpha=.2);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(OUT/'origin_sampling.pdf',bbox_inches='tight',pad_inches=.12);fig.savefig(OUT/'origin_sampling.png',dpi=220,bbox_inches='tight',pad_inches=.12)
if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--compute',action='store_true');args=parser.parse_args()
 if args.compute:calculate()
 else:plot()
