"""Native MDAnalysis continuous and intermittent hydrogen-bond autocorrelations."""
from pathlib import Path
import argparse,json
import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds.hbond_autocorrel import HydrogenBondAutoCorrel,find_hydrogen_donors

def run_native(universe,hydrogens_sel,acceptors_sel,max_time_ps=2.,nruns=10,dist_crit=2.5,angle_crit=150.):
    dt=float(universe.trajectory.dt)
    if not np.isfinite(dt) or dt<=0 or max_time_ps<=0:raise ValueError('Positive uniform frame spacing and maximum time required')
    ratio=max_time_ps/dt
    # Reader headers can differ slightly from nominal decimal frame intervals.
    steps=int(round(ratio) if np.isclose(ratio,round(ratio),rtol=1e-6,atol=1e-8) else np.floor(ratio))
    if steps<1 or steps>=len(universe.trajectory):raise ValueError('Maximum time must span at least one frame and be shorter than the record')
    if not 1<=nruns<=len(universe.trajectory):raise ValueError('nruns must be between 1 and the frame count')
    hydrogens=universe.select_atoms(hydrogens_sel);acceptors=universe.select_atoms(acceptors_sel)
    if not len(hydrogens) or not len(acceptors):raise ValueError('Empty hydrogen or acceptor selection')
    for h in hydrogens:
        if len(h.bonded_atoms)!=1:raise ValueError('Each selected hydrogen must have exactly one topology donor')
        if not h.bonded_atoms[0].name.startswith(('O','N')):raise ValueError('Selected hydrogen has a non-O/N donor; check the chemical selection')
    donors=find_hydrogen_donors(hydrogens)
    # The native reader stop is exclusive: request L+1 frames for lags 0..L.
    sample_time=float(np.nextafter((steps+1)*dt,np.inf))
    curves={}
    for kind in ['continuous','intermittent']:
        analysis=HydrogenBondAutoCorrel(universe,hydrogens=hydrogens,donors=donors,acceptors=acceptors,
            bond_type=kind,time_cut=None,dist_crit=dist_crit,angle_crit=angle_crit,
            sample_time=sample_time,nsamples=steps+1,nruns=nruns,pbc=True)
        analysis.run()
        curves[kind]={'time_ps':analysis.solution['time'].copy(),'acf':analysis.solution['results'].copy()}
    metadata=dict(MDAnalysis=mda.__version__,frames=len(universe.trajectory),dt_ps=dt,
        requested_maximum_time_ps=max_time_ps,actual_maximum_time_ps=float(curves['continuous']['time_ps'][-1]),
        native_sample_time_ps=sample_time,nsamples=steps+1,nruns=nruns,time_cut=None,
        native_start_frames=analysis._starts.tolist(),native_stop_frames_exclusive=analysis._stops.tolist(),native_frame_step=int(analysis._skip),
        distance='hydrogen-acceptor',distance_cutoff_A=dist_crit,angle='D-H-A > cutoff',angle_cutoff_deg=angle_crit,
        hydrogens_sel=hydrogens_sel,acceptors_sel=acceptors_sel,
        estimator='native HydrogenBondAutoCorrel.run(); no custom normalization or origin selection; no fitted lifetime')
    return curves,metadata

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--topology',default='example_data/water/system.top');p.add_argument('--trajectory',default='example_data/water/example.dcd')
    p.add_argument('--hydrogens',default='name HW1 HW2');p.add_argument('--acceptors',default='name OW')
    p.add_argument('--max-time-ps',type=float,default=2.);p.add_argument('--nruns',type=int,default=10)
    p.add_argument('--output-dir',type=Path,default=Path('results/native_autocorrelation'))
    args=p.parse_args();kwargs={'topology_format':'ITP'} if Path(args.topology).suffix.lower() in {'.top','.itp'} else {}
    u=mda.Universe(args.topology,args.trajectory,**kwargs)
    curves,metadata=run_native(u,args.hydrogens,args.acceptors,args.max_time_ps,args.nruns)
    args.output_dir.mkdir(parents=True,exist_ok=True)
    np.savetxt(args.output_dir/'acf.csv',np.c_[curves['continuous']['time_ps'],curves['intermittent']['acf'],curves['continuous']['acf']],delimiter=',',header='time_ps,intermittent,continuous',comments='')
    (args.output_dir/'metadata.json').write_text(json.dumps(metadata,indent=2)+'\n');print(json.dumps(metadata,indent=2))
if __name__=='__main__':main()
