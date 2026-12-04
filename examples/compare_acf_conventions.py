"""Both curves are computed directly by native HydrogenBondAutoCorrel."""
from pathlib import Path
import argparse,json
import numpy as np
import MDAnalysis as mda
from native_autocorrelation import run_native
ROOT=Path(__file__).resolve().parents[1]
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('dataset',choices=['water','cellulose']);a=p.parse_args();name=a.dataset
    if name=='water':top=ROOT/'water/inputs/system.top';traj=ROOT/'water/output_0p004ps/trajectory.dcd';hyd='name HW1 HW2';acc='name OW';kw={'topology_format':'ITP'}
    else:top=ROOT/'cellulose/output/production_600K_300ps_0p004ps.tpr';traj=ROOT/'cellulose/output/production_600K_300ps_0p004ps.xtc';hyd='name HO*';acc='name O*';kw={}
    u=mda.Universe(str(top),str(traj),**kw);u.transfer_to_memory(stop=7500,step=1)
    curves,meta=run_native(u,hyd,acc,max_time_ps=2.,nruns=30)
    out=ROOT/name/'native_acfs';out.mkdir(exist_ok=True)
    np.savetxt(out/'comparison.csv',np.c_[curves['continuous']['time_ps'],curves['intermittent']['acf'],curves['continuous']['acf']],delimiter=',',header='time_ps,intermittent,continuous',comments='')
    meta['nominal_observation_ps']=30.;(out/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta,flush=True)
if __name__=='__main__':main()
