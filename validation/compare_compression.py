"""Compare same-topology native hydrogen-angle triplets on DCD and XTC."""
from pathlib import Path
import sys,json
import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis

def native_frames(u,start,stop):
 hba=HydrogenBondAnalysis(u,donors_sel=None,hydrogens_sel='name HW1 HW2',acceptors_sel='name OW',d_a_cutoff=3.5,d_h_a_angle_cutoff=150,update_selections=False).run(start=start,stop=stop,step=1)
 frames={i:set() for i in range(start,stop)}
 for frame,d,h,a,*_ in hba.results.hbonds:
  frames[int(frame)].add((int(d)+1,int(h)+1,int(a)+1))
 return list(frames.items())
p=Path(__file__).resolve().parents[1]/'trajectories/openmm_tip3p_1ns'
u={ext:mda.Universe(str(p/'system.top'),str(p/f'trajectory.{ext}'),topology_format='ITP') for ext in ['dcd','xtc']}
t=dict(frames=0,dcd_events=0,xtc_events=0,shared_events=0,dcd_only=0,xtc_only=0,identical_frames=0)
for start in range(0,10000,100):
 frames={ext:native_frames(v,start,start+100) for ext,v in u.items()}
 for (label,a),(label2,b) in zip(frames['dcd'],frames['xtc']):
  assert label==label2;a=set(a);b=set(b)
  t['frames']+=1;t['dcd_events']+=len(a);t['xtc_events']+=len(b);t['shared_events']+=len(a&b)
  t['dcd_only']+=len(a-b);t['xtc_only']+=len(b-a);t['identical_frames']+=int(a==b)
 if (start+100)%1000==0: print('Compared compression',start+100,flush=True)
t['symmetric_event_difference']=t['dcd_only']+t['xtc_only']
t['note']='Both use system.top, identical atom selections and geometry; only coordinate trajectory representation changes.'
(Path(__file__).parent/'compression_comparison.json').write_text(json.dumps(t,indent=2)+'\n')
print(json.dumps(t,indent=2))
