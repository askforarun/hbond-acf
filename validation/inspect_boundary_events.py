"""Recompute the two cutoff events; do not emulate complete GROMACS internals."""
from pathlib import Path
import json
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance,calc_angles,calc_bonds
p=Path(__file__).resolve().parents[1]/'trajectories/openmm_tip3p_1ns'
u=mda.Universe(str(p/'system.top'),str(p/'trajectory.xtc'),topology_format='ITP')
records=[]
for frame,triplet in [(2505,(304,306,1303)),(3364,(1255,1257,1186))]:
 ts=u.trajectory[frame];d,h,a=u.atoms[np.array(triplet)-1].positions
 single_candidates,single_distances=capped_distance(d[None],a[None],max_cutoff=3.5,min_cutoff=1.,box=ts.dimensions)
 hydrogens=u.select_atoms('name HW1 HW2'); acceptors=u.select_atoms('name OW')
 donors=u.atoms[[atom.bonded_atoms[0].index for atom in hydrogens]]
 pairs,all_distances=capped_distance(donors.positions,acceptors.positions,max_cutoff=3.5,min_cutoff=1.,box=ts.dimensions)
 hi=int(np.flatnonzero(hydrogens.indices==triplet[1]-1)[0]); ai=int(np.flatnonzero(acceptors.indices==triplet[2]-1)[0])
 mask=(pairs[:,0]==hi)&(pairs[:,1]==ai)
 candidates=pairs[mask];distances=all_distances[mask]
 entry=dict(frame=frame,triplet=triplet,mdanalysis_full_search_retained=bool(len(candidates)),
            single_pair_search_retained=bool(len(single_candidates)),
            mdanalysis_search_distance=distances.tolist(),
            later_calc_bonds_angstrom=float(calc_bonds(d,a,box=ts.dimensions)),
            mdanalysis_angle_degrees=float(np.rad2deg(calc_angles(a,d,h,box=ts.dimensions))))
 for dtype in [np.float32,np.float64]:
  box=ts.dimensions[:3].astype(dtype)
  da=(a.astype(dtype)-d.astype(dtype));da-=box*np.rint(da/box)
  dh=(h.astype(dtype)-d.astype(dtype));dh-=box*np.rint(dh/box)
  angle=np.arctan2(np.linalg.norm(np.cross(da,dh)),np.dot(da,dh))*dtype(180/np.pi)
  entry[dtype.__name__]=dict(distance_squared_angstrom=float(np.dot(da,da)),angle_degrees=float(angle))
 records.append(entry)
out=dict(events=records,gromacs_source='https://github.com/gromacs/gromacs/blob/v2026.1/src/gromacs/trajectoryanalysis/modules/hbond.cpp#L994-L1008',
 gromacs_source_predicates='reject vectorDA.norm() > hbDistCutoff_; accept degree <= hbAngleCutoff_',
 note='Direct float32/float64 minimum-image recomputations are diagnostics, not reproductions of every operation in either compiled neighbor-search implementation. Residual cause remains consistent with numerical cutoff effects, not proven solely by these values.')
(Path(__file__).parent/'boundary_diagnostics.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
