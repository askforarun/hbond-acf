"""Record source simulation settings and check the local 1 ns DCD excerpt."""
from pathlib import Path
import hashlib,json,sys
import MDAnalysis as mda
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'trajectories/openmm_tip3p_1ns'
SOURCE=Path('/users/ass2009/sharedscratch/polarizable_cellulose/bulk_water/workspace/04c2213ab00d97fd95edea88e753de28/nvt')
report=json.loads((SOURCE/'report.json').read_text())
u=mda.Universe(str(DATA/'system.top'),str(DATA/'trajectory.dcd'),topology_format='ITP')
v=mda.Universe(str(DATA/'system.top'),str(SOURCE/'trajectory.dcd'),topology_format='ITP')
for frame in [0,4999,9999]:
 a=u.trajectory[frame];b=v.trajectory[frame]
 assert np.array_equal(a.positions,b.positions)
 assert np.array_equal(a.dimensions,b.dimensions)
 assert np.isclose(a.time,b.time,rtol=1e-5,atol=1e-8)
result=dict(source_job=SOURCE.parent.name,source_run_frames=len(v.trajectory),
    excerpt_frames=len(u.trajectory),verified_source_frame_indices=[0,4999,9999],
    openmm_version='8.6.1',source_report=report,
    details=dict(forcefield='CHARMM36 July 2022 distribution, CHARMM-modified TIP3P',
      temperature_K=300,integrator='LangevinMiddleIntegrator',timestep_fs=2,
      thermalization_ps=20,thermalization_friction_per_ps=5,production_friction_per_ps=1,
      source_production_ps=5000,excerpt_ps=[.1,1000.],pme_tolerance=1e-6,
      nonbonded_cutoff_nm=1.2,lj_force_switch_nm=[1.,1.2],rigid_water=True,
      constraints=1560,barostat=False,center_of_mass_motion_remover=True,seed=840251,
      box_length_nm=report['volume']['length_nm'],cuda_precision='mixed',
      constraint_tolerance=1e-5,additional_equilibration_discard_ps=0),
    files_sha256={name:hashlib.sha256((SOURCE/name).read_bytes()).hexdigest()
                  for name in ['report.json','system.xml','topology.pdb']},
    note='Settings traced to source report, build/nvt code, and serialized system. Three sampled frames verify the excerpt mapping; this is not a thermodynamic stationarity validation.')
(ROOT/'validation/simulation_provenance.json').write_text(json.dumps(result,indent=2)+'\n')
print('Source simulation and excerpt mapping verified')
