"""Standalone 300 ps OpenMM NVT water continuation, with periodic DCD output."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import time
import openmm
from openmm import app,unit


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--duration-ps',type=float,default=300.)
    parser.add_argument('--frame-interval-ps',type=float,default=.004)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--seed',type=int,default=20261203)
    parser.add_argument('--output-dir',type=Path,default=Path(__file__).resolve().parent/'output_0p004ps')
    args=parser.parse_args()
    if args.duration_ps<=0 or args.threads<1:parser.error('duration and threads must be positive')
    root=Path(__file__).resolve().parent;inputs=root/'inputs';out=args.output_dir.resolve()
    if out.exists() and any(out.iterdir()):raise FileExistsError(f'Nonempty output: {out}')
    out.mkdir(parents=True,exist_ok=True)
    system=openmm.XmlSerializer.deserialize((inputs/'system.xml').read_text())
    state=openmm.XmlSerializer.deserialize((inputs/'start_state.xml').read_text())
    gro=app.GromacsGroFile(str(inputs/'system.gro'))
    topology=app.GromacsTopFile(str(inputs/'system.top'),periodicBoxVectors=gro.getPeriodicBoxVectors()).topology
    integrator=openmm.LangevinMiddleIntegrator(300*unit.kelvin,1/unit.picosecond,.002*unit.picosecond)
    integrator.setConstraintTolerance(1e-5);integrator.setRandomNumberSeed(args.seed)
    platform=openmm.Platform.getPlatformByName('CPU')
    sim=app.Simulation(topology,system,integrator,platform,{'Threads':str(args.threads)})
    sim.context.setState(state);sim.context.setTime(0);sim.context.setStepCount(0);sim.currentStep=0
    expected=int(round(args.duration_ps/.002))
    interval_steps=int(round(args.frame_interval_ps/.002))
    if interval_steps<1 or abs(interval_steps*.002-args.frame_interval_ps)>1e-9:
        raise ValueError('Frame interval must be a positive multiple of the 0.002 ps timestep')
    if abs(expected*.002-args.duration_ps)>1e-9 or expected%interval_steps:
        raise ValueError('Duration must be an exact multiple of the frame interval')
    energy=sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    import math
    if not math.isfinite(energy):raise ValueError('Nonfinite initial potential energy')
    with (out/'start.pdb').open('w') as handle:
        app.PDBFile.writeFile(topology,sim.context.getState(getPositions=True).getPositions(),handle)
    (out/'integrator.xml').write_text(openmm.XmlSerializer.serialize(integrator))
    settings=dict(status='running',system='520-water CHARMM-modified TIP3P',openmm_version=openmm.__version__,
        platform=platform.getName(),threads=args.threads,seed=args.seed,temperature_K=300,dt_ps=.002,
        friction_per_ps=1,constraint_tolerance=1e-5,duration_ps=args.duration_ps,expected_steps=expected,
        frame_interval_ps=args.frame_interval_ps,expected_frames=expected//interval_steps,initial_potential_kj_mol=energy,
        start='saved source NVT endpoint positions/velocities, fresh integrator RNG, output time reset',
        input_sha256={name:hashlib.sha256((inputs/name).read_bytes()).hexdigest()
                      for name in ['system.xml','start_state.xml','system.top','system.gro']})
    (out/'report.json').write_text(json.dumps(settings,indent=2)+'\n')
    started=time.monotonic()
    with (out/'energy.csv').open('w') as log:
        dcd=app.DCDReporter(str(out/'trajectory.dcd'),interval_steps,enforcePeriodicBox=True)
        sim.reporters=[dcd,app.StateDataReporter(log,500,step=True,time=True,potentialEnergy=True,
            kineticEnergy=True,temperature=True,volume=True,speed=True)]
        for offset in range(0,expected,5000):
            sim.step(min(5000,expected-offset))
            sim.saveCheckpoint(str(out/'checkpoint.chk'))
            current=sim.context.getState(getEnergy=True)
            value=current.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            if not math.isfinite(value):raise ValueError('Nonfinite potential energy')
            settings.update(completed_steps=sim.currentStep,elapsed_seconds=time.monotonic()-started)
            (out/'report.json').write_text(json.dumps(settings,indent=2)+'\n')
            print(f'{sim.currentStep}/{expected} steps; {sim.currentStep*.002:.1f} ps; {value:.3f} kJ/mol',flush=True)
        dcd._out.close()
    sim.saveState(str(out/'final_state.xml'))
    with (out/'final.pdb').open('w') as handle:
        app.PDBFile.writeFile(topology,sim.context.getState(getPositions=True).getPositions(),handle)
    settings.update(status='completed',elapsed_seconds=time.monotonic()-started)
    (out/'report.json').write_text(json.dumps(settings,indent=2)+'\n')
    print('Completed standalone water run',flush=True)

if __name__=='__main__':main()
