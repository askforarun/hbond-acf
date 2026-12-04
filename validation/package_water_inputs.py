"""Prepare a local portable water-validation archive; does not publish data."""
import hashlib
import json
from pathlib import Path
import re
import shutil
import tarfile

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT/'trajectories/openmm_tip3p_1ns'
STAGE = SOURCE/'portable_validation'
DATA = STAGE/'trajectories/openmm_tip3p_1ns'
if STAGE.exists():
    shutil.rmtree(STAGE)
DATA.mkdir(parents=True, exist_ok=True)
original = (SOURCE/'system.top').read_text()
includes = re.findall(r'#include\s+"([^"]+)"', original)
forcefield = Path(includes[0]).parent
shutil.copytree(forcefield, DATA/forcefield.name, dirs_exist_ok=True)
portable = original
for include in includes:
    portable = portable.replace(include, forcefield.name+'/'+Path(include).name)
(DATA/'system.top').write_text(portable)
(DATA/'original_system.top').write_text(original)
for name in ['trajectory.xtc','system.gro','system.xml']:
    shutil.copy2(SOURCE/name,DATA/name)
comparison = DATA/'gromacs_comparison'
comparison.mkdir(exist_ok=True)
for name in ['gromacs_triplets.ndx','gromacs_counts.xvg','hbond.log','grompp.log']:
    shutil.copy2(SOURCE/'gromacs_comparison'/name,comparison/name)
(STAGE/'validation').mkdir(exist_ok=True)
for item in (ROOT/'validation').iterdir():
    if item.is_file() and item.suffix in {'.py','.md','.json','.mdp'}:
        shutil.copy2(item, STAGE/'validation'/item.name)
for name in ['requirements.txt']:
    shutil.copy2(ROOT/name,STAGE/name)
if (ROOT/'validation/native_gromacs/summary.json').exists():
    shutil.copytree(ROOT/'validation/native_gromacs',STAGE/'validation/native_gromacs')
(STAGE/'README.md').write_text('''# Portable water validation inputs

Install requirements.txt, then follow validation/README.md from this directory.
The supplied system.top uses relative includes into the bundled force-field folder.
original_system.top preserves the original absolute-include file and original topology hash.
Coordinates and reference triplets are unchanged; the SHA256 manifest covers each bundled file.
The original DCD is retained in the working repository but is not needed for the same-XTC comparison.
This archive is prepared locally and has not been deposited or assigned a DOI.
''')
manifest={str(p.relative_to(STAGE)):hashlib.sha256(p.read_bytes()).hexdigest()
          for p in sorted(STAGE.rglob('*')) if p.is_file() and p.name!='SHA256.json'}
(STAGE/'SHA256.json').write_text(json.dumps(manifest,indent=2)+'\n')
archive=SOURCE/'water_validation_inputs.tar.gz'
with tarfile.open(archive,'w:gz') as tar:
    tar.add(STAGE,arcname='water_validation')
print(archive,archive.stat().st_size,'bytes')
