"""Prepare portable per-system archives; no remote upload is performed."""
from pathlib import Path
import argparse,json,hashlib,tarfile,io
ROOT=Path(__file__).resolve().parents[1]
def digest(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
 return h.hexdigest()
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('dataset',choices=['water','cellulose']);a=p.parse_args();name=a.dataset
 files={}
 def add(path,arc):
  if path.is_file():files[str(arc)]=path
 if name=='water':
  for f in (ROOT/'water/inputs').rglob('*'):add(f,Path('water/inputs')/f.relative_to(ROOT/'water/inputs'))
  for f in (ROOT/'water/output_0p004ps').iterdir():add(f,Path('water/output_0p004ps')/f.name)
 else:
  for f in (ROOT/'cellulose/build/system').rglob('*'):add(f,Path('cellulose/build/system')/f.relative_to(ROOT/'cellulose/build/system'))
  for f in (ROOT/'cellulose/output').glob('production_600K_300ps_0p004ps.*'):add(f,Path('cellulose/output')/f.name)
  for suffix in ['gro','cpt']:add(ROOT/f'cellulose/output/npt_600K.{suffix}',f'cellulose/output/npt_600K.{suffix}')
 for folder in ['fine_sampling','paired_acfs']:
  for f in (ROOT/name/folder).glob('*'):add(f,Path(name)/folder/f.name)
 manifest={arc:digest(f) for arc,f in sorted(files.items())}
 out=ROOT/'release_bundle/v0.5.0';out.mkdir(parents=True,exist_ok=True);dest=out/f'{name}-fine-300ps.tar.gz'
 note=f'''# {name}: 300 ps fine-sampling tutorial data\n\nExtract at the repository root. Production frames are saved every 0.004 ps; native lifetime examples use step=1. The 0.008 ps analysis is deliberate subsampling, not a finer-resolution equivalent. Force-field files retain their original attribution and documentation and are not relicensed under the application MIT licence. The SHA256 manifest covers every archived file. Current code and scripts are in the versioned repository.\n'''
 with tarfile.open(dest,'w:gz',compresslevel=1) as t:
  for arc,f in sorted(files.items()):t.add(f,arcname=arc,recursive=False)
  for filename,text in [(f'{name.upper()}_DATA_README.md',note),(f'SHA256_{name.upper()}.json',json.dumps(manifest,indent=2)+'\n')]:
   data=text.encode();info=tarfile.TarInfo(filename);info.size=len(data);t.addfile(info,io.BytesIO(data))
 print(dest,dest.stat().st_size,flush=True)
if __name__=='__main__':main()
