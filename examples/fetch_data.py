"""Verify and extract tutorial inputs.

The quick start downloads the public v0.4.0 example archive. Fine-grid
v0.5.0 archives are prepared locally; their public upload is pending.
"""
from pathlib import Path
import argparse,hashlib,json,tarfile,urllib.request,shutil
ROOT=Path(__file__).resolve().parents[1]
BASE='https://github.com/askforarun/hbond-acf/releases/download/v0.5.0/'
ASSETS={'quickstart':'hbond-acf-example-data.tar.gz','water':'water-fine-300ps.tar.gz','cellulose':'cellulose-fine-300ps.tar.gz','gromacs':'hbond-acf-gromacs-validation.tar.gz'}
def sha(path):
 d=hashlib.sha256()
 with path.open('rb') as f:
  for chunk in iter(lambda:f.read(8*1024*1024),b''):d.update(chunk)
 return d.hexdigest()
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('dataset',choices=ASSETS);p.add_argument('--archive',type=Path,help='Use a local copy instead of downloading');p.add_argument('--checksums',type=Path,help='Local release checksum JSON');args=p.parse_args()
 base=BASE if args.dataset!='quickstart' else BASE.replace('v0.5.0','v0.4.0')
 checks=json.loads(args.checksums.read_text()) if args.checksums else json.load(urllib.request.urlopen(base+'SHA256.json',timeout=60))
 name=ASSETS[args.dataset];cache=ROOT/'.tutorial_downloads';cache.mkdir(exist_ok=True)
 archive=args.archive or cache/name
 if not archive.exists():
  temporary=archive.with_suffix(archive.suffix+'.partial')
  print('Downloading',name,flush=True)
  with urllib.request.urlopen(base+name,timeout=120) as source,temporary.open('wb') as target:shutil.copyfileobj(source,target,8*1024*1024)
  temporary.rename(archive)
 if sha(archive)!=checks[name]:raise ValueError('Archive checksum mismatch: '+str(archive))
 with tarfile.open(archive,'r:gz') as t:
  members=t.getmembers()
  manifest_name='example_data/SHA256.json' if args.dataset=='quickstart' else 'SHA256_'+args.dataset.upper()+'.json'
  per_file={}
  if args.dataset!='gromacs':per_file=json.load(t.extractfile(manifest_name))
  if args.dataset=='quickstart':per_file={'example_data/'+name:value for name,value in per_file.items()}
  for member in members:
   path=Path(member.name)
   if path.is_absolute() or '..' in path.parts or member.issym() or member.islnk():raise ValueError('Unsafe archive path')
   if args.dataset=='gromacs':
    prefix='water_validation/trajectories/'
    if not member.name.startswith(prefix):continue
    path=Path('trajectories')/member.name.removeprefix(prefix)
   target=ROOT/path
   if member.isdir():target.mkdir(parents=True,exist_ok=True);continue
   if not member.isfile():raise ValueError('Unsupported archive member')
   expected=per_file.get(member.name)
   if target.exists():
    if expected and sha(target)==expected:continue
    if member.name==manifest_name and target.read_bytes()==t.extractfile(member).read():continue
    raise FileExistsError('Refusing to overwrite '+str(target))
   target.parent.mkdir(parents=True,exist_ok=True)
   with t.extractfile(member) as source,target.open('wb') as output:shutil.copyfileobj(source,output,8*1024*1024)
   if expected and sha(target)!=expected:raise ValueError('Extracted-file checksum mismatch: '+str(target))
 print('Verified and extracted',args.dataset,'inputs under',ROOT,flush=True)
if __name__=='__main__':main()
