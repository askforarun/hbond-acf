"""Bundle small numerical figure inputs and checksums; no trajectories are copied."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parents[2]

def coordinate_storage_estimate():
    """Return the illustrative float32-position budget; no input file is needed."""
    return dict(atoms=350000, frames=75000, saved_interval_ps=.004, nominal_record_ps=300,
                coordinate_payload_bytes=12*350000*75000, measured=False,
                definition='Three float32 positions per atom per frame; coordinate storage only, not total process RSS',
                note='Dimensional estimate for a system of this size; not a measurement.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=ROOT/'results/sampling_v2')
    parser.add_argument('--destination',type=Path,default=ROOT/'data/sampling_v2')
    args=parser.parse_args()
    expected=[]
    for name in ['water','cellulose']:
        expected.extend(Path(name)/f'stride_{s}.csv' for s in [1,2,5,10,25,50])
        expected.extend(Path(name)/f for f in ['full_lag.csv','resolution_summary.csv','summary.json'])
    expected.extend(Path('memory')/f'{name}_{mode}.json' for name in ['water','cellulose'] for mode in ['reader','memory'])
    for relative in expected:
        if not (args.source/relative).is_file():
            raise FileNotFoundError(args.source/relative)
    manifest={}
    for relative in expected:
        target=args.destination/relative
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(args.source/relative,target)
        manifest[str(relative)]=hashlib.sha256(target.read_bytes()).hexdigest()
    estimate=coordinate_storage_estimate()
    target=args.destination/'memory/coordinate_storage_estimate.json'
    target.write_text(json.dumps(estimate,indent=2)+'\n')
    manifest[str(target.relative_to(args.destination))]=hashlib.sha256(target.read_bytes()).hexdigest()
    (args.destination/'SHA256.json').write_text(json.dumps(manifest,indent=2)+'\n')
    (args.destination/'README.md').write_text('''# Figure source tables\n\nThese small CSV and JSON files contain the version-2 ACF curves, native sampling metadata and fresh-process memory measurements. They are the inputs to `python analysis/sampling_v2/plot.py`; no trajectory is needed to redraw the figures. `SHA256.json` records each numerical file.\n\nThe resolution experiments use the first nominal 30 ps of the local water and cellulose records. The memory experiment makes the full 300 ps records available but requests only three short native continuous-survival passes. All coordinates are loaded only in the `memory` storage mode.\n\n`memory/coordinate_storage_estimate.json` is an explicitly labelled estimate for 350,000 atoms, not a measurement.\n\nThese tables permit figure reproduction and numerical checks, not an independent rerun of contact detection. Recalculating the molecular ACFs requires the [fine-grid coordinates](https://github.com/askforarun/hbond-acf/releases/tag/fine-grid-data-v1).\n''')
    print('Bundled',len(manifest),'numerical files:',args.destination)

if __name__=='__main__':main()
