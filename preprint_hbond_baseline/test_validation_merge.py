"""Disjoint validation ranges must union triplet identities, not sum pool sizes."""
import gzip
import json
from pathlib import Path
import subprocess
import sys


def test_merge_disjoint_ranges_unions_unique_triplets(tmp_path):
    a,b=[1,2,3],[4,5,6]
    parts=[]
    for frame in range(2):
        part=tmp_path/f'part{frame}';part.mkdir();parts.append(part)
        matched=[a] if frame==0 else [a,b]
        summary=dict(frames=1,frame_range=[frame,frame+1],gromacs_version='2026.1',input_sha256={'top':'same'},
            comparisons={'native_mdanalysis':dict(reference=1,comparison=1,shared=1,frames_identical=1),
                         'matched_gromacs_geometry':dict(reference=1,comparison=len(matched),shared=1,frames_identical=int(frame==0))},
            mismatch_examples={'native_mdanalysis':[],'matched_gromacs_geometry':[]})
        (part/'summary.json').write_text(json.dumps(summary))
        (part/'per_frame.tsv').write_text(f'frame\n{frame}\n')
        (part/'donor_option_validation.json').write_text('{}')
        with gzip.open(part/'triplet_pools.json.gz','wt') as f:
            json.dump({'gromacs':[a],'native_mdanalysis':[a],'matched_gromacs_geometry':matched},f)
        with gzip.open(part/'mdanalysis_triplets.tsv.gz','wt') as f:
            f.write(f'frame\tdonor_atom\thydrogen_atom\tacceptor_atom\n{frame}\t1\t2\t3\n')
    out=tmp_path/'merged'
    script=Path(__file__).resolve().parents[1]/'validation/merge_comparisons.py'
    subprocess.run([sys.executable,str(script),*[str(p) for p in parts],'--output-dir',str(out)],check=True,capture_output=True)
    result=json.loads((out/'summary.json').read_text())
    assert result['frames']==2 and result['frame_range']==[0,2]
    native=result['comparisons']['native_mdanalysis'];donor=result['comparisons']['matched_gromacs_geometry']
    assert native['reference']==2 and native['gromacs_unique_triplets']==1
    assert donor['comparison']==3 and donor['mdanalysis_unique_triplets']==2
    assert donor['event_jaccard']==2/3 and donor['unique_triplet_jaccard']==.5
    with gzip.open(out/'mdanalysis_triplets.tsv.gz','rt') as f:
        assert len(f.readlines())==3
