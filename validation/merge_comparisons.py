"""Merge disjoint compare_gromacs.py frame ranges, including exact triplet pools."""
import argparse,csv,gzip,json
from pathlib import Path


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parts',nargs='+',type=Path)
    parser.add_argument('--output-dir',type=Path,required=True)
    args=parser.parse_args()
    records=sorted([(p,json.loads((p/'summary.json').read_text())) for p in args.parts],key=lambda v:v[1]['frame_range'][0])
    expected=records[0][1]['frame_range'][0]
    pools={k:set() for k in ['gromacs','native_mdanalysis','matched_gromacs_geometry']}
    summary=dict(records[0][1]); summary['comparisons']={k:{v:0 for v in ['reference','comparison','shared','frames_identical']} for k in summary['comparisons']}
    summary['mismatch_examples']={k:[] for k in summary['comparisons']}
    out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
    with (out/'per_frame.tsv').open('w') as table,gzip.open(out/'mdanalysis_triplets.tsv.gz','wt') as native:
        for index,(part,result) in enumerate(records):
            lo,hi=result['frame_range'];assert lo==expected;expected=hi
            assert result['gromacs_version']==summary['gromacs_version']
            assert result['input_sha256']==summary['input_sha256']
            with gzip.open(part/'triplet_pools.json.gz','rt') as handle:
                for key,items in json.load(handle).items(): pools[key].update(map(tuple,items))
            for filename,target,opener in [('per_frame.tsv',table,open),('mdanalysis_triplets.tsv.gz',native,gzip.open)]:
                with opener(part/filename,'rt') as handle:
                    header=next(handle)
                    if index==0:target.write(header)
                    for line in handle:target.write(line)
            for key,t in summary['comparisons'].items():
                for metric in t:t[metric]+=result['comparisons'][key][metric]
                summary['mismatch_examples'][key].extend(result['mismatch_examples'][key])
    for key,t in summary['comparisons'].items():
        t.update(gromacs_only=t['reference']-t['shared'],mdanalysis_only=t['comparison']-t['shared'],
            event_jaccard=t['shared']/(t['reference']+t['comparison']-t['shared']),
            gromacs_unique_triplets=len(pools['gromacs']),mdanalysis_unique_triplets=len(pools[key]),
            unique_triplet_jaccard=len(pools['gromacs']&pools[key])/len(pools['gromacs']|pools[key]))
        summary['mismatch_examples'][key]=summary['mismatch_examples'][key][:20]
    summary.update(frames=sum(r['frames'] for _,r in records),frame_range=[records[0][1]['frame_range'][0],expected])
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    if all((p/'donor_option_validation.json').exists() for p,_ in records):
        t=summary['comparisons']['matched_gromacs_geometry']
        verification=dict(frames=summary['frames'],gromacs_events=t['reference'],donor_mode_events=t['comparison'],shared_events=t['shared'],identical_frames=t['frames_identical'])
        (out/'donor_option_validation.json').write_text(json.dumps(verification,indent=2)+'\n')
    print(json.dumps(summary['comparisons'],indent=2))

if __name__=='__main__':main()
