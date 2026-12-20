"""Both documented plot-input formats work without molecular trajectories."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

ROOT=Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('input_format',['bundle','raw','bundle_without_estimate'])
def test_plot_reproduces_tables_without_requiring_an_estimate_file(tmp_path,input_format):
    source=tmp_path/input_format
    shutil.copytree(ROOT/'data/sampling_v2',source)
    if input_format!='bundle':
        (source/'memory/coordinate_storage_estimate.json').unlink()
    if input_format=='raw':
        (source/'SHA256.json').unlink()
    output=tmp_path/'figures'
    env=os.environ.copy()
    env['MPLCONFIGDIR']=str(tmp_path/'matplotlib')
    subprocess.run([sys.executable,str(ROOT/'analysis/sampling_v2/plot.py'),
                    '--data-dir',str(source),'--output-dir',str(output)],
                   check=True,capture_output=True,text=True,env=env)
    summary=json.loads((output/'results_summary.json').read_text())
    expected=json.loads((ROOT/'data/sampling_v2/memory/coordinate_storage_estimate.json').read_text())
    assert summary['coordinate_storage_estimate']==expected
    for filename in ['lifetime_rows.tex','memory_rows.tex','decomposition_text.tex']:
        assert (output/filename).read_text()==(ROOT/'preprint_hbond_baseline'/filename).read_text()
    for name in ['sampling_resolution','sampling_lifetime','half_lag','memory_use']:
        assert (output/f'{name}.pdf').stat().st_size>1000
        assert (output/f'{name}.png').stat().st_size>1000
