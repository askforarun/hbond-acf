"""A skipped break changes native continuous survival, but not recurrence at common times."""
from pathlib import Path
import sys
import numpy as np
import pytest
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'analysis/sampling_v2'), str(ROOT/'validation')]
from analyze import native
from validate_markov import coordinate_universe


def test_subsampling_misses_breaks_while_preserving_intermittent_endpoints():
    states = np.array([[1], [0], [1], [0], [1], [0], [1], [0], [1]], dtype=bool)
    fine = coordinate_universe(states)
    coarse = coordinate_universe(states[::2])
    coarse.trajectory.ts.dt = 2.
    fine_values = {}
    coarse_values = {}
    for kind in ['continuous', 'intermittent']:
        tf, fine_values[kind], _, _ = native(fine, kind, 'name H', 'name O', 4, nruns=1)
        tc, coarse_values[kind], _, _ = native(coarse, kind, 'name H', 'name O', 2, nruns=1)
    np.testing.assert_allclose(tf[::2], tc)
    np.testing.assert_allclose(fine_values['intermittent'][::2], coarse_values['intermittent'])
    np.testing.assert_allclose(fine_values['continuous'], [1,0,0,0,0])
    np.testing.assert_allclose(coarse_values['continuous'], [1,1,1])


@pytest.mark.parametrize('nframes', [6, 9])
def test_half_lag_rule_is_enforced_and_diagnostic_is_explicit(nframes):
    u = coordinate_universe(np.ones((nframes,1), dtype=bool))
    half_limit = (nframes-1)//2
    time, _, _, meta = native(u, 'intermittent', 'name H', 'name O', half_limit, nruns=1)
    assert time[-1] <= (nframes-1)*u.trajectory.dt/2
    assert meta['half_lag_rule_enforced']
    with pytest.raises(ValueError, match='Tutorial half-lag rule'):
        native(u, 'intermittent', 'name H', 'name O', half_limit+1, nruns=1)
    full_time, _, _, full_meta = native(
        u, 'intermittent', 'name H', 'name O', nframes-1, nruns=1, full_lag_diagnostic=True)
    assert full_time[-1] == (nframes-1)*u.trajectory.dt
    assert full_meta['full_lag_diagnostic']
    assert not full_meta['half_lag_rule_enforced']
