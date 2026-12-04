"""Small deterministic checks of the documented native API choices."""
from pathlib import Path
import sys
import numpy as np
import pytest
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'examples'), str(ROOT/'preprint_hbond_baseline')]
from native_autocorrelation import run_native
from validate_markov import coordinate_universe, native_curves
from MDAnalysis.lib.correlations import autocorrelation, correct_intermittency


def test_returning_contact_is_intermittent_but_not_continuous():
    states = np.array([[1,1], [0,1], [0,0], [1,1]], dtype=bool)
    curves = native_curves(states, 3)
    np.testing.assert_allclose(curves['intermittent'], [1,.5,0,1])
    np.testing.assert_allclose(curves['continuous'], [1,.5,0,0])


def test_gap_tolerance_is_not_unrestricted_recurrence():
    frames = [{1}, set(), set(), {1}]
    for gap, expected in [(0,0), (1,0), (2,1)]:
        corrected = correct_intermittency(frames, gap)
        _, survival, _ = autocorrelation(corrected, tau_max=3)
        assert survival[-1] == expected


@pytest.mark.parametrize("dt", [1., 1.00000005])
def test_maximum_time_uses_native_output_grid_without_half_rule(dt):
    u = coordinate_universe(np.ones((4, 2), dtype=bool))
    u.trajectory.ts.dt = dt
    curves, metadata = run_native(u, 'name H', 'name O', max_time_ps=3., nruns=1)
    np.testing.assert_allclose(curves['continuous']['time_ps'], [0,1,2,3])
    np.testing.assert_allclose(curves['continuous']['acf'], 1.)
    assert metadata['actual_maximum_time_ps'] == pytest.approx(3.)
    with pytest.raises(ValueError, match='shorter than the record'):
        run_native(u, 'name H', 'name O', max_time_ps=4.)
