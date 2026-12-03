"""MDAnalysis trajectory detection and ACF regression tests."""
import csv
import gzip
import subprocess
import sys
import unittest
from pathlib import Path
import numpy as np
from hbond_acf import (
    _select_time_origins, _select_lag_steps,
    compute_hbond_acf_from_frames, union_hbond_triplets, write_hbond_acf_txt,
)
from hbond_acf_mdanalysis import (
    frames_from_hbond_rows, frames_from_universe,
    write_triplets_tsv,
)
REPO_ROOT = Path(__file__).resolve().parent

def test_mdanalysis_rows_keep_selected_frame_order_and_convert_indices():
    rows = np.asarray([[5, 0, 1, 2, 2.8, 180], [1, 3, 4, 5, 2.9, 165]])
    frames = frames_from_hbond_rows(rows, [1, 3, 5])
    assert frames == [
        ("frame_1", [(4, 5, 6)]),
        ("frame_3", []),
        ("frame_5", [(1, 2, 3)]),
    ]

def test_mdanalysis_adapter_detects_geometry_on_a_synthetic_trajectory():
    try:
        import MDAnalysis as mda
    except ImportError as exc:
        raise unittest.SkipTest("optional MDAnalysis dependency is not installed") from exc
    from MDAnalysis.coordinates.memory import MemoryReader

    universe = mda.Universe.empty(
        3, n_residues=3, atom_resindex=np.arange(3), trajectory=True
    )
    universe.add_TopologyAttr("names", ["OD", "HD", "OA"])
    universe.add_TopologyAttr("types", ["O", "H", "O"])
    universe.add_TopologyAttr("masses", [16.0, 1.008, 16.0])
    universe.add_TopologyAttr("bonds", [(0, 1)])
    coordinates = np.asarray([
        [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [2.8, 0.0, 0.0]],
        [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [2.8, 0.0, 0.0]],
        [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [0.0, 2.8, 0.0]],
    ])
    universe.load_new(coordinates, format=MemoryReader, dt=1.0)

    frames, spacing = frames_from_universe(
        universe,
        donors_sel="name OD",
        hydrogens_sel="name HD",
        acceptors_sel="name OA",
        d_a_cutoff=3.5,
        d_h_a_angle_cutoff=150.0,
    )

    assert spacing == 1.0
    assert frames == [
        ("frame_0", [(1, 2, 3)]),
        ("frame_1", [(1, 2, 3)]),
        ("frame_2", []),
    ]
    selected, selected_spacing = frames_from_universe(
        universe,
        donors_sel="name OD",
        hydrogens_sel="name HD",
        acceptors_sel="name OA",
        start=0,
        stop=3,
        step=2,
    )
    assert selected_spacing == 2.0
    assert selected == [("frame_0", [(1, 2, 3)]), ("frame_2", [])]
    with np.testing.assert_raises_regex(ValueError, "conflicts with trajectory spacing"):
        frames_from_universe(
            universe,
            donors_sel="name OD",
            hydrogens_sel="name HD",
            acceptors_sel="name OA",
            dt_ps=1.5,
        )
    _, trusted_spacing = frames_from_universe(
        universe,
        donors_sel="name OD",
        hydrogens_sel="name HD",
        acceptors_sel="name OA",
        dt_ps=1.5,
        trust_dt_ps=True,
    )
    assert trusted_spacing == 1.5
    acf = compute_hbond_acf_from_frames(
        selected,
        triplets=union_hbond_triplets(selected),
        dt_ps=selected_spacing,
        sample_time_ps=2.0,
        bond_type="intermittent",
    )
    np.testing.assert_allclose(acf["acf"], [1.0, 0.0])

def test_compute_acf_rejects_empty_triplet_pool() -> None:
    frames = [("hbonds_PVA_frame_0", [(1, 2, 3)])]
    try:
        compute_hbond_acf_from_frames(
            frames,
            triplets=[],
            dt_ps=0.008,
            sample_time_ps=0.008,
            origin_spacing_ps=0.008,
            lag_spacing_ps=0.008,
            bond_type="intermittent",
        )
    except ValueError as exc:
        assert "triplet" in str(exc).lower()
    else:
        raise AssertionError("expected ValueError for an empty triplet pool")

def test_compute_acf_rejects_unknown_bond_type() -> None:
    frames = [("hbonds_PVA_frame_0", [(1, 2, 3)])]
    try:
        compute_hbond_acf_from_frames(
            frames,
            triplets=[(1, 2, 3)],
            dt_ps=0.008,
            sample_time_ps=0.008,
            origin_spacing_ps=0.008,
            lag_spacing_ps=0.008,
            bond_type="sporadic",
        )
    except ValueError as exc:
        assert "intermittent" in str(exc)
    else:
        raise AssertionError("expected ValueError for an unknown bond_type")

def test_acf_on_a_hand_checked_toy_trajectory() -> None:
    """A six-frame toy trajectory gives hand-checkable multi-origin ACF values.

    Triplet A is bonded at every frame. Triplet B follows the pattern
    1, 1, 0, 1, 1, 0. With a three-frame lag window, the fixed-origin
    estimator uses three time origins (frames 0-2) for every lag. This gives
    intermittent values 1, 4/5, 4/5, 1 and continuous values 1, 4/5, 3/5, 3/5.
    """
    a, b = (1, 2, 3), (4, 5, 6)
    frames = [
        ("hbonds_PVA_frame_0", [a, b]),
        ("hbonds_PVA_frame_1", [a, b]),
        ("hbonds_PVA_frame_2", [a]),
        ("hbonds_PVA_frame_3", [a, b]),
        ("hbonds_PVA_frame_4", [a, b]),
        ("hbonds_PVA_frame_5", [a]),
    ]
    kwargs = dict(
        triplets=[a, b], dt_ps=1.0, sample_time_ps=3.0
    )

    intermittent = compute_hbond_acf_from_frames(frames, bond_type="intermittent", **kwargs)
    continuous = compute_hbond_acf_from_frames(frames, bond_type="continuous", **kwargs)

    np.testing.assert_allclose(intermittent["time_ps"], [0.0, 1.0, 2.0, 3.0])
    np.testing.assert_allclose(intermittent["acf"], [1.0, 4.0 / 5.0, 4.0 / 5.0, 1.0])
    np.testing.assert_allclose(continuous["acf"], [1.0, 4.0 / 5.0, 3.0 / 5.0, 3.0 / 5.0])

def _toy_frames() -> list[tuple[str, list[tuple[int, int, int]]]]:
    return [("hbonds_PVA_frame_0", [(1, 2, 3)]), ("hbonds_PVA_frame_1", [(1, 2, 3)])]

def test_compute_acf_rejects_nonpositive_windowing_parameters() -> None:
    """Invalid windowing must raise ValueError, not low-level runtime errors."""
    base = dict(
        triplets=[(1, 2, 3)],
        dt_ps=0.008,
        sample_time_ps=0.016,
        bond_type="intermittent",
    )
    bad_cases = [
        ("dt_ps", 0.0),
        ("dt_ps", -0.008),
        ("sample_time_ps", 0.0),
        ("sample_time_ps", -1.0),
        ("origin_spacing_ps", 0.0),
        ("origin_spacing_ps", -0.008),
        ("lag_spacing_ps", 0.0),
        ("lag_spacing_ps", -0.008),
        # Positive, but under half a frame, so req_lag_steps rounds to zero.
        ("sample_time_ps", 0.001),
    ]
    for name, value in bad_cases:
        kwargs = {**base, name: value}
        try:
            compute_hbond_acf_from_frames(_toy_frames(), **kwargs)
        except ValueError:
            pass
        except Exception as exc:  # noqa: BLE001 - the point is to reject these
            raise AssertionError(
                f"{name}={value!r} raised {type(exc).__name__}, expected ValueError"
            ) from exc
        else:
            raise AssertionError(f"{name}={value!r} was accepted, expected ValueError")

def test_compute_acf_accepts_time_based_sampling_controls() -> None:
    """Time-based origin and lag spacing are the primary sampling controls."""
    a, b = (1, 2, 3), (4, 5, 6)
    frames = [
        ("hbonds_PVA_frame_0", [a, b]),
        ("hbonds_PVA_frame_1", [a]),
        ("hbonds_PVA_frame_2", [a, b]),
        ("hbonds_PVA_frame_3", [a]),
    ]

    intermittent = compute_hbond_acf_from_frames(
        frames,
        triplets=[a, b],
        dt_ps=1.0,
        sample_time_ps=2.0,
        origin_spacing_ps=1.0,
        lag_spacing_ps=1.0,
        bond_type="intermittent",
    )

    np.testing.assert_allclose(intermittent["time_ps"], [0.0, 1.0, 2.0])
    np.testing.assert_allclose(intermittent["acf"], [1.0, 2.0 / 3.0, 1.0])

def test_compute_acf_defaults_lag_spacing_to_dt_ps() -> None:
    a, b = (1, 2, 3), (4, 5, 6)
    frames = [
        ("hbonds_PVA_frame_0", [a, b]),
        ("hbonds_PVA_frame_1", [a]),
        ("hbonds_PVA_frame_2", [a, b]),
        ("hbonds_PVA_frame_3", [a]),
    ]

    defaulted = compute_hbond_acf_from_frames(
        frames,
        triplets=[a, b],
        dt_ps=1.0,
        sample_time_ps=2.0,
        origin_spacing_ps=1.0,
        bond_type="intermittent",
    )
    explicit = compute_hbond_acf_from_frames(
        frames,
        triplets=[a, b],
        dt_ps=1.0,
        sample_time_ps=2.0,
        origin_spacing_ps=1.0,
        lag_spacing_ps=1.0,
        bond_type="intermittent",
    )

    np.testing.assert_allclose(defaulted["time_ps"], explicit["time_ps"])
    np.testing.assert_allclose(defaulted["acf"], explicit["acf"])

def test_compute_acf_defaults_origin_spacing_to_dt_ps() -> None:
    a, b = (1, 2, 3), (4, 5, 6)
    frames = [
        ("hbonds_PVA_frame_0", [a, b]),
        ("hbonds_PVA_frame_1", [a, b]),
        ("hbonds_PVA_frame_2", [a]),
        ("hbonds_PVA_frame_3", [a, b]),
    ]

    defaulted = compute_hbond_acf_from_frames(
        frames,
        triplets=[a, b],
        dt_ps=1.0,
        sample_time_ps=2.0,
        bond_type="intermittent",
    )
    explicit = compute_hbond_acf_from_frames(
        frames,
        triplets=[a, b],
        dt_ps=1.0,
        sample_time_ps=2.0,
        origin_spacing_ps=1.0,
        bond_type="intermittent",
    )

    np.testing.assert_allclose(defaulted["time_ps"], explicit["time_ps"])
    np.testing.assert_allclose(defaulted["acf"], explicit["acf"])

def test_compute_acf_rejects_lag_window_longer_than_half_trajectory() -> None:
    frames = [
        ("hbonds_PVA_frame_0", [(1, 2, 3)]),
        ("hbonds_PVA_frame_1", [(1, 2, 3)]),
        ("hbonds_PVA_frame_2", [(1, 2, 3)]),
    ]
    try:
        compute_hbond_acf_from_frames(
            frames,
            triplets=[(1, 2, 3)],
            dt_ps=1.0,
            sample_time_ps=2.0,
            bond_type="intermittent",
        )
    except ValueError as exc:
        assert "half the trajectory length" in str(exc)
    else:
        raise AssertionError("expected ValueError when sample_time_ps exceeds N/2")

def test_time_based_sampling_helpers_cover_last_origin_and_last_lag() -> None:
    eligible_origins = np.arange(25, dtype=int)
    starts = _select_time_origins(eligible_origins, dt_ps=0.008, origin_spacing_ps=0.056)
    lag_steps = _select_lag_steps(25, dt_ps=0.008, lag_spacing_ps=0.056)

    np.testing.assert_array_equal(starts, [0, 7, 14, 21, 24])
    np.testing.assert_array_equal(lag_steps, [0, 7, 14, 21, 25])

def test_write_hbond_acf_txt_rejects_length_mismatch(tmp_path: Path) -> None:
    try:
        write_hbond_acf_txt(
            tmp_path / "out.txt",
            np.array([0.0, 1.0]),
            np.array([1.0]),
            title="mismatched",
        )
    except ValueError as exc:
        assert "mismatch" in str(exc).lower()
    else:
        raise AssertionError("expected ValueError when times and values differ in length")


def _universe(bonds=True, dt=1.):
    import MDAnalysis as mda
    from MDAnalysis.coordinates.memory import MemoryReader
    u = mda.Universe.empty(4, trajectory=True)
    u.add_TopologyAttr('names', ['D1', 'H', 'D2', 'A'])
    if bonds:
        u.add_TopologyAttr('bonds', [(0, 1)])
    xyz = np.array([[[0,0,0],[.96,0,0],[-.1,0,0],[2.8,0,0]]]*4)
    u.load_new(xyz, format=MemoryReader, dt=dt)
    return u


def _detect(u, **kwargs):
    return frames_from_universe(u, donors_sel='name D1 D2',
                               hydrogens_sel='name H', acceptors_sel='name A', **kwargs)


def test_topology_pairing_excludes_nearby_unbonded_donor():
    frames, _ = _detect(_universe())
    assert all(triplets == [(1, 2, 4)] for _, triplets in frames)
    frames, _ = frames_from_universe(_universe(), donors_sel='name D1',
                                     hydrogens_sel='name H', acceptors_sel='name A')
    assert frames[0][1] == [(1, 2, 4)]
    with np.testing.assert_raises_regex(ValueError, 'No topology'):
        frames_from_universe(_universe(), donors_sel='name D2',
                             hydrogens_sel='name H', acceptors_sel='name A')


def test_missing_bonds_fail_without_distance_guessing():
    with np.testing.assert_raises_regex(ValueError, 'Topology needs'):
        _detect(_universe(bonds=False))


def test_invalid_timing_requires_explicit_trust():
    with np.testing.assert_raises_regex(ValueError, 'trust_dt_ps'):
        _detect(_universe(dt=0), dt_ps=1)
    _, dt = _detect(_universe(dt=0), dt_ps=1, trust_dt_ps=True)
    assert dt == 1
    for value in [float('nan'), float('inf'), -1., 0.]:
        with np.testing.assert_raises(ValueError):
            _detect(_universe(), dt_ps=value, trust_dt_ps=True)


def test_triplet_export_preserves_empty_frames_and_indices(tmp_path):
    path = tmp_path / 'triplets.tsv.gz'
    write_triplets_tsv(path, [('frame_3', [(1,2,4)]), ('frame_5', [])])
    with gzip.open(path, 'rt') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    assert rows == [dict(frame='3', donor_atom='1', hydrogen_atom='2', acceptor_atom='4'),
                    dict(frame='5', donor_atom='', hydrogen_atom='', acceptor_atom='')]


def test_cli_trajectory_triplets_and_acf(tmp_path):
    u = _universe()
    topology, trajectory = tmp_path/'topology.pdb', tmp_path/'trajectory.dcd'
    u.atoms.write(str(topology))
    import MDAnalysis as mda
    with mda.Writer(str(trajectory), n_atoms=len(u.atoms), dt=1.) as writer:
        for _ in u.trajectory:
            writer.write(u.atoms)
    base = [sys.executable, str(REPO_ROOT/'hbond_acf.py'),
            '--topology', str(topology), '--trajectory', str(trajectory),
            '--donors-sel', 'name D1 D2', '--hydrogens-sel', 'name H',
            '--acceptors-sel', 'name A']
    triplets, acf = tmp_path/'triplets.tsv', tmp_path/'acf.txt'
    proc = subprocess.run(base + ['--triplets-output', str(triplets)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert len(triplets.read_text().splitlines()) == 5
    import json
    for definition, cutoff in [('donor', 30.), ('hydrogen', 150.)]:
        proc = subprocess.run(base + ['--triplets-output', str(triplets),
                                     '--angle-definition', definition], capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        metadata = json.loads(Path(str(triplets) + '.metadata.json').read_text())
        assert metadata['angle_definition'] == definition
        assert metadata['angle_cutoff_deg'] == cutoff
    proc = subprocess.run(base + ['--output', str(acf), '--bond-type', 'intermittent',
                                 '--total-lag-window-ps', '2'], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    np.testing.assert_allclose(np.loadtxt(acf), [[0,1],[1,1],[2,1]])
    import hashlib
    for output in [acf]:
        meta=json.loads(Path(str(output)+'.metadata.json').read_text())
        assert meta['package_version']
        assert meta['input_sha256'][str(topology)] == hashlib.sha256(topology.read_bytes()).hexdigest()
        assert meta['input_sha256'][str(trajectory)] == hashlib.sha256(trajectory.read_bytes()).hexdigest()
        assert meta['uncertainty'].startswith('not estimated')
    for flag in ['--hbond-index', '--compare-hbond-index', '--comparison-output', '--occupancy-baseline-output', '--triplet-occupancy-output']:
        proc = subprocess.run(base + ['--triplets-output', str(triplets), flag, 'unused.ndx'],
                              capture_output=True, text=True)
        assert proc.returncode != 0 and 'unrecognized arguments' in proc.stderr
    proc = subprocess.run(base + ['--output', str(acf), '--bond-type', 'intermittent',
                                 '--total-lag-window-ps', 'inf'], capture_output=True, text=True)
    assert proc.returncode != 0 and 'Traceback' not in proc.stderr


def test_continuous_invariants():
    a, b = (1,2,3), (4,5,6)
    frames = [(f'frame_{i}', [a] + ([b] if i % 3 else [])) for i in range(12)]
    kwargs = dict(triplets=[a,b], dt_ps=1, sample_time_ps=6)
    intermittent = compute_hbond_acf_from_frames(frames, **kwargs)['acf']
    continuous = compute_hbond_acf_from_frames(frames, bond_type='continuous', **kwargs)['acf']
    assert continuous[0] == intermittent[0] == 1
    assert np.all(continuous <= intermittent)
    assert np.all(np.diff(continuous) <= 0)

def test_xtc_timestamp_rounding_and_nonuniform_grid(tmp_path):
    import MDAnalysis as mda
    u = _universe()
    for name, times in [('rounded', [1000 + .1*i for i in range(4)]),
                        ('nonuniform', [0., .1, .3, .4])]:
        path = tmp_path / (name + '.xtc')
        with mda.Writer(str(path), n_atoms=len(u.atoms)) as writer:
            for ts, time in zip(u.trajectory, times):
                ts.time = time
                writer.write(u.atoms)
        loaded = mda.Universe(u._topology, str(path))
        if name == 'rounded':
            frames, dt = _detect(loaded, dt_ps=.1)
            assert len(frames) == 4
            assert np.isclose(dt, .1, atol=1e-5)
        else:
            with np.testing.assert_raises_regex(ValueError, 'nonuniform'):
                _detect(loaded, dt_ps=.1)


def test_angle_definition_selects_vertex_and_defaults():
    from MDAnalysis.coordinates.memory import MemoryReader
    u = _universe()
    angle = np.deg2rad(25.)
    xyz = np.array([[[9,0,0], [9.96,0,0], [5,5,5],
                     [(9 + 2.8*np.cos(angle)) % 10, 2.8*np.sin(angle), 0]]]*4)
    u.load_new(xyz, format=MemoryReader, dt=1,
               dimensions=np.array([[10,10,10,90,90,90]]*4))
    native, _ = _detect(u)
    donor, _ = _detect(u, angle_definition='donor')
    assert all(not events for _,events in native)
    assert all(events == [(1,2,4)] for _,events in donor)
    strict, _ = _detect(u, angle_definition='donor', angle_cutoff_deg=20)
    assert all(not events for _,events in strict)
    loose, _ = _detect(u, angle_definition='hydrogen', angle_cutoff_deg=130)
    assert all(events == [(1,2,4)] for _,events in loose)
    with np.testing.assert_raises_regex(ValueError, 'only for hydrogen'):
        _detect(u, angle_definition='donor', d_h_a_angle_cutoff=150)
    with np.testing.assert_raises_regex(ValueError, 'angle_definition'):
        _detect(u, angle_definition='invalid')
    with np.testing.assert_raises(ValueError):
        _detect(u, angle_definition='donor', angle_cutoff_deg=181)


def test_continuous_lifetime_matches_with_constant_origin_counts() -> None:
    from validation.validate_lifetime import toy_check
    toy_check()


def test_continuous_lifetime_matches_after_origin_weighting() -> None:
    from validation.validate_lifetime import compare, HydrogenBondAnalysis, Results
    hba = object.__new__(HydrogenBondAnalysis)
    hba.frames = np.arange(12)
    hba.step = 1
    hba.results = Results()
    rows = []
    for frame in hba.frames:
        rows.append([frame, 0, 1, 2, 3., 180.])
        if frame < 6:
            rows.append([frame, 3, 4, 5, 3., 180.])
        if frame % 3 == 0:
            rows.append([frame, 6, 7, 8, 3., 180.])
    hba.results.hbonds = np.asarray(rows)
    # Also exercise sparse origins and the application's appended final origin.
    compare(hba, 1., 4, origin_step=2)
    data = compare(hba, 1., 4)
    assert np.max(np.abs(data[:, 1] - data[:, 2])) > 1e-4
    np.testing.assert_allclose(data[:, 1], data[:, 3], rtol=0, atol=1e-12)


def test_endpoint_intermittent_is_not_gap_tolerant_survival() -> None:
    from MDAnalysis.lib.correlations import autocorrelation, correct_intermittency
    bond = (1, 2, 3)
    present = [True, False, False, True, False, True]
    frames = [(f"frame_{i}", [bond] if state else []) for i, state in enumerate(present)]
    endpoint = compute_hbond_acf_from_frames(frames, triplets=[bond], dt_ps=1.,
        sample_time_ps=3., bond_type="intermittent")
    continuous = compute_hbond_acf_from_frames(frames, triplets=[bond], dt_ps=1.,
        sample_time_ps=3., bond_type="continuous")
    assert endpoint["acf"][-1] == 1.
    assert continuous["acf"][-1] == 0.
    sets = [{bond} if state else set() for state in present]
    for gap, expected in [(1, 0.), (2, 1.)]:
        filled = correct_intermittency(sets, intermittency=gap)
        _, survival, _ = autocorrelation(filled, tau_max=3, window_step=len(sets))
        assert survival[-1] == expected


def _run_standalone() -> int:
    """Minimal runner so the suite works without pytest installed."""
    import inspect
    import tempfile

    tests = [
        (name, fn)
        for name, fn in sorted(globals().items())
        if name.startswith("test_") and callable(fn)
    ]

    failures = skipped = 0
    for name, fn in tests:
        with tempfile.TemporaryDirectory() as tmp:
            try:
                if "tmp_path" in inspect.signature(fn).parameters:
                    fn(Path(tmp))
                else:
                    fn()
            except Exception as exc:  # noqa: BLE001 - report and keep going
                if isinstance(exc, unittest.SkipTest):
                    skipped += 1
                    print(f"SKIP {name}: {exc}")
                else:
                    failures += 1
                    print(f"FAIL {name}: {type(exc).__name__}: {exc}")
            else:
                print(f"ok   {name}")

    print(f"\n{len(tests) - failures - skipped} passed, {skipped} skipped, {failures} failed")
    return 1 if failures else 0

if __name__ == '__main__':
    raise SystemExit(_run_standalone())
