"""Detect hydrogen-bond triplets from MDAnalysis topology and trajectory files."""
from __future__ import annotations

from pathlib import Path

import numpy as np



def frames_from_hbond_rows(rows, frame_indices):
    """Convert MDAnalysis HBA rows to local frames and 1-based atom triplets."""
    frame_indices = list(frame_indices)
    local_index = {frame: index for index, frame in enumerate(frame_indices)}
    if len(local_index) != len(frame_indices):
        raise ValueError("Selected trajectory frame indices must be unique")
    triplets_by_frame = [set() for _ in frame_indices]

    rows = np.asarray(rows)
    if rows.size:
        if rows.ndim != 2 or rows.shape[1] < 4:
            raise ValueError("Expected MDAnalysis H-bond rows with frame, donor, H, acceptor")
        for row in rows:
            frame = int(row[0])
            if frame not in local_index:
                raise ValueError(f"MDAnalysis returned an unselected frame {frame}")
            triplets_by_frame[local_index[frame]].add(
                tuple(int(atom_index) + 1 for atom_index in row[1:4])
            )

    return [
        (f"frame_{frame_number}", sorted(triplets))
        for frame_number, triplets in zip(frame_indices, triplets_by_frame)
    ]


def resolve_angle_cutoff(angle_definition, angle_cutoff_deg=None):
    """Resolve the angle vertex and its convention-specific default cutoff."""
    if angle_definition not in {'hydrogen', 'donor'}:
        raise ValueError("angle_definition must be 'hydrogen' or 'donor'")
    cutoff = (150.0 if angle_definition == 'hydrogen' else 30.0) if angle_cutoff_deg is None else angle_cutoff_deg
    if not np.isfinite(cutoff) or not 0 < cutoff <= 180:
        raise ValueError('angle cutoff must be finite and in (0, 180]')
    return float(cutoff)


def frames_from_universe(
    universe,
    *,
    donors_sel: str,
    hydrogens_sel: str,
    acceptors_sel: str,
    d_a_cutoff: float = 3.5,
    d_h_a_angle_cutoff: float | None = None,
    angle_definition: str = 'hydrogen',
    angle_cutoff_deg: float | None = None,
    start: int = 0,
    stop: int | None = None,
    step: int = 1,
    dt_ps: float | None = None,
    trust_dt_ps: bool = False,
):
    """Run MDAnalysis H-bond geometry analysis and return ``(frames, dt_ps)``.

    Atom selections are explicit. Donor--hydrogen pairing is obtained from the
    topology bonds used by MDAnalysis HydrogenBondAnalysis. ``stop`` follows
    normal Python slicing semantics and is exclusive; ``step`` subsamples the
    trajectory before constructing the ACF frame series.

    ``angle_definition='hydrogen'`` uses D-H-A > cutoff (default 150 degrees).
    ``angle_definition='donor'`` uses A-D-H <= cutoff (default 30 degrees).
    Both use MDAnalysis periodic distance/angle routines. The legacy
    ``d_h_a_angle_cutoff`` keyword applies only to hydrogen-centered angles.
    """
    from MDAnalysis.analysis.hydrogenbonds import HydrogenBondAnalysis

    # Preserve the original Python keyword, whose name specifically means D-H-A.
    if d_h_a_angle_cutoff is not None:
        if angle_definition != 'hydrogen' or angle_cutoff_deg is not None:
            raise ValueError('d_h_a_angle_cutoff is only for hydrogen angles; use angle_cutoff_deg')
        angle_cutoff_deg = d_h_a_angle_cutoff
    cutoff = resolve_angle_cutoff(angle_definition, angle_cutoff_deg)
    if dt_ps is not None and (not np.isfinite(dt_ps) or dt_ps <= 0):
        raise ValueError('dt_ps must be finite and positive')
    if trust_dt_ps and dt_ps is None:
        raise ValueError('trust_dt_ps requires dt_ps')
    n_frames = len(universe.trajectory)
    if (not donors_sel or not hydrogens_sel or not acceptors_sel
            or not np.isfinite(d_a_cutoff) or d_a_cutoff <= 0
            or start < 0 or step < 1 or start >= n_frames):
        raise ValueError("Invalid selections, H-bond cutoffs, or trajectory frame range")
    stop = n_frames if stop is None else stop
    if stop <= start or stop > n_frames:
        raise ValueError("stop must be greater than start and no greater than trajectory length")
    selected_frames = list(range(start, stop, step))
    if len(selected_frames) < 2:
        raise ValueError("At least two selected trajectory frames are required")

    times = np.asarray([universe.trajectory[index].time for index in selected_frames], dtype=float)
    intervals = np.diff(times)
    inferred_dt = float((times[-1] - times[0]) / (len(times) - 1))
    # XTC timestamps are float32: adjacent differences vary at long times.
    # Check the whole regular grid within its timestamp precision instead.
    time_atol = max(1e-8, float(np.max(np.abs(times))) * np.finfo(np.float32).eps)
    expected_times = times[0] + np.arange(len(times)) * inferred_dt
    valid_times = (np.isfinite(times).all() and np.all(intervals > 0)
                   and np.allclose(times, expected_times, rtol=0, atol=time_atol))
    if valid_times:
        dt_atol = max(1e-8, 2 * time_atol / (len(times) - 1))
        if dt_ps is not None and not np.isclose(dt_ps, inferred_dt, rtol=1e-5, atol=dt_atol):
            if not trust_dt_ps:
                raise ValueError(
                    f"Explicit dt_ps ({dt_ps:g}) conflicts with trajectory spacing "
                    f"({inferred_dt:g} ps); set trust_dt_ps=True only if the file timing is unreliable"
                )
        effective_dt = float(dt_ps) if trust_dt_ps and dt_ps is not None else inferred_dt
    elif trust_dt_ps and dt_ps is not None:
        effective_dt = float(dt_ps)
    else:
        raise ValueError('Trajectory timing is unavailable or nonuniform; supply dt_ps and trust_dt_ps=True')

    donor_indices = set(universe.select_atoms(donors_sel).indices)
    hydrogens = universe.select_atoms(hydrogens_sel)
    acceptors = universe.select_atoms(acceptors_sel)
    if not donor_indices or not len(hydrogens) or not len(acceptors):
        raise ValueError('Donor, hydrogen, and acceptor selections must be nonempty')
    pairs = []
    from MDAnalysis.exceptions import NoDataError
    for hydrogen in hydrogens:
        try:
            neighbors = hydrogen.bonded_atoms
        except NoDataError as exc:
            raise ValueError('Topology needs donor-hydrogen bonds; provide a topology with explicit connectivity') from exc
        if len(neighbors) != 1:
            raise ValueError(f'Hydrogen {hydrogen.index + 1} must have exactly one topology bond')
        if neighbors[0].index in donor_indices:
            pairs.append((neighbors[0].index, hydrogen.index))
    if not pairs:
        raise ValueError('No topology donor-hydrogen bonds match the selections')
    pairs = np.asarray(pairs, dtype=int)

    class TopologyHydrogenBondAnalysis(HydrogenBondAnalysis):
        def _get_dh_pairs(self):
            return universe.atoms[pairs[:, 0]], universe.atoms[pairs[:, 1]]

        def _single_frame(self):
            if angle_definition == 'hydrogen':
                return super()._single_frame()
            # GROMACS-style A-D-H geometry, evaluated with MDAnalysis PBC routines.
            from MDAnalysis.lib.distances import capped_distance, calc_angles
            indices, distances = capped_distance(
                self._donors.positions, self._acceptors.positions,
                max_cutoff=self.d_a_cutoff, min_cutoff=1.0,
                box=self._ts.dimensions, return_distances=True,
            )
            donors = self._donors[indices[:, 0]]
            hydrogens = self._hydrogens[indices[:, 0]]
            acceptors = self._acceptors[indices[:, 1]]
            angles = np.rad2deg(calc_angles(
                acceptors.positions, donors.positions, hydrogens.positions,
                box=self._ts.dimensions,
            ))
            keep = angles <= cutoff
            columns = [np.full(int(keep.sum()), self._ts.frame, dtype=int),
                       donors.indices[keep], hydrogens.indices[keep],
                       acceptors.indices[keep], distances[keep], angles[keep]]
            for result, values in zip(self.results.hbonds, columns):
                result.extend(values)

    analysis = TopologyHydrogenBondAnalysis(
        universe, donors_sel=donors_sel, hydrogens_sel=hydrogens_sel,
        acceptors_sel=acceptors_sel, d_a_cutoff=d_a_cutoff,
        d_h_a_angle_cutoff=cutoff, update_selections=False,
    ).run(start=start, stop=stop, step=step, verbose=False)
    frames = frames_from_hbond_rows(analysis.results.hbonds, selected_frames)
    return frames, effective_dt


def read_mdanalysis_frames(
    topology: str | Path,
    trajectory: str | Path,
    **kwargs,
):
    """Load topology and trajectory files and return MDAnalysis H-bond frames."""
    import MDAnalysis as mda

    # .top is ambiguous: MDAnalysis otherwise treats it as AMBER topology.
    options = {"topology_format": "ITP"} if Path(topology).suffix.lower() in {".top", ".itp"} else {}
    universe = mda.Universe(str(topology), str(trajectory), **options)
    return frames_from_universe(universe, **kwargs)


def write_triplets_tsv(path, frames):
    """Export 0-based original frame numbers and 1-based atom indices.

    Empty frames have a row with empty atom columns. A .gz suffix enables gzip.
    """
    import csv
    import gzip
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'wt', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['frame', 'donor_atom', 'hydrogen_atom', 'acceptor_atom'])
        for label, triplets in frames:
            frame = int(label.removeprefix('frame_'))
            if not triplets:
                writer.writerow([frame, '', '', ''])
            else:
                writer.writerows((frame, *triplet) for triplet in sorted(set(triplets)))
