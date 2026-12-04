#!/usr/bin/env python3
"""Hydrogen-bond triplets and existence ACFs from MDAnalysis trajectories."""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np


def union_hbond_triplets(
    frames: list[tuple[str, list[tuple[int, int, int]]]],
) -> list[tuple[int, int, int]]:
    """Return the sorted union of all donor-hydrogen-acceptor triplets across frames.

    Frame-resolved hydrogen-bond output only lists triplets bonded in a
    given frame, and this set changes frame to frame. An intermittent-ACF
    analysis needs one fixed candidate pool of triplets to track presence/absence
    of over the whole window, so this returns every triplet observed as bonded in
    at least one frame.
    """
    seen: set[tuple[int, int, int]] = set()
    for _label, triplets in frames:
        seen.update(triplets)
    return sorted(seen)


def _select_time_origins(
    eligible_origins: np.ndarray,
    *,
    dt_ps: float,
    origin_spacing_ps: float,
) -> np.ndarray:
    """Return frame indices to use as time origins.

    ``origin_spacing_ps`` is rounded to the nearest whole frame and clamped to
    a minimum of one frame. The final eligible origin is appended if needed so
    the full valid-origin range is covered.
    """
    if not np.isfinite(origin_spacing_ps) or origin_spacing_ps <= 0:
        raise ValueError(
            f"origin_spacing_ps must be positive, got {origin_spacing_ps!r}."
        )
    spacing_frames = max(1, int(round(origin_spacing_ps / dt_ps)))
    starts = eligible_origins[::spacing_frames]
    if starts.size == 0:
        starts = np.array([int(eligible_origins[0])], dtype=int)
    elif starts[-1] != eligible_origins[-1]:
        starts = np.concatenate([starts, eligible_origins[-1:]])
    return starts


def _select_lag_steps(
    req_lag_steps: int,
    *,
    dt_ps: float,
    lag_spacing_ps: float,
) -> np.ndarray:
    """Return lag steps in frames to sample within each run.

    ``lag_spacing_ps`` is rounded to the nearest whole frame and clamped to a
    minimum of one frame. The final requested lag step is appended if needed
    so the requested lag window is covered to its endpoint.
    """
    if not np.isfinite(lag_spacing_ps) or lag_spacing_ps <= 0:
        raise ValueError(f"lag_spacing_ps must be positive, got {lag_spacing_ps!r}.")
    spacing_frames = max(1, int(round(lag_spacing_ps / dt_ps)))
    lag_steps = np.arange(0, req_lag_steps + 1, spacing_frames, dtype=int)
    if lag_steps.size == 0:
        lag_steps = np.array([0], dtype=int)
    elif lag_steps[-1] != req_lag_steps:
        lag_steps = np.concatenate([lag_steps, np.array([req_lag_steps], dtype=int)])
    return lag_steps


def compute_hbond_acf_from_frames(
    frames: list[tuple[str, list[tuple[int, int, int]]]],
    *,
    triplets: list[tuple[int, int, int]],
    dt_ps: float,
    sample_time_ps: float,
    origin_spacing_ps: float | None = None,
    lag_spacing_ps: float | None = None,
    bond_type: str = "intermittent",
) -> dict[str, np.ndarray]:
    """Compute the H-bond existence ACF from frame-resolved triplet records.

    A triplet is bonded at a frame if and only if it appears in that frame's
    input record from MDAnalysis geometry analysis; this function does not
    alter the source's bond decisions. The candidate pool is typically the output of
    :func:`union_hbond_triplets` over the same frames.

    ``bond_type`` selects the Luzar-Chandler convention: ``"intermittent"``
    (a triplet counts as present at a lag if it is bonded at that later frame,
    regardless of intervening breaks) or ``"continuous"`` (a triplet only
    counts as present if it has remained bonded at every frame from the time
    origin up to that lag).

    ``req_lag_steps = round(sample_time_ps / dt_ps)`` sets the maximum lag in
    frame steps, inclusive of the requested endpoint. Using a
    fixed-origin-range estimator, this
    implementation requires ``2 * req_lag_steps <= N`` so all reported lag
    points are averaged over the same origin range with equal statistical
    weight.

    Time origins are sampled approximately every ``origin_spacing_ps`` ps and
    lag points are sampled approximately every ``lag_spacing_ps`` ps. Both are
    rounded to the nearest whole frame, with a minimum of one frame. If either
    is omitted, it defaults to ``dt_ps`` so every eligible origin and lag
    is used by default.

    Returns a dict with keys ``time_ps`` and ``acf`` (both 1-D arrays).
    """
    if not triplets:
        raise ValueError("No hydrogen-bond triplets supplied for the ACF.")
    if bond_type not in ("intermittent", "continuous"):
        raise ValueError(f"bond_type must be 'intermittent' or 'continuous', got {bond_type!r}")
    if not frames:
        raise ValueError("No frames supplied for the ACF.")
    if not np.isfinite(dt_ps) or dt_ps <= 0:
        raise ValueError(f"dt_ps must be positive, got {dt_ps!r}.")
    if not np.isfinite(sample_time_ps) or sample_time_ps <= 0:
        raise ValueError(f"sample_time_ps must be positive, got {sample_time_ps!r}.")
    if origin_spacing_ps is None:
        origin_spacing_ps = dt_ps
    if not np.isfinite(origin_spacing_ps) or origin_spacing_ps <= 0:
        raise ValueError(
            f"origin_spacing_ps must be positive, got {origin_spacing_ps!r}."
        )
    if lag_spacing_ps is None:
        lag_spacing_ps = dt_ps
    if not np.isfinite(lag_spacing_ps) or lag_spacing_ps <= 0:
        raise ValueError(f"lag_spacing_ps must be positive, got {lag_spacing_ps!r}.")

    # A sample_time_ps shorter than half a frame rounds req_lag_steps to zero,
    # which would otherwise index past the end of the window further down.
    if int(round(sample_time_ps / dt_ps)) < 1:
        raise ValueError(
            f"sample_time_ps ({sample_time_ps} ps) is shorter than one frame "
            f"at dt_ps={dt_ps} ps, so no lag window can be sampled. Use a "
            f"sample_time_ps of at least {dt_ps} ps."
        )

    triplet_index = {triplet: index for index, triplet in enumerate(triplets)}
    n_frames = len(frames)
    n_triplets = len(triplets)

    bonded = np.zeros((n_frames, n_triplets), dtype=bool)
    for frame_index, (_label, frame_triplets) in enumerate(frames):
        for triplet in frame_triplets:
            column = triplet_index.get(triplet)
            if column is not None:
                bonded[frame_index, column] = True

    req_lag_steps = int(round(sample_time_ps / dt_ps))
    if 2 * req_lag_steps > n_frames:
        total_trajectory_ps = (n_frames - 1) * dt_ps
        max_equal_accuracy_ps = (n_frames // 2) * dt_ps
        raise ValueError(
            "The fixed-origin-range estimator requires the total lag "
            "window to be no more than half the trajectory length. "
            f"Got sample_time_ps={sample_time_ps} ps for an approximately "
            f"{total_trajectory_ps:.8g} ps elapsed trajectory; use at most "
            f"{max_equal_accuracy_ps:.8g} ps."
        )
    max_start = n_frames - req_lag_steps - 1
    if max_start < 0:
        max_start = 0

    eligible_origins = np.arange(max_start + 1, dtype=int)
    if eligible_origins.size == 0:
        eligible_origins = np.array([0], dtype=int)

    starts = _select_time_origins(
        eligible_origins, dt_ps=dt_ps, origin_spacing_ps=origin_spacing_ps
    )
    stops = starts + req_lag_steps + 1

    lag_steps = _select_lag_steps(
        req_lag_steps, dt_ps=dt_ps, lag_spacing_ps=lag_spacing_ps
    )
    sums = np.zeros(len(lag_steps), dtype=float)
    counts = np.zeros(len(lag_steps), dtype=float)

    for start, stop in zip(starts, stops):
        origin_bonded = bonded[start, :]
        if not origin_bonded.any():
            continue
        if bond_type == "continuous":
            # Continuity is reset at each time origin: a triplet counts as
            # present at this origin's lag only if it has remained bonded at
            # every frame from `start` up to that lag, not from frame 0.
            window_presence = np.cumprod(
                bonded[start:stop, origin_bonded], axis=0, dtype=bool
            )
        else:
            window_presence = bonded[start:stop, origin_bonded]
        for lag_index, lag_step in enumerate(lag_steps):
            values = window_presence[lag_step, :]
            sums[lag_index] += values.sum()
            counts[lag_index] += values.size

    if not np.any(counts):
        raise ValueError(
            "No eligible time origins contain a bonded triplet; cannot calculate the ACF."
        )

    with np.errstate(invalid="ignore"):
        acf = np.where(counts > 0, sums / counts, np.nan)
    time_ps = lag_steps.astype(float) * dt_ps

    valid = ~np.isnan(acf)
    return {"time_ps": time_ps[valid], "acf": acf[valid]}


def write_hbond_acf_txt(
    output_file: str | Path,
    time_ps: np.ndarray,
    acf: np.ndarray,
    *,
    title: str,
) -> None:
    """Write a plain two-column text table of lag time vs ACF value."""
    if len(time_ps) != len(acf):
        raise ValueError(
            f"Time/ACF length mismatch when writing '{output_file}': "
            f"{len(time_ps)} times vs {len(acf)} values."
        )
    lines = [
        f"# {title}",
        "# lag_time_ps acf",
    ]
    lines.extend(f"{t:.8e} {a:.8e}" for t, a in zip(time_ps, acf))
    Path(output_file).parent.mkdir(parents=True, exist_ok=True)
    Path(output_file).write_text("\n".join(lines) + "\n")


def _positive_float(value: str) -> float:
    parsed = float(value)
    if not np.isfinite(parsed) or parsed <= 0:
        raise argparse.ArgumentTypeError("must be a finite positive number")
    return parsed


def _build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--topology', required=True)
    parser.add_argument('--trajectory', required=True)
    parser.add_argument('--donors-sel', required=True)
    parser.add_argument('--hydrogens-sel', required=True)
    parser.add_argument('--acceptors-sel', required=True)
    parser.add_argument('--distance-cutoff-a', type=_positive_float, default=3.5)
    parser.add_argument('--angle-definition', choices=['hydrogen', 'donor'], default='hydrogen',
                        help='Angle vertex: hydrogen (D-H-A > cutoff) or donor (A-D-H <= cutoff).')
    parser.add_argument('--angle-cutoff-deg', type=_positive_float,
                        help='Angle cutoff; default 150 for hydrogen, 30 for donor.')
    parser.add_argument('--start-frame', type=int, default=0)
    parser.add_argument('--stop-frame', type=int)
    parser.add_argument('--frame-step', type=int, default=1)
    parser.add_argument('--dt-ps', type=_positive_float,
                        help='Selected frame spacing; inferred from trajectory if omitted.')
    parser.add_argument('--trust-dt-ps', action='store_true')
    parser.add_argument('--triplets-output', help='Triplet TSV, optionally ending in .gz.')
    parser.add_argument('--output', help='ACF text output.')
    parser.add_argument('--bond-type', choices=['continuous', 'intermittent'])
    parser.add_argument('--total-lag-window-ps', dest='sample_time_ps', type=_positive_float)
    parser.add_argument('--origin-spacing-ps', type=_positive_float)
    parser.add_argument('--lag-spacing-ps', type=_positive_float)
    return parser


def main():
    from hbond_acf_mdanalysis import read_mdanalysis_frames, write_triplets_tsv, resolve_angle_cutoff
    parser = _build_parser()
    args = parser.parse_args()
    if not args.output and not args.triplets_output:
        parser.error('provide --output and/or --triplets-output')
    if args.output and (args.bond_type is None or args.sample_time_ps is None):
        parser.error('--output requires --bond-type and --total-lag-window-ps')
    if args.trust_dt_ps and args.dt_ps is None:
        parser.error('--trust-dt-ps requires --dt-ps')
    outputs = [args.output, args.triplets_output]
    metadata_paths = [str(path) + '.metadata.json' for path in outputs if path]
    paths = [Path(path).resolve() for path in outputs + metadata_paths if path]
    if len(set(paths)) != len(paths) or any(
        p in {Path(args.topology).resolve(), Path(args.trajectory).resolve()} for p in paths
    ):
        parser.error('output paths must be distinct and must not overwrite inputs')
    try:
        angle_cutoff = resolve_angle_cutoff(args.angle_definition, args.angle_cutoff_deg)
        frames, dt = read_mdanalysis_frames(
            args.topology, args.trajectory, donors_sel=args.donors_sel,
            hydrogens_sel=args.hydrogens_sel, acceptors_sel=args.acceptors_sel,
            d_a_cutoff=args.distance_cutoff_a, angle_definition=args.angle_definition,
            angle_cutoff_deg=angle_cutoff,
            start=args.start_frame, stop=args.stop_frame, step=args.frame_step,
            dt_ps=args.dt_ps, trust_dt_ps=args.trust_dt_ps,
        )
        if args.output:
            triplets = union_hbond_triplets(frames)
            result = compute_hbond_acf_from_frames(
                frames, triplets=triplets, dt_ps=dt, sample_time_ps=args.sample_time_ps,
                origin_spacing_ps=args.origin_spacing_ps, lag_spacing_ps=args.lag_spacing_ps,
                bond_type=args.bond_type,
            )
            write_hbond_acf_txt(args.output, result['time_ps'], result['acf'],
                                title=(f'hydrogen-bond {args.bond_type} existence ACF; '
                                       f'angle_definition={args.angle_definition}; '
                                       f'angle_cutoff_deg={angle_cutoff:g}; '
                                       f'distance_cutoff_a={args.distance_cutoff_a:g}'))
        if args.triplets_output:
            write_triplets_tsv(args.triplets_output, frames)
        import json
        import MDAnalysis as mda
        import hashlib
        from importlib.metadata import version, PackageNotFoundError
        try:
            package_version = version('hbond-acf')
        except PackageNotFoundError:
            package_version = '0.5.0 (source checkout)'
        def sha256_file(path):
            digest = hashlib.sha256()
            with Path(path).open('rb') as handle:
                for block in iter(lambda: handle.read(1024*1024), b''):
                    digest.update(block)
            return digest.hexdigest()
        metadata = dict(
            package_version=package_version,
            input_sha256={str(path): sha256_file(path) for path in [args.topology,args.trajectory]},
            implementation_sha256={name: sha256_file(Path(__file__).with_name(name))
                                   for name in ['hbond_acf.py','hbond_acf_mdanalysis.py']},
            uncertainty='not estimated by this CLI; temporal dependence requires separate assessment',
            topology=str(Path(args.topology).resolve()), trajectory=str(Path(args.trajectory).resolve()),
            mdanalysis_version=mda.__version__, angle_definition=args.angle_definition,
            angle_cutoff_deg=angle_cutoff,
            angle_criterion='D-H-A > cutoff' if args.angle_definition == 'hydrogen' else 'A-D-H <= cutoff',
            distance_cutoff_angstrom=args.distance_cutoff_a, dt_ps=dt,
            donors_sel=args.donors_sel, hydrogens_sel=args.hydrogens_sel, acceptors_sel=args.acceptors_sel,
            start_frame=args.start_frame, stop_frame=args.stop_frame, frame_step=args.frame_step,
            analyzed_frames=len(frames), atom_index_base=1, frame_index_base=0,
            bond_type=args.bond_type, lag_window_ps=args.sample_time_ps,
            origin_spacing_ps=args.origin_spacing_ps, lag_spacing_ps=args.lag_spacing_ps,
        )
        for path in metadata_paths:
            Path(path).write_text(json.dumps(metadata, indent=2) + '\n')
    except (ImportError, OSError, ValueError) as exc:
        raise SystemExit(f'error: {exc}') from exc


if __name__ == '__main__':
    main()
