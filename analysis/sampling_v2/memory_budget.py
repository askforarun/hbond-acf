"""Estimate dense Boolean history payloads without allocating the arrays.

These are array sizes, not predictions of peak process memory. Parsed events,
Python objects, topology, coordinates and temporary arrays require extra RAM.
"""
import argparse
import json


def estimate(frames, triplets, origin_bonds, lag_steps):
    if frames < 3 or triplets < 1 or not 1 <= origin_bonds <= triplets:
        raise ValueError('Require at least 3 frames and 1 <= origin bonds <= triplets')
    half_limit = (frames-1)//2
    if not 1 <= lag_steps <= half_limit:
        raise ValueError(f'Tutorial half-lag rule allows 1..{half_limit} lag steps')
    history = frames*triplets  # NumPy bool: one byte per element in this representation.
    window = (lag_steps+1)*origin_bonds
    return dict(frames=frames, distinct_triplets=triplets, origin_bonds=origin_bonds,
                maximum_lag_steps=lag_steps, half_lag_limit_steps=half_limit,
                dense_history_payload_bytes=history, dense_history_payload_GiB=history/2**30,
                single_origin_window_payload_bytes=window,
                single_origin_window_payload_GiB=window/2**30,
                note='Array payloads only. '
                     'Copies and continuous cumulative products can add window-sized arrays; '
                     'parsed events and other process memory are excluded. Profile actual peak RSS.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frames', type=int, required=True)
    parser.add_argument('--triplets', type=int, required=True)
    parser.add_argument('--origin-bonds', type=int, required=True)
    parser.add_argument('--lag-steps', type=int, help='Defaults to floor((frames-1)/2)')
    args = parser.parse_args()
    lag = args.lag_steps if args.lag_steps is not None else (args.frames-1)//2
    try:
        report = estimate(args.frames,args.triplets,args.origin_bonds,lag)
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps(report,indent=2))


if __name__ == '__main__':main()
