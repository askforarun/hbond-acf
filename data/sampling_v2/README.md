# Figure source tables

These small CSV and JSON files contain the version-2 ACF curves, native sampling metadata and fresh-process memory measurements. They are the inputs to `python analysis/sampling_v2/plot.py`; no trajectory is needed to redraw the figures. `SHA256.json` records each numerical file.

The resolution experiments use the first nominal 30 ps of the local water and cellulose records. The memory experiment makes the full 300 ps records available but requests only three short native continuous-survival passes. All coordinates are loaded only in the `memory` storage mode.

`memory/coordinate_storage_estimate.json` is an explicitly labelled estimate for 350,000 atoms, not a measurement.

These tables permit figure reproduction and numerical checks, not an independent rerun of contact detection. Recalculating the molecular ACFs requires the [fine-grid coordinates](https://github.com/askforarun/hbond-acf/releases/tag/fine-grid-data-v1).
