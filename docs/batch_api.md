# PRISM Headless Batch API (Python SDK)

Compute n-mode spectra and IRVB radiation without the GUI, cached as one `.npz` per shot
(same layout as the GUI's saved NPZ). Runs on nkstar / ukstar, inside the KSTAR network.

## Quick start

```python
# n-mode (toroidal mode-number) spectrum
from batch import NModeJobSpec, run
spec = NModeJobSpec(shot=40848, tmin=2.0, tmax=8.0, fmin=0, fmax=100)
result, status = run(spec)                 # status: "computed" | "cached"
result.frequency, result.mode_spectrum, result.amplitude_max, result.amplitude_sum

# IRVB 2D radiation + regional Prad
from batch import IRVBJobSpec, run
spec = IRVBJobSpec(shot=40085, efit_tree="efit01", psi_boundaries=(0.7, 1.0))
result, status = run(spec)
result.prad_2d      # (n_frames, nZ, nR) radiated power density [MW/m^3]
result.psi_n        # (n_frames, nZ, nR) psi_N on the IRVB grid — mask any region
result.region_prad  # (n_regions, n_frames) per-region Prad [MW]

# Many shots (either spec type); one failure never stops the batch
from batch import run_many
specs = [IRVBJobSpec(shot=s) for s in (40085, 40090, 40095)]
outcomes = run_many(specs, progress=lambda o: print(o.status, o.spec.shot))
```

## Running a script

Use the **`prism python`** helper: it runs PRISM's bundled Python (scipy / MDSplus / h5py)
with `batch` on the path, so no install path or environment setup is needed.

```bash
prism python my_analysis.py
prism python -c "import batch; help(batch)"
```

### Importing `batch` from your own Python session

`batch` is not on `sys.path`, so add the PRISM install directory yourself and run under
PRISM's bundled interpreter (`<PRISM>/vendor/cpython-3.8/bin/python3.8`), which has the
dependencies (scipy, MDSplus, h5py) — a bare system Python usually lacks MDSplus:

```python
import sys
sys.path.insert(0, "/home/users/jklee/PRISM")      # nkstar
# sys.path.insert(0, "/UKSTAR_HOME/jklee/PRISM")    # ukstar
from batch import IRVBJobSpec, run
```

## Results and caching

`run()` returns the result as a variable (`result, status = run(spec)`). The `.npz` under
`~/prism_results/<subsystem>/` is only a cache: override the location with
`$PRISM_ARCHIVE_ROOT` or the `archive_root=` argument, and pass `overwrite=True` to recompute.

To compute **in memory only, with no file written**, call the compute function directly:

```python
from batch.compute import compute_irvb, compute_nmode
result = compute_irvb(IRVBJobSpec(shot=40085))   # returns the result, writes nothing
```

`print(result)` lists every field with its shape and units.

## Examples

Runnable, self-documenting examples live in [`examples/`](../examples/)
(`batch_nmode.py`, `batch_irvb.py`). Run **`prism examples`** to list them as
ready-to-run `prism python <path>` commands.

## Command line

`prism nmode [args]` and `prism irvb [args]` run the same computations from the shell
(see `prism nmode -h` / `prism irvb -h`).
