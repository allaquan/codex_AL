# codex_AL

Exact-diagonalization calculations for Anderson localization with long-range hopping disorder in one and two dimensions. This repository contains the original notebooks, later disorder comparisons, and a resumable grid runner for a Slurm cluster.

The primary measured quantity is the site-averaged late-time **return probability**, not a scattering cross section. See [docs/MODEL.md](docs/MODEL.md) for the Hamiltonian and [docs/FILES.md](docs/FILES.md) for the file map.

## Python setup (no Conda)

Use Python 3.10 or newer on a laptop, VM, or cluster login node. From the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

For notebooks, also run `python -m pip install -r requirements-notebooks.txt`, then `python -m ipykernel install --user --name codex-al --display-name "Python (codex_AL)"` if your Jupyter installation needs a named kernel. The `.venv` directory is local and excluded from Git. A new machine must recreate it using the commands above.

## Run a small grid locally

```bash
python cluster/scan.py plan examples/scan_1d.json
python cluster/scan.py run-task examples/scan_1d.json --index 0
```

Each task writes one checkpoint under `results/<config-hash>/points/`. After all grid indices have run:

```bash
python cluster/scan.py collect examples/scan_1d.json
python cluster/plot.py results/<config-hash>/results.npz
```

`plan` prints the exact hash and index range. The `results.npz` array has shape `[alpha, sigma, realization, model]` for `samples` and `[alpha, sigma, model]` for `means`. Scan checkpoints and generated arrays are excluded from Git; transfer them separately from the cluster if needed. Study reports are indexed in [results/](results/README.md).

## Cluster

See [docs/CLUSTER.md](docs/CLUSTER.md) for a Slurm example. The scan is split by `(alpha, sigma)` grid point, so each array task is independent and can be resumed. Start with a small grid and verify resource use before submitting the full 2D scan. The included 2D example has `N=30²=900` and requires dense diagonalization for every realization and model.

The [uncorrelated 400-point workflow](examples/uncorrelated_400/README.md) runs six 1D/2D settings in sequence for each array index on Sockeye.

The [correlated 100-task workflow](examples/correlated_100/README.md) runs four grid points per array task across eight 1D/2D site-factor settings.

## Reproducing earlier figures

The `legacy/` scripts are the original figure-specific calculations from this workspace. They retain their original constants and output filenames. The `notebooks/` directory contains the original ED notebooks and the newer 1D/2D disorder sweeps, with saved outputs cleared for version control. The new `cluster/scan.py` is intended for the next parameter grid; it does not silently modify those earlier scripts.
