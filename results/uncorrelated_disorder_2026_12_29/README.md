# Uncorrelated-disorder results (2026-12-29)

This folder holds all six collected `q=0` scans from Slurm array `14802726` and collector `14802727`. The `data/*.npz` files contain every one of the 40 realization samples at each of the 20×20 `(alpha, sigma)` grid points, plus means, axes, config JSON, and config hash. The six settings are 1D size 500 and 2D 50×50, each at `(W, gamma)=(30,10),(30,30),(10,30)`.

`figures/all_six.png` is the combined heatmap shown in the chat. The six individual heatmaps are also in `figures/`. The per-point checkpoints remain under `/scratch/st-rkrems-1/ahuang38/codex_AL/results/uncorrelated_400_data/`; their samples are already included in the collected arrays here.

The [scan config guide](../../examples/uncorrelated_400/README.md) records the physics and numerical settings: `J=0`, seed 28421, all starting sites, and 240 logarithmic times from `10^6` to `10^10`.

For a portable copy, this folder also includes the calculation and plotting code, exact JSON configs, and dependencies under `code/`. From this folder, `python code/plot_bundle.py` redraws the combined figure using only `data/`. `code/scan.py` and `code/plot.py` can rerun individual grid points and figures; for example, `python code/scan.py plan code/configs/1d_W30_g10.json`.
