# Correlated-disorder results (2026-12-29)

This folder holds the complete collected data from Slurm array `14803573` and collector `14803574`, plus the figures. `data/1d_ell*.npz` and `data/2d_ell*.npz` are the eight `q=1` scans for `ell=0,1,2,5`. Each file includes all 40 realization samples at every one of the 20×20 `(alpha, sigma)` grid points, their means, axes, config JSON, and config hash. The per-point checkpoints in `/scratch/st-rkrems-1/ahuang38/codex_AL/results/correlated_100_data/` are redundant with these collected arrays.

`data/residual_vs_ell0.npz` stores six absolute mean differences `P(ell)-P(0)` with shape `(6, 20, 20)`, ordered 1D `ell=1,2,5` then 2D `ell=1,2,5`. `figures/all_eight.png` has the eight heatmaps on one color scale; `figures/residual_vs_ell0.png` shows those differences. The eight individually collected heatmaps are also in `figures/`.

The physics, numerical window, geometry, seed, and checkpoint policy are in [the scan config guide](../../examples/correlated_100/README.md). Run code is in `cluster/scan.py`. Size is 500 sites in 1D and 50×50 sites in 2D; `W=30`, `gamma=10`, `J=0`, `sigma_u=0.1`, 240 times from `10^6` to `10^10`.

For a portable copy, this folder also includes the calculation and plotting code, exact JSON configs, and dependencies under `code/`. From this folder, `python code/plot_bundle.py` redraws both combined figures using only `data/`. `code/scan.py` and `code/plot.py` can rerun individual grid points and figures; for example, `python code/scan.py plan code/configs/1d_ell0.json`.
