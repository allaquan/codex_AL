# Correlated 100-task scan

Eight heatmaps: 1D 500 sites and 2D 50×50, each at `ell=0,1,2,5` with `q=1`, `W=30`, and uniform hopping `gamma=10`. The full 20×20 `alpha` by RMS bond-disorder grid is split into 100 array tasks, four points per task. The 40-realization checkpoints, collected arrays, plots, and Slurm logs are in `/scratch/st-rkrems-1/ahuang38/codex_AL/results/correlated_100_data/`.

The tiny local collection and plot check passed. A full-size one-realization compute-node prototype covered all 32 point calculations for one array index in 1m14s, peaked at 680 MB, and produced 32 finite checkpoints. The full 40-realization array was submitted on 2026-12-29 as Slurm job `14803573` (indices `0-99`, six hours total per task, 2 GiB); dependent collector job `14803574` runs after the array succeeds.
