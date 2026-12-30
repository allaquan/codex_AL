# Uncorrelated 400-point Sockeye scan

Six conditions share a 20×20 grid: `alpha` from 0 to 3 and RMS bond disorder `sigma` from 0 to 20. One array index runs the three 1D size-500 `(W, gamma)` pairs `(30,10)`, `(30,30)`, `(10,30)` and then the same pairs at 2D side length 50. All use `q=0`, `J=0`, seed 28421, 40 realizations, all starting sites, and 240 times from `10^6` to `10^10`.

The tiny local 2×2 grid completed all six point sets, collection, and plots. One actual 2D 50×50 realization took 7.41 s and 0.51 GB peak memory on the login node. The full task requests one core, 2 GiB, and six hours; these measurements are only a resource check, not a prediction of compute-node speed.

Checkpoints are written every five realizations and after each of the six conditions. Outputs and Slurm logs are stored under `/scratch/st-rkrems-1/ahuang38/codex_AL/results/uncorrelated_400_data/`, outside Git.
