# Six uncorrelated-disorder scans

All six configs use 20 evenly spaced `alpha` values from 0 to 3 and 20 evenly spaced RMS bond-disorder `sigma` values from 0 to 20. Array index `20 * alpha_index + sigma_index` identifies one grid point, for 400 indices total. Each index runs these conditions in order: 1D `(W, gamma)=(30,10),(30,30),(10,30)`, then 2D with the same three pairs.

The 1D size is 500 sites; the 2D size is a 50×50 open square. `J=0`, the sole model is independent bond noise (`q=0`), and the seed is 28421. Every point uses 40 realizations, all starting sites, and 240 logarithmic time samples from `10^6` to `10^10`. Partial point checkpoints are saved every five realizations and resumed after interruption.

On Sockeye, use the repository checkout and virtual environment in `/scratch`, then run `bash cluster/submit_uncorrelated_400.sh`. It submits one uncapped 400-index array with a six-hour limit and 2 GiB memory per task, plus a dependent collection job. Results and logs stay in `/scratch/.../results/uncorrelated_400_data/`.
