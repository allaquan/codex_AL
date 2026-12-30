# Eight correlated-disorder scans

The 20×20 grid uses `alpha=0..3` and RMS bond disorder `sigma=0..20`. One Slurm array index `k` covers grid points `4k..4k+3`, for 100 array tasks. Each task runs those four points for all eight settings: 1D size 500 and 2D side 50, each with `W=30`, uniform hopping `gamma=10`, and site-factor bond disorder `q=1` at `ell=0,1,2,5`. At `ell=0`, site errors are independent, while bonds sharing a site are correlated.

Other constants match the uncorrelated scans: `J=0`, `sigma_u=0.1`, seed 28421, 40 realizations, all starting sites, and 240 logarithmic time samples from `10^6` to `10^10`. Each point saves a partial checkpoint every five realizations. The eight config hashes keep outputs separate. This is the same return-probability observable and normalization described in `docs/MODEL.md`.

From the `/scratch` checkout with `.venv` installed, run `bash cluster/submit_correlated_100.sh`. Each of the 100 array tasks has a six-hour wall-time limit, one core, and 2 GiB memory; the collector depends on completion of the whole array. Results stay in `results/correlated_100_data/` outside Git.
