# File map

| Path | Role |
| --- | --- |
| `cluster/scan.py` | Main new calculation: independent grid tasks, Gaussian site field, exact diagonalization, per-point checkpoints, and collection. |
| `cluster/plot.py` | Plot collected model heatmaps and differences from the first model. |
| `examples/scan_1d.json`, `examples/scan_2d.json` | Editable physical parameters, grid, model choices, seeds, and time window. |
| `cluster/submit_slurm.sh`, `cluster/slurm_task.sh`, `cluster/slurm_collect.sh` | Slurm array submission and result collection. |
| `notebooks/1D_ED.ipynb`, `notebooks/2D_ED.ipynb` | Original ED notebooks copied from `Research_reformat/anderson_localization/ED`; saved outputs removed. |
| `notebooks/1D_ED_decay_sweep.ipynb`, `notebooks/2D_ED_powerlaw_sweep.ipynb` | Later Gaussian iid bond disorder and power-law sweeps. |
| `notebooks/1D_ED_W_gamma_heatmaps.ipynb` | Earlier 1D scan of onsite disorder and uniform hopping parameters. |
| `legacy/iid_1d_W_gamma_J_heatmaps.py` | iid bond disorder heatmaps across selected `W`, `gamma`, and `J`. |
| `legacy/site_factor_correlation_1d.py`, `legacy/site_factor_heatmaps_1d.py` | Initial correlated site-field experiments and 1D figures. |
| `legacy/matched_site_factor_heatmaps_*.py` | Historical 1D/2D matched iid-bond vs site-factor comparisons at several sizes and correlation lengths. |
| `legacy/iid_to_site_factor_q_heatmaps_1d.py` | Smooth iid-to-site-factor `q` comparison at `ell=0`, including `q=0.2,0.6`. |
| `legacy/correlated_noise_1d.py` | Early test of whether return probability detects correlations. |
| `legacy/check_2d_dark_point_*.py` | Local parameter checks for the 2D dark region. |
| `legacy/plot_log_matched_heatmaps.py` | Log color scale replot of earlier saved results; needs those `.npz` files if rerun. |
| `requirements.txt`, `requirements-notebooks.txt` | Python dependencies for compute and optional notebooks. |

The `legacy/` scripts are standalone and write files relative to their working directory. Some plotting/check scripts read previously saved `.npz` results that are intentionally not included in Git. Use `cluster/scan.py` for a new reproducible grid.
