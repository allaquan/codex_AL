# Cluster workflow

The repository can be cloned onto a VM or Slurm cluster. No Conda is needed. A basic Slurm installation and Python 3.10+ are assumed; adapt the account, partition, time, memory, and concurrency limit to the actual cluster.

```bash
git clone <your-codex_AL-repository-URL>
cd codex_AL
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python cluster/scan.py plan examples/scan_1d.json
```

The `plan` output gives a grid index range. To test one point interactively:

```bash
python cluster/scan.py run-task examples/scan_1d.json --index 0
```

For a full Slurm array, from the repository root:

```bash
bash cluster/submit_slurm.sh examples/scan_1d.json
```

The submit script uses a one-core task, one BLAS thread, 8 GiB per task, and a 24-hour limit. It submits every array index without a concurrency cap; Slurm schedules tasks as resources become available. Override memory or time via `SCAN_MEMORY` and `SCAN_TIME`; use your site's normal `sbatch` options or edit the submit script for account/partition requirements. It submits collection after the array succeeds. A failed task can be rerun with `python cluster/scan.py run-task CONFIG --index INDEX`; existing point files are reused unless `--overwrite` is given. If `checkpoint_every` is set in the config, an interrupted point resumes from its last partial realization checkpoint. Then run `python cluster/scan.py collect CONFIG` and `python cluster/plot.py results/HASH/results.npz`.

The job array distributes grid points, not individual eigenvalue solves within a point. Each task uses common random draws for all models and repeats, producing matched comparisons. The 2D 30×30 example is much more expensive than the 1D example; benchmark one point and review Slurm memory/time before launching it. The dense eigensolver scales roughly cubically with the number of sites.

Each config's canonical JSON content is hashed into its result directory. Changing a parameter creates a new directory so checkpoints from different scans cannot be accidentally merged. Generated results and virtual environments are Git-ignored. Back up important output data separately.

## Sockeye six-scan array

The [uncorrelated 400-point configs](../examples/uncorrelated_400/README.md) run six parameter settings in sequence for every array index. Submit from a checkout in `/scratch` with `bash cluster/submit_uncorrelated_400.sh`. The array has no concurrency cap; Slurm schedules as many one-core tasks as it can. Each task has a six-hour limit and saves one atomic result per setting, plus partial checkpoints every five realizations. The collector runs after all 400 indices succeed.

## Sockeye correlated array

The [correlated configs](../examples/correlated_100/README.md) cover eight `q=1` site-factor settings. Submit from the `/scratch` checkout with `bash cluster/submit_correlated_100.sh`. Array indices `0..99` each run four consecutive grid points across all eight settings; each array task has a six-hour total limit, one core, 2 GiB memory, and no concurrency cap. A collector runs after all 100 tasks succeed.
