# Paper figures with J=0

This self-contained folder reproduces Figs. 1–5 and the isotropic/off-diagonal panels of Fig. 7 from the supplied *Multicenter Quasi-Localization in the Post-Shielding Regime for Disordered Long-Range Lattices* draft, with the requested change `J=0`. Fig. 6 and Fig. 7(c) are anisotropic and are omitted. See `config.json` for the complete numerical specification.

Shared physics: independent onsite energies `Uniform[-W/2,W/2]` with `W=30`; `hbar=omega0=1`; isotropic off-diagonal hopping `-gamma=-10` on every distinct pair; independent off-diagonal comparison bonds `-xi_ij`, `xi_ij ~ Uniform[-lambda/2,lambda/2]`, `lambda=1`. There is no extra `gamma` term in the random-bond comparison Hamiltonian. With `J=0`, geometry and boundary choices do not affect the Hamiltonians, but the center site is chosen on a 1D ring or 2D open square. Sizes are 200, 500, 800 sites in 1D and 20², 50², 80² sites in 2D.

The draft does not specify realization count, boundary conditions, random-state coefficient distribution, or representative-eigenstate selection. Here those choices are explicit: 256 matched onsite realizations per size, seed 28421; complex Gaussian normalized coefficients over excited eigenstates for fidelity; eigenstate closest to zero energy for spatial plots; representative realization 0. Fidelity is averaged over realizations. Survival probability and participation ratio are computed from one center-site initial state per realization and then averaged. Figures 2–3 display a centered seven-point moving average of the ensemble means on the log-spaced time grid; their `data.npz` files retain the unsmoothed traces. The time grids and plot windows are in `config.json` and `make_figures.py`. The figures do not claim an infinite-time limit.

`compute.py` writes resumable, hash-scoped realization checkpoints under `checkpoints/`. `run_all.py` computes the cases and calls `make_figures.py`, which writes each figure's `data.npz` and `figure.png` in its own `figure_*` folder. These figure files include all data needed to redraw the panels. `requirements.txt` is local to this folder. Run from a `/scratch` checkout with a `.venv` installed in the repository root:

```bash
bash results/paper_j0/submit_sockeye.sh
```

If you copy only this folder to another machine, create a virtual environment there, install its `requirements.txt`, and run `python run_all.py --workers 1` to recompute or `python make_figures.py --plot-only` to redraw the archived plots. The archived `figure_*/data.npz` files are sufficient for plotting; raw Slurm checkpoints need not be copied.

The full-size 80×80 one-realization prototype completed both models in 2m37s and peaked at 1.61 GiB; its survival, participation, fidelity, and spatial arrays passed finite-value and range checks. The single Slurm job requests 12 cores, 48 GiB, and six hours; there is no array. To redraw from completed checkpoints, run `.venv/bin/python results/paper_j0/run_all.py --collect-only`. To replot a saved figure without checkpoints, use `.venv/bin/python results/paper_j0/make_figures.py --figure 1 --plot-only` (replace 1 with 2, 3, 4, 5, or 7).

The initial job `14807123` completed all 480 cases with 40 realizations in 10m33s, peaking at 15.5 GiB. Its checkpoints are reusable for this refinement because all physical and numerical inputs, including the seed and time grids, are unchanged. The 2D representative 80² cases must be recomputed to save all site rows. The Figure 5 spatial panels use a 301-row window centered on the largest late-time secondary weight in the isotropic representative trace, with the same row window for the random-bond comparison. Full 2D spatial traces remain in `data.npz` so other windows can be drawn without recomputing.

The full-row 80² refinement prototype `14807227` completed in 2m36s, peaking at 1.69 GiB. Both 6,400×201 spatial arrays passed shape and finite-value checks, and Figure 5 was rendered from the saved data before the expanded averaging run.

The expanded job `14807234` completed all 3,072 cases (256 realizations per model and size) in 1h00m12s, peaking at 16.7 GiB. All six archived figure datasets passed finite-value, hash, sample-count, and spatial-shape checks, and all six plots redrew identically from only their archived `data.npz` files. The complete dynamics grid spans `t/t0 = 10^-4..10^6` with 401 log-spaced samples; plots use the narrower windows defined in `make_figures.py`.
