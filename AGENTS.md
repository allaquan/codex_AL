# Working on codex_AL

Read `README.md`, `docs/MODEL.md`, `docs/FILES.md`, and `docs/CLUSTER.md` before changing calculations or preparing cluster jobs.

- Use `python3 -m venv .venv` and `pip install -r requirements.txt`; Conda is not required.
- Use `cluster/scan.py` for new parameter grids. Keep result checkpoints outside Git in `results/`.
- Treat `legacy/` and `notebooks/` as provenance. Do not change their physical conventions without documenting the change.
- Preserve model distinctions: `q=0` means independent bond noise; `q=1, ell=0` means independent **site** errors and correlated bonds sharing a site. Nonzero `ell` correlates site errors over distance.
- `size` is number of sites in 1D and side length in 2D. Thus `dimension=2, size=30` means 900 sites.
- The baseline `-gamma` is uniform over off-diagonal bonds; the `J/r^alpha` term and random bond disorder decay with distance.
- Before a large scan, run a tiny local config and check one point, collection, plot, and resource limits. Never assume the 2D dense solver is cheap.
- Record any changed physics, numerical window, seed, geometry, or normalization in the config and documentation. The config hash identifies checkpoints.
