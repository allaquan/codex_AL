# Figure 5: 2D spatial structure

`data.npz` holds the eigenstate nearest zero energy at 80² sites and full 2D representative-realization site probabilities for sides 50 and 80, for both models. The site index is flattened row-major. The 301-row spatial window in `figure.png` is selected from the isotropic trace's largest late-time secondary weight, excluding the initial site, and applied to both model panels. Redraw from `data.npz` with `python ../make_figures.py --figure 5 --plot-only`.
