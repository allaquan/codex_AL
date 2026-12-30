# Figure 2: survival probability

`data.npz` holds all 256 per-realization center-site survival traces for isotropic and independent-bond models at the six configured sizes. `figure.png` plots their means with a seven-point moving average on the log-time grid. The raw traces are unchanged by plotting. Redraw from `data.npz` with `python ../make_figures.py --figure 2 --plot-only`.
