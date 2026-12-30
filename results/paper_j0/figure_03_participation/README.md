# Figure 3: time-dependent participation ratio

`data.npz` holds all 256 per-realization `PR(t)=1/sum_i |psi_i(t)|^4` traces for the same six sizes and two models. `figure.png` plots their means with a seven-point moving average on the log-time grid. The raw traces are unchanged by plotting. Redraw from `data.npz` with `python ../make_figures.py --figure 3 --plot-only`.
