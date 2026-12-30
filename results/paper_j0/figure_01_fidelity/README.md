# Figure 1: shielding fidelity

`data.npz` holds the 40 fidelity traces per size and their time axes. `figure.png` plots their means and half-decay crossings for 1D sizes 200, 500, 800 and 2D sides 20, 50, 80. The initial state is a normalized random superposition of excited eigenstates; the reference evolves with `H0=diag(onsite)` because `J=0`. Redraw from `data.npz` with `python ../make_figures.py --figure 1 --plot-only`.
