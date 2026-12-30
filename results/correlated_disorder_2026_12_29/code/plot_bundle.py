"""Redraw the combined heatmap and, for the correlated bundle, ell residuals."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm
import numpy as np


ROOT = Path(__file__).resolve().parent.parent
CORRELATED = ROOT.name.startswith("correlated_")
if CORRELATED:
    names = [f"{dim}d_ell{ell}" for dim in (1, 2) for ell in (0, 1, 2, 5)]
    titles = [f"{dim}D · ℓ={ell}" for dim in (1, 2) for ell in (0, 1, 2, 5)]
    columns = 4
else:
    names = [f"{dim}d_W{W}_g{gamma}" for dim in (1, 2)
             for W, gamma in ((30, 10), (30, 30), (10, 30))]
    titles = [f"{dim}D · W={W} · γ={gamma}" for dim in (1, 2)
              for W, gamma in ((30, 10), (30, 30), (10, 30))]
    columns = 3

data = {}
for name in names:
    with np.load(ROOT / "data" / f"{name}.npz", allow_pickle=False) as saved:
        data[name] = saved["means"][:, :, 0].copy()
        alphas = saved["alphas"].copy()
        sigmas = saved["sigmas"].copy()

vmin = min(values.min() for values in data.values())
vmax = max(values.max() for values in data.values())
fig, axes = plt.subplots(2, columns, figsize=(4 * columns, 7),
                         sharex=True, sharey=True, layout="constrained")
for ax, name, title in zip(axes.flat, names, titles):
    image = ax.pcolormesh(sigmas, alphas, data[name], shading="nearest",
                          norm=LogNorm(vmin=vmin, vmax=vmax), cmap="viridis")
    ax.set_title(title)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_yticks([0, 1, 2, 3])
for ax in axes[-1]:
    ax.set_xlabel("RMS bond disorder σ")
for ax in axes[:, 0]:
    ax.set_ylabel("Decay exponent α")
fig.colorbar(image, ax=axes, shrink=.85, label="Late-time return probability (log scale)")
combined = ROOT / "figures" / ("all_eight.png" if CORRELATED else "all_six.png")
fig.savefig(combined, dpi=160)
plt.close(fig)
print(combined)

if CORRELATED:
    with np.load(ROOT / "data" / "residual_vs_ell0.npz", allow_pickle=False) as saved:
        residuals = saved["residuals"].copy()
    limit = float(np.abs(residuals).max())
    fig, axes = plt.subplots(2, 3, figsize=(11.5, 7), sharex=True,
                             sharey=True, layout="constrained")
    for ax, residual, dim, ell in zip(axes.flat, residuals,
                                       (1, 1, 1, 2, 2, 2), (1, 2, 5, 1, 2, 5)):
        image = ax.pcolormesh(sigmas, alphas, residual, shading="nearest",
                              cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit))
        ax.set_title(f"{dim}D · ℓ={ell} − ℓ=0")
        ax.set_xticks([0, 5, 10, 15, 20])
        ax.set_yticks([0, 1, 2, 3])
    for ax in axes[-1]:
        ax.set_xlabel("RMS bond disorder σ")
    for ax in axes[:, 0]:
        ax.set_ylabel("Decay exponent α")
    fig.colorbar(image, ax=axes, shrink=.85, label="Return probability difference")
    target = ROOT / "figures" / "residual_vs_ell0.png"
    fig.savefig(target, dpi=160)
    plt.close(fig)
    print(target)
