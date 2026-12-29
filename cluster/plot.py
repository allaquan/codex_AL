"""Plot collected scan results; each model and its difference from model 0."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm, TwoSlopeNorm


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with np.load(args.results, allow_pickle=False) as data:
        means = data["means"]
        alphas = data["alphas"]
        sigmas = data["sigmas"]
        names = data["model_names"]
    n_models = len(names)
    differences = means[:, :, 1:] - means[:, :, [0]]
    fig, axes = plt.subplots(2, n_models, figsize=(4 * n_models, 8),
                             sharex=True, sharey=True, squeeze=False,
                             layout="constrained")
    sigma_ticks = np.unique(np.linspace(0, len(sigmas) - 1, min(7, len(sigmas))).round().astype(int))
    alpha_ticks = np.unique(np.linspace(0, len(alphas) - 1, min(7, len(alphas))).round().astype(int))
    limit = max(float(np.abs(differences).max()), 1e-12) if n_models > 1 else 1.0
    for i, name in enumerate(names):
        image = axes[0, i].imshow(means[:, :, i], origin="lower", aspect="auto",
                                   interpolation="nearest", cmap="viridis",
                                   norm=LogNorm(vmin=0.01, vmax=0.5, clip=True))
        axes[0, i].set_title(str(name))
        axes[0, i].set_xticks(sigma_ticks, [f"{sigmas[k]:g}" for k in sigma_ticks])
        axes[0, i].set_yticks(alpha_ticks, [f"{alphas[k]:g}" for k in alpha_ticks])
        axes[0, i].set_xlabel("RMS bond disorder σ")
        if i == 0:
            axes[0, i].set_ylabel("Power-law exponent α")
            axes[1, i].axis("off")
            axes[1, i].text(0.5, 0.5, f"Reference: {name}", ha="center", va="center",
                            transform=axes[1, i].transAxes)
        else:
            diff_image = axes[1, i].imshow(differences[:, :, i - 1], origin="lower",
                                             aspect="auto",
                                             interpolation="nearest", cmap="coolwarm",
                                             norm=TwoSlopeNorm(vmin=-limit, vcenter=0,
                                                               vmax=limit))
            axes[1, i].set_title(f"{name} − {names[0]}")
            axes[1, i].set_xticks(sigma_ticks, [f"{sigmas[k]:g}" for k in sigma_ticks])
            axes[1, i].set_yticks(alpha_ticks, [f"{alphas[k]:g}" for k in alpha_ticks])
            axes[1, i].set_xlabel("RMS bond disorder σ")
            if i == 1:
                axes[1, i].set_ylabel("Power-law exponent α")
    fig.colorbar(image, ax=axes[0, :], label="Late-time return probability",
                 ticks=[0.01, 0.03, 0.1, 0.3, 0.5])
    if n_models > 1:
        fig.colorbar(diff_image, ax=axes[1, 1:], label="Difference from reference")
    output = args.output or args.results.with_suffix(".png")
    fig.savefig(output, dpi=150)
    print(output)


if __name__ == "__main__":
    main()
