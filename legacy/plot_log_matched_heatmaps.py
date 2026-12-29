"""Replot saved matched heatmaps with a shared 1%–50% log color scale."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm, TwoSlopeNorm


CONFIGS = [
    (
        '1D_matched_site_factor_heatmaps_24x24_N30_l_0_0p5_1_data.npz',
        '1D_matched_site_factor_heatmaps_log_1to50pct_N30.png',
        '1D ring, N=30',
    ),
    (
        '2D_matched_site_factor_heatmaps_side30_data.npz',
        '2D_matched_site_factor_heatmaps_log_1to50pct_side30.png',
        '2D open square, 30×30 sites',
    ),
]


def plot_one(data_path, output_path, title):
    data = np.load(data_path)
    means = data['means']
    differences = data['diff_iid'] if 'diff_iid' in data else data['difference_from_iid']
    sigmas = data['sigmas']
    alphas = data['alphas']
    lengths = data['lengths']
    names = ['iid bonds'] + [f'site factors, ℓ={ell:g}' for ell in lengths]
    sigma_ticks = np.unique(np.linspace(0, len(sigmas) - 1, 6).round().astype(int))
    alpha_ticks = np.unique(np.linspace(0, len(alphas) - 1, 6).round().astype(int))

    fig, axes = plt.subplots(2, 4, figsize=(18, 8), sharex=True, sharey=True,
                             layout='constrained')
    log_norm = LogNorm(vmin=0.01, vmax=0.5, clip=True)
    limit = float(np.abs(differences).max())
    for col, name in enumerate(names):
        absolute = axes[0, col].imshow(means[:, :, col], origin='lower',
                                        aspect='auto', cmap='viridis', norm=log_norm)
        axes[0, col].set_title(name)
        axes[0, col].set_xticks(sigma_ticks, [f'{sigmas[k]:.1f}' for k in sigma_ticks])
        axes[0, col].set_yticks(alpha_ticks, [f'{alphas[k]:.2f}' for k in alpha_ticks])
        axes[0, col].set_xlabel('RMS bond disorder σ')
        if col == 0:
            axes[0, col].set_ylabel('Power-law exponent α')
            axes[1, col].axis('off')
            axes[1, col].text(0.5, 0.5, 'Reference:\niid bonds', ha='center',
                              va='center', fontsize=14,
                              transform=axes[1, col].transAxes)
        else:
            delta = axes[1, col].imshow(differences[:, :, col - 1],
                                         origin='lower', aspect='auto', cmap='coolwarm',
                                         norm=TwoSlopeNorm(vmin=-limit, vcenter=0,
                                                           vmax=limit))
            axes[1, col].set_title(f'{name} − iid bonds')
            axes[1, col].set_xticks(sigma_ticks,
                                    [f'{sigmas[k]:.1f}' for k in sigma_ticks])
            axes[1, col].set_yticks(alpha_ticks,
                                    [f'{alphas[k]:.2f}' for k in alpha_ticks])
            axes[1, col].set_xlabel('RMS bond disorder σ')
            if col == 1:
                axes[1, col].tick_params(axis='y', labelleft=True)
                axes[1, col].set_ylabel('Power-law exponent α')
    bar = fig.colorbar(absolute, ax=axes[0, :], shrink=0.8,
                       ticks=[0.01, 0.03, 0.1, 0.3, 0.5])
    bar.ax.set_yticklabels(['1%', '3%', '10%', '30%', '50%'])
    bar.set_label('Return probability (log scale)')
    fig.colorbar(delta, ax=axes[1, 1:], shrink=0.8,
                 label='Change vs iid bonds (linear scale)')
    fig.suptitle(f'{title}; absolute probabilities on shared log scale')
    fig.savefig(output_path, dpi=150)
    plt.close(fig)
    clipped = np.clip(means, 0.01, 0.5)
    np.savez(output_path.replace('.png', '_data.npz'),
             raw_return=means, clipped_return=clipped,
             log10_clipped_return=np.log10(clipped),
             below_1pct=means < 0.01, above_50pct=means > 0.5,
             differences=differences, sigmas=sigmas, alphas=alphas,
             lengths=lengths)
    print(output_path, 'range', float(means.min()), float(means.max()),
          'cells below 1%', int(np.sum(means < 0.01)),
          'cells above 50%', int(np.sum(means > 0.5)))


if __name__ == '__main__':
    for config in CONFIGS:
        plot_one(*config)
