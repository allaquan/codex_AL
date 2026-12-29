"""Heatmaps of site-factor correlations and changes from independent site errors."""

import os

import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed
from matplotlib.colors import TwoSlopeNorm
from threadpoolctl import threadpool_limits

from site_factor_correlation_1d import site_errors


N = 128
REPS = 24
ALPHAS = np.array([0.5, 1, 1.5, 2, 2.5])
SIGMA_US = np.array([0.025, 0.05, 0.075, 0.1, 0.15, 0.2])
LENGTHS = np.array([0, 1, 2, 4])
TIMES = np.logspace(5, 10, 128)


def run_point(ai, si):
    alpha = ALPHAS[ai]
    sigma_u = SIGMA_US[si]
    site_index = np.arange(N)
    distance = np.abs(site_index[:, None] - site_index[None, :])
    distance[distance == 0] = 1
    ideal = distance.astype(float) ** (-alpha)
    np.fill_diagonal(ideal, 0)
    upper = np.triu_indices(N, 1)
    ideal_upper = ideal[upper]
    ideal_norm_sq = np.dot(ideal_upper, ideal_upper)
    values = np.empty((REPS, len(LENGTHS)))
    with threadpool_limits(limits=1):
        for rep in range(REPS):
            rng = np.random.default_rng(np.random.SeedSequence([73401, ai, si, rep]))
            innovations = rng.standard_normal(N)
            for li, ell in enumerate(LENGTHS):
                u = site_errors(innovations, sigma_u, ell)
                couplings = ideal * np.outer(1 + u, 1 + u)
                J_fit = np.dot(ideal_upper, couplings[upper]) / ideal_norm_sq
                E, V = np.linalg.eigh(couplings / J_fit)
                phases = np.exp(-1j * np.outer(TIMES, E))
                amplitudes = phases @ (np.abs(V) ** 2).T
                curve = np.mean(np.abs(amplitudes) ** 2, axis=1)
                half = len(curve) // 2
                if abs(curve[:half].mean() - curve[half:].mean()) > 0.05:
                    raise ValueError('Late-time curve did not settle')
                values[rep, li] = curve.mean()
    return ai, si, values


def main():
    results = Parallel(n_jobs=min(4, os.cpu_count() or 1), backend='loky')(
        delayed(run_point)(ai, si)
        for ai in range(len(ALPHAS)) for si in range(len(SIGMA_US)))
    samples = np.empty((len(ALPHAS), len(SIGMA_US), REPS, len(LENGTHS)))
    for ai, si, values in results:
        samples[ai, si] = values
    means = samples.mean(axis=2)
    differences = means[:, :, 1:] - means[:, :, [0]]
    paired_se = (samples[:, :, :, 1:] - samples[:, :, :, [0]]).std(axis=2, ddof=1) / np.sqrt(REPS)

    fig, axes = plt.subplots(2, 4, figsize=(17, 8), sharex=True, sharey=True,
                             layout='constrained')
    vmin, vmax = float(means.min()), float(means.max())
    limit = float(np.max(np.abs(differences)))
    for col, ell in enumerate(LENGTHS):
        absolute = axes[0, col].imshow(means[:, :, col], origin='lower',
                                        aspect='auto', cmap='viridis', vmin=vmin, vmax=vmax)
        axes[0, col].set_title(rf'$\ell={ell}$: late-time return')
        axes[0, col].set_xticks(np.arange(len(SIGMA_US)),
                                [f'{x:g}' for x in SIGMA_US])
        axes[0, col].set_yticks(np.arange(len(ALPHAS)),
                                [f'{x:g}' for x in ALPHAS])
        axes[0, col].set_xlabel(r'RMS site error $\sigma_u$')
        if col == 0:
            axes[0, col].set_ylabel(r'Power-law exponent $\alpha$')
            axes[1, col].axis('off')
            axes[1, col].text(0.5, 0.5, r'Reference: $\ell=0$',
                              transform=axes[1, col].transAxes,
                              ha='center', va='center', fontsize=15)
        else:
            delta = axes[1, col].imshow(differences[:, :, col - 1], origin='lower',
                                         aspect='auto', cmap='coolwarm',
                                         norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit))
            axes[1, col].set_title(rf'$\ell={ell}$ minus $\ell=0$')
            axes[1, col].set_xticks(np.arange(len(SIGMA_US)),
                                    [f'{x:g}' for x in SIGMA_US])
            axes[1, col].set_yticks(np.arange(len(ALPHAS)),
                                    [f'{x:g}' for x in ALPHAS])
            axes[1, col].set_xlabel(r'RMS site error $\sigma_u$')
            if col == 1:
                axes[1, col].tick_params(axis='y', labelleft=True)
                axes[1, col].set_ylabel(r'Power-law exponent $\alpha$')
    fig.colorbar(absolute, ax=axes[0, :], shrink=0.8,
                 label='Late-time return probability')
    fig.colorbar(delta, ax=axes[1, 1:], shrink=0.8,
                 label=r'Change vs $\ell=0$')
    fig.suptitle(rf'Site-factor disorder, $N={N}$, {REPS} realizations per point; fitted global $J$')
    fig.savefig('1D_site_factor_heatmaps.png', dpi=160)
    plt.close(fig)

    np.savez('1D_site_factor_heatmaps_data.npz', samples=samples, means=means,
             differences=differences, paired_se=paired_se, alphas=ALPHAS,
             sigma_us=SIGMA_US, lengths=LENGTHS, times=TIMES, N=N, reps=REPS)
    for li, ell in enumerate(LENGTHS[1:]):
        change = differences[:, :, li]
        print(f'ell={ell}: difference range {change.min():.5f} to {change.max():.5f}')
    print('Saved four heatmaps, three residual maps, and raw samples')


if __name__ == '__main__':
    main()
