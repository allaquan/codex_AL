"""Smooth iid-bond to independent-site-factor crossover at ell=0."""

import os

import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed
from matplotlib.colors import LogNorm, TwoSlopeNorm
from threadpoolctl import threadpool_limits


N = 128
W = 30.0
GAMMA = 10.0
J = 0.0
SIGMA_U = 0.1
Q_VALUES = np.array([0.0, 0.2, 0.6, 1.0])
SIGMAS = np.linspace(0, 24, 24)
ALPHAS = np.linspace(0, 3, 24)
REPS = 16
TIMES = np.logspace(5, 10, 128)

sites = np.arange(N)
direct = np.abs(sites[:, None] - sites[None, :])
ring_distance = np.minimum(direct, N - direct)
upper = np.triu_indices(N, 1)
pair_r = ring_distance[upper]


def return_plateau(hopping_upper, onsite):
    H = np.zeros((N, N))
    H[upper] = hopping_upper
    H[(upper[1], upper[0])] = hopping_upper
    np.fill_diagonal(H, onsite)
    E, V = np.linalg.eigh(H)
    phases = np.exp(-1j * np.outer(TIMES, E))
    amplitudes = phases @ (np.abs(V) ** 2).T
    curve = np.mean(np.abs(amplitudes) ** 2, axis=1)
    return curve.mean()


def run_row(ai):
    alpha = ALPHAS[ai]
    decay = pair_r**(-alpha)
    row = np.empty((len(SIGMAS), len(Q_VALUES)))
    with threadpool_limits(limits=1):
        for si, sigma in enumerate(SIGMAS):
            values = np.empty((REPS, len(Q_VALUES)))
            for rep in range(REPS):
                # Common draws across q and the parameter grid.
                rng = np.random.default_rng(np.random.SeedSequence([53971, rep]))
                onsite = W * rng.uniform(-0.5, 0.5, N)
                iid = rng.standard_normal(len(pair_r))
                u = SIGMA_U * rng.standard_normal(N)
                site_factor = ((1 + u[upper[0]]) * (1 + u[upper[1]]) - 1)
                site_factor /= np.sqrt(2 * SIGMA_U**2 + SIGMA_U**4)
                for qi, q in enumerate(Q_VALUES):
                    eta = (np.cos(np.pi * q / 2) * iid
                           + np.sin(np.pi * q / 2) * site_factor)
                    hopping = -GAMMA - J * decay + sigma * decay * eta
                    values[rep, qi] = return_plateau(hopping, onsite)
            row[si] = values.mean(axis=0)
    return ai, row


def main():
    results = Parallel(n_jobs=min(4, os.cpu_count() or 1), backend='loky')(
        delayed(run_row)(ai) for ai in range(len(ALPHAS)))
    maps = np.empty((len(ALPHAS), len(SIGMAS), len(Q_VALUES)))
    for ai, row in results:
        maps[ai] = row
    difference = maps[:, :, 1:] - maps[:, :, [0]]

    fig, axes = plt.subplots(2, 4, figsize=(17, 8), sharex=True, sharey=True,
                             layout='constrained')
    sigma_ticks = np.unique(np.linspace(0, len(SIGMAS) - 1, 7).round().astype(int))
    alpha_ticks = np.unique(np.linspace(0, len(ALPHAS) - 1, 7).round().astype(int))
    log_norm = LogNorm(vmin=0.01, vmax=0.5, clip=True)
    limit = float(np.abs(difference).max())
    for qi, q in enumerate(Q_VALUES):
        absolute = axes[0, qi].imshow(maps[:, :, qi], origin='lower',
                                       aspect='auto', cmap='viridis', norm=log_norm)
        axes[0, qi].set_title(rf'$q={q:g}$, $\ell=0$')
        axes[0, qi].set_xticks(sigma_ticks, [f'{SIGMAS[k]:.1f}' for k in sigma_ticks])
        axes[0, qi].set_yticks(alpha_ticks, [f'{ALPHAS[k]:.2f}' for k in alpha_ticks])
        axes[0, qi].set_xlabel('RMS bond disorder σ')
        if qi == 0:
            axes[0, qi].set_ylabel('Power-law exponent α')
            axes[1, qi].axis('off')
            axes[1, qi].text(0.5, 0.5, 'Reference:\nq=0 iid bonds',
                              ha='center', va='center', fontsize=14,
                              transform=axes[1, qi].transAxes)
        else:
            delta = axes[1, qi].imshow(difference[:, :, qi - 1],
                                        origin='lower', aspect='auto', cmap='coolwarm',
                                        norm=TwoSlopeNorm(vmin=-limit, vcenter=0,
                                                          vmax=limit))
            axes[1, qi].set_title(rf'$q={q:g}$ minus $q=0$')
            axes[1, qi].set_xticks(sigma_ticks,
                                   [f'{SIGMAS[k]:.1f}' for k in sigma_ticks])
            axes[1, qi].set_yticks(alpha_ticks,
                                   [f'{ALPHAS[k]:.2f}' for k in alpha_ticks])
            axes[1, qi].set_xlabel('RMS bond disorder σ')
            if qi == 1:
                axes[1, qi].tick_params(axis='y', labelleft=True)
                axes[1, qi].set_ylabel('Power-law exponent α')
    bar = fig.colorbar(absolute, ax=axes[0, :], shrink=0.8,
                       ticks=[0.01, 0.03, 0.1, 0.3, 0.5])
    bar.ax.set_yticklabels(['1%', '3%', '10%', '30%', '50%'])
    bar.set_label('Late-time return probability (log scale)')
    fig.colorbar(delta, ax=axes[1, 1:], shrink=0.8,
                 label='Change vs q=0 (linear scale)')
    fig.suptitle(rf'Iid-to-site-factor crossover, $N={N}$, $W={W:g}$, '
                 rf'$\gamma={GAMMA:g}$, $J={J:g}$; {REPS} realizations')
    fig.savefig('1D_iid_to_site_factor_q_heatmaps_N128.png', dpi=150)
    plt.close(fig)

    np.savez('1D_iid_to_site_factor_q_heatmaps_N128_data.npz', maps=maps,
             difference_from_q0=difference, q_values=Q_VALUES,
             alphas=ALPHAS, sigmas=SIGMAS, N=N, W=W, gamma=GAMMA,
             J=J, sigma_u=SIGMA_U, reps=REPS, times=TIMES)
    print('Saved', maps.shape, 'range', float(maps.min()), float(maps.max()))


if __name__ == '__main__':
    main()
