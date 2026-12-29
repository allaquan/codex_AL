"""Compare the old iid-bond model to site-factor disorder at matched W/gamma/RMS."""

import os

import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed
from matplotlib.colors import TwoSlopeNorm
from threadpoolctl import threadpool_limits


N = 100
W = 30.0
GAMMA = 10.0
SIGMA_U = 0.1
REPS = 32
SIGMAS = np.linspace(0, 24, 24)
ALPHAS = np.linspace(0, 3, 24)
LENGTHS = [0, 0.5, 1]
TIMES = np.logspace(5, 10, 160)


sites = np.arange(N)
direct_distance = np.abs(sites[:, None] - sites[None, :])
ring_distance = np.minimum(direct_distance, N - direct_distance)
upper = np.triu_indices(N, 1)
pair_r = ring_distance[upper]

# Periodic Gaussian site fields with the requested exponential covariance.
field_factors = {0: np.eye(N)}
for ell in LENGTHS[1:]:
    field_factors[ell] = np.linalg.cholesky(np.exp(-ring_distance / ell))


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


def run_point(ai, si):
    alpha, sigma = ALPHAS[ai], SIGMAS[si]
    scale = sigma / pair_r**alpha
    result = np.empty((REPS, 1 + len(LENGTHS)))
    with threadpool_limits(limits=1):
        for rep in range(REPS):
            # Reuse each realization's underlying draws across the parameter grid.
            # This reduces Monte Carlo noise in comparisons between nearby cells.
            rng = np.random.default_rng(np.random.SeedSequence([28421, rep]))
            onsite = rng.uniform(-W / 2, W / 2, N)
            pair_noise = rng.standard_normal(len(pair_r))
            innovations = rng.standard_normal(N)
            result[rep, 0] = return_plateau(-GAMMA + scale * pair_noise, onsite)
            for li, ell in enumerate(LENGTHS, start=1):
                u = SIGMA_U * (field_factors[ell] @ innovations)
                c = np.zeros_like(pair_r, dtype=float) if ell == 0 else np.exp(-pair_r / ell)
                product = (1 + u[upper[0]]) * (1 + u[upper[1]])
                # Center and standardize the exact multiplicative site factor.
                # Its mean and variance depend on the separation when ell > 0.
                variance = 2 * SIGMA_U**2 * (1 + c) + SIGMA_U**4 * (1 + c**2)
                eta = (product - (1 + SIGMA_U**2 * c)) / np.sqrt(variance)
                result[rep, li] = return_plateau(-GAMMA + scale * eta, onsite)
    return ai, si, result


def main():
    cases = Parallel(n_jobs=min(4, os.cpu_count() or 1), backend='loky')(
        delayed(run_point)(ai, si)
        for ai in range(len(ALPHAS)) for si in range(len(SIGMAS)))
    samples = np.empty((len(ALPHAS), len(SIGMAS), REPS, 1 + len(LENGTHS)))
    for ai, si, result in cases:
        samples[ai, si] = result
    means = samples.mean(axis=2)
    difference_from_iid = means[:, :, 1:] - means[:, :, [0]]
    difference_from_ell0 = means[:, :, 2:] - means[:, :, [1]]

    fig, axes = plt.subplots(2, 4, figsize=(16, 8), sharex=True, sharey=True,
                             layout='constrained')
    names = ['iid bonds'] + [f'site factors, ℓ={ell}' for ell in LENGTHS]
    vmin, vmax = float(means.min()), float(means.max())
    limit = float(np.abs(difference_from_iid).max())
    sigma_ticks = np.unique(np.linspace(0, len(SIGMAS) - 1, 7).round().astype(int))
    alpha_ticks = np.unique(np.linspace(0, len(ALPHAS) - 1, 7).round().astype(int))
    for col, name in enumerate(names):
        im = axes[0, col].imshow(means[:, :, col], origin='lower', aspect='auto',
                                 cmap='viridis', vmin=vmin, vmax=vmax)
        axes[0, col].set_title(name)
        axes[0, col].set_xticks(sigma_ticks, [f'{SIGMAS[k]:.1f}' for k in sigma_ticks])
        axes[0, col].set_yticks(alpha_ticks, [f'{ALPHAS[k]:.2f}' for k in alpha_ticks])
        axes[0, col].set_xlabel('RMS bond disorder σ')
        if col == 0:
            axes[0, col].set_ylabel('Power-law exponent α')
            axes[1, col].axis('off')
            axes[1, col].text(0.5, 0.5, 'Reference:\niid bonds', ha='center', va='center',
                              fontsize=14, transform=axes[1, col].transAxes)
        else:
            delta = axes[1, col].imshow(difference_from_iid[:, :, col - 1],
                                         origin='lower', aspect='auto', cmap='coolwarm',
                                         norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit))
            axes[1, col].set_title(f'{name} − iid bonds')
            axes[1, col].set_xticks(sigma_ticks, [f'{SIGMAS[k]:.1f}' for k in sigma_ticks])
            axes[1, col].set_yticks(alpha_ticks, [f'{ALPHAS[k]:.2f}' for k in alpha_ticks])
            axes[1, col].set_xlabel('RMS bond disorder σ')
            if col == 1:
                axes[1, col].tick_params(axis='y', labelleft=True)
                axes[1, col].set_ylabel('Power-law exponent α')
    fig.colorbar(im, ax=axes[0, :], shrink=0.8, label='Late-time return probability')
    fig.colorbar(delta, ax=axes[1, 1:], shrink=0.8, label='Change vs iid bonds')
    fig.suptitle(rf'Matched comparison: $W={W:g}$, $\gamma={GAMMA:g}$, $N={N}$; {REPS} realizations')
    fig.savefig('1D_matched_site_factor_heatmaps_24x24_N100_l_0_0p5_1.png', dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(8, 4), sharex=True, sharey=True,
                             layout='constrained')
    ell0_limit = float(np.abs(difference_from_ell0).max())
    for col, ell in enumerate(LENGTHS[1:]):
        im_ell0 = axes[col].imshow(difference_from_ell0[:, :, col],
                                    origin='lower', aspect='auto', cmap='coolwarm',
                                    norm=TwoSlopeNorm(vmin=-ell0_limit, vcenter=0,
                                                      vmax=ell0_limit))
        axes[col].set_title(rf'$\ell={ell}$ minus $\ell=0$')
        axes[col].set_xticks(sigma_ticks, [f'{SIGMAS[k]:.1f}' for k in sigma_ticks])
        axes[col].set_yticks(alpha_ticks, [f'{ALPHAS[k]:.2f}' for k in alpha_ticks])
        axes[col].set_xlabel('RMS bond disorder σ')
        if col == 0:
            axes[col].set_ylabel('Power-law exponent α')
    fig.colorbar(im_ell0, ax=axes, label='Change vs independent site errors')
    fig.suptitle(rf'Additional site correlation at $W={W:g}$, $\gamma={GAMMA:g}$, $N={N}$')
    fig.savefig('1D_matched_site_factor_vs_ell0_24x24_N100_l_0p5_1.png', dpi=150)
    plt.close(fig)

    np.savez('1D_matched_site_factor_heatmaps_24x24_N100_l_0_0p5_1_data.npz', samples=samples,
             means=means, difference_from_iid=difference_from_iid,
             difference_from_ell0=difference_from_ell0,
             sigmas=SIGMAS, alphas=ALPHAS, lengths=LENGTHS,
             N=N, W=W, gamma=GAMMA, sigma_u=SIGMA_U, reps=REPS)
    print('iid baseline range:', float(means[:, :, 0].min()), float(means[:, :, 0].max()))
    print('site-factor ℓ=0 minus iid range:',
          float(difference_from_iid[:, :, 0].min()),
          float(difference_from_iid[:, :, 0].max()))


if __name__ == '__main__':
    main()
