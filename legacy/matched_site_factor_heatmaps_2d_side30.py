"""2D matched iid-bond versus site-factor disorder on a 30x30 open lattice."""

import os

import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed
from matplotlib.colors import TwoSlopeNorm
from threadpoolctl import threadpool_limits


SIDE = 30
COUNT = SIDE * SIDE
W = 30.0
GAMMA = 10.0
SIGMA_U = 0.1
REPS = 3
STARTS_COUNT = 64
SIGMAS = np.linspace(0, 24, 12)
ALPHAS = np.linspace(0, 3, 12)
LENGTHS = [0, 0.5, 1]
TIMES = np.logspace(5, 10, 120)


x, y = np.indices((SIDE, SIDE))
x, y = x.ravel(), y.ravel()
distance_sq = (x[:, None] - x[None, :]) ** 2 + (y[:, None] - y[None, :]) ** 2
distance = np.sqrt(distance_sq.astype(float))
upper = np.triu_indices(COUNT, 1)
pair_r = distance[upper]
starts = np.unique(np.linspace(0, COUNT - 1, STARTS_COUNT).round().astype(int))

# Covariance on the open square lattice. These factors are shared by grid tasks.
field_factors = {}
for ell in LENGTHS[1:]:
    with threadpool_limits(limits=1):
        field_factors[ell] = np.linalg.cholesky(np.exp(-distance / ell))
pair_correlations = {
    ell: (np.zeros_like(pair_r) if ell == 0 else np.exp(-pair_r / ell))
    for ell in LENGTHS
}


def return_plateau(hopping_upper, onsite):
    H = np.zeros((COUNT, COUNT))
    H[upper] = hopping_upper
    H[(upper[1], upper[0])] = hopping_upper
    np.fill_diagonal(H, onsite)
    E, V = np.linalg.eigh(H)
    phases = np.exp(-1j * np.outer(TIMES, E))
    amplitudes = phases @ (np.abs(V[starts, :]) ** 2).T
    curve = np.mean(np.abs(amplitudes) ** 2, axis=1)
    return curve.mean()


def run_point(ai, si):
    alpha, sigma = ALPHAS[ai], SIGMAS[si]
    scale = sigma / pair_r**alpha
    result = np.empty((REPS, 1 + len(LENGTHS)))
    with threadpool_limits(limits=1):
        for rep in range(REPS):
            # Common random numbers across parameters make neighboring grid cells
            # directly comparable and reduce visual Monte Carlo noise.
            rng = np.random.default_rng(np.random.SeedSequence([28421, rep]))
            onsite = rng.uniform(-W / 2, W / 2, COUNT)
            pair_noise = rng.standard_normal(len(pair_r))
            innovations = rng.standard_normal(COUNT)
            result[rep, 0] = return_plateau(-GAMMA + scale * pair_noise, onsite)
            for li, ell in enumerate(LENGTHS, start=1):
                u = SIGMA_U * (innovations if ell == 0
                               else field_factors[ell] @ innovations)
                c = pair_correlations[ell]
                factor = (1 + u[upper[0]]) * (1 + u[upper[1]])
                variance = 2 * SIGMA_U**2 * (1 + c) + SIGMA_U**4 * (1 + c**2)
                eta = (factor - (1 + SIGMA_U**2 * c)) / np.sqrt(variance)
                result[rep, li] = return_plateau(-GAMMA + scale * eta, onsite)
    return ai, si, result


def main():
    cases = Parallel(n_jobs=min(4, os.cpu_count() or 1), backend='loky', batch_size=1)(
        delayed(run_point)(ai, si)
        for ai in range(len(ALPHAS)) for si in range(len(SIGMAS)))
    samples = np.empty((len(ALPHAS), len(SIGMAS), REPS, 1 + len(LENGTHS)))
    for ai, si, result in cases:
        samples[ai, si] = result
    means = samples.mean(axis=2)
    diff_iid = means[:, :, 1:] - means[:, :, [0]]
    diff_ell0 = means[:, :, 2:] - means[:, :, [1]]

    fig, axes = plt.subplots(2, 4, figsize=(16, 8), sharex=True, sharey=True,
                             layout='constrained')
    names = ['iid bonds'] + [f'site factors, ℓ={ell}' for ell in LENGTHS]
    sigma_ticks = np.arange(0, len(SIGMAS), 2)
    alpha_ticks = np.arange(0, len(ALPHAS), 2)
    limit = float(np.abs(diff_iid).max())
    for col, name in enumerate(names):
        im = axes[0, col].imshow(means[:, :, col], origin='lower', aspect='auto',
                                 cmap='viridis', vmin=float(means.min()),
                                 vmax=float(means.max()))
        axes[0, col].set_title(name)
        axes[0, col].set_xticks(sigma_ticks, [f'{SIGMAS[k]:.1f}' for k in sigma_ticks])
        axes[0, col].set_yticks(alpha_ticks, [f'{ALPHAS[k]:.2f}' for k in alpha_ticks])
        axes[0, col].set_xlabel('RMS bond disorder σ')
        if col == 0:
            axes[0, col].set_ylabel('Power-law exponent α')
            axes[1, col].axis('off')
            axes[1, col].text(0.5, 0.5, 'Reference:\niid bonds', ha='center',
                              va='center', fontsize=14,
                              transform=axes[1, col].transAxes)
        else:
            delta = axes[1, col].imshow(diff_iid[:, :, col - 1], origin='lower',
                                         aspect='auto', cmap='coolwarm',
                                         norm=TwoSlopeNorm(vmin=-limit, vcenter=0,
                                                           vmax=limit))
            axes[1, col].set_title(f'{name} − iid bonds')
            axes[1, col].set_xticks(sigma_ticks,
                                    [f'{SIGMAS[k]:.1f}' for k in sigma_ticks])
            axes[1, col].set_yticks(alpha_ticks,
                                    [f'{ALPHAS[k]:.2f}' for k in alpha_ticks])
            axes[1, col].set_xlabel('RMS bond disorder σ')
            if col == 1:
                axes[1, col].tick_params(axis='y', labelleft=True)
                axes[1, col].set_ylabel('Power-law exponent α')
    fig.colorbar(im, ax=axes[0, :], shrink=0.8, label='Late-time return probability')
    fig.colorbar(delta, ax=axes[1, 1:], shrink=0.8, label='Change vs iid bonds')
    fig.suptitle(rf'2D matched comparison: $W={W:g}$, $\gamma={GAMMA:g}$, '
                 rf'$N={SIDE}^2$; {REPS} realizations, {len(starts)} starting sites')
    fig.savefig('2D_matched_site_factor_heatmaps_side30.png', dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(8, 4), sharex=True, sharey=True,
                             layout='constrained')
    limit = float(np.abs(diff_ell0).max())
    for col, ell in enumerate(LENGTHS[1:]):
        im = axes[col].imshow(diff_ell0[:, :, col], origin='lower',
                              aspect='auto', cmap='coolwarm',
                              norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit))
        axes[col].set_title(rf'$\ell={ell}$ minus $\ell=0$')
        axes[col].set_xticks(sigma_ticks, [f'{SIGMAS[k]:.1f}' for k in sigma_ticks])
        axes[col].set_yticks(alpha_ticks, [f'{ALPHAS[k]:.2f}' for k in alpha_ticks])
        axes[col].set_xlabel('RMS bond disorder σ')
        if col == 0:
            axes[col].set_ylabel('Power-law exponent α')
    fig.colorbar(im, ax=axes, label='Change vs independent site errors')
    fig.suptitle(rf'Additional site correlation, $N={SIDE}^2$')
    fig.savefig('2D_matched_site_factor_vs_ell0_side30.png', dpi=150)
    plt.close(fig)

    np.savez('2D_matched_site_factor_heatmaps_side30_data.npz', samples=samples,
             means=means, diff_iid=diff_iid, diff_ell0=diff_ell0,
             sigmas=SIGMAS, alphas=ALPHAS, lengths=LENGTHS,
             side=SIDE, W=W, gamma=GAMMA, sigma_u=SIGMA_U,
             reps=REPS, starts=starts)
    print('Saved 2D heatmaps and data:', means.shape)


if __name__ == '__main__':
    main()
