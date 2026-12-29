"""Test whether late-time survival distinguishes spatially correlated bond noise."""

import os

import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import t as student_t
from threadpoolctl import threadpool_limits


W = 30.0
GAMMA = 10.0
N_SCAN = 128
SIGMAS = np.array([2, 4, 8, 16], dtype=float)
ALPHAS = np.array([0, 0.5, 1, 1.5, 2, 3], dtype=float)
SCAN_REPS = 20
CONFIRM_REPS = 40
N_CONFIRM = [64, 128, 256]
SIGMA_CONFIRM = 16.0
ALPHA_CONFIRM = 1.5
RHOS = [0.0, 0.5, 1.0]
TAIL_TIMES = np.logspace(5, 10, 160)
FULL_TIMES = np.logspace(-5, 10, 400)


def distances(N):
    sites = np.arange(N)
    direct = np.abs(sites[:, None] - sites[None, :])
    return np.minimum(direct, N - direct)


def paired_curves(N, sigma, alpha, seed, times, rhos):
    """Share onsite values and base Gaussian draws across correlation levels."""
    rng = np.random.default_rng(seed)
    ring_distance = distances(N)
    upper = np.triu_indices(N, 1)
    r = ring_distance[upper]
    onsite = rng.uniform(-W / 2, W / 2, N)
    pair_noise = rng.standard_normal(len(r))
    distance_noise = rng.standard_normal(N // 2 + 1)
    curves = []
    with threadpool_limits(limits=1):
        for rho in rhos:
            # Each bond has variance 1; distinct bonds of the same length
            # have correlation rho. rho=0 is independent pair noise.
            eta = np.sqrt(1 - rho) * pair_noise + np.sqrt(rho) * distance_noise[r]
            H = np.zeros((N, N))
            H[upper] = -GAMMA + sigma * eta / r**alpha
            H[(upper[1], upper[0])] = H[upper]
            np.fill_diagonal(H, onsite)
            E, V = np.linalg.eigh(H)
            phases = np.exp(-1j * np.outer(times, E))
            weights = np.abs(V) ** 2
            amplitudes = phases @ weights.T
            curves.append(np.mean(np.abs(amplitudes) ** 2, axis=1))
    return np.array(curves)


def checked_tail(curve, times):
    tail = curve[times >= 1e5]
    half = len(tail) // 2
    if abs(tail[:half].mean() - tail[half:].mean()) > 0.05:
        raise ValueError('Late-time curve did not settle')
    return tail.mean()


def scan_case(ai, si):
    sigma, alpha = SIGMAS[si], ALPHAS[ai]
    values = np.empty((SCAN_REPS, 2))
    for rep in range(SCAN_REPS):
        seed = np.random.SeedSequence([1701, ai, si, rep])
        curves = paired_curves(N_SCAN, sigma, alpha, seed, TAIL_TIMES, [0.0, 1.0])
        values[rep] = [checked_tail(curve, TAIL_TIMES) for curve in curves]
    return ai, si, values


def confirm_case(N, rep):
    # Fresh seed family, separate from the exploratory scan.
    seed = np.random.SeedSequence([9207, N, rep])
    times = FULL_TIMES if N == 128 else TAIL_TIMES
    curves = paired_curves(N, SIGMA_CONFIRM, ALPHA_CONFIRM, seed, times, RHOS)
    values = np.array([checked_tail(curve, times) for curve in curves])
    return N, rep, values, curves if N == 128 else None


def mean_ci(values):
    values = np.asarray(values)
    mean = values.mean()
    sem = values.std(ddof=1) / np.sqrt(len(values))
    half_width = student_t.ppf(0.975, len(values) - 1) * sem
    return mean, mean - half_width, mean + half_width


def main():
    workers = min(4, os.cpu_count() or 1)
    scan_results = Parallel(n_jobs=workers, backend='loky')(
        delayed(scan_case)(ai, si)
        for ai in range(len(ALPHAS)) for si in range(len(SIGMAS)))
    scan = np.empty((len(ALPHAS), len(SIGMAS), SCAN_REPS, 2))
    for ai, si, values in scan_results:
        scan[ai, si] = values
    means = scan.mean(axis=2)
    difference = means[:, :, 1] - means[:, :, 0]

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.3), layout='constrained')
    common_max = means.max()
    for k, title in enumerate(['Independent bonds (ρ=0)', 'Same-distance correlation (ρ=1)']):
        im = axes[k].imshow(means[:, :, k], origin='lower', aspect='auto',
                            cmap='viridis', vmin=0, vmax=common_max)
        axes[k].set_title(title)
    fig.colorbar(im, ax=axes[:2], label='Late-time mean survival')
    limit = np.max(np.abs(difference))
    im_delta = axes[2].imshow(difference, origin='lower', aspect='auto', cmap='coolwarm',
                              norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit))
    axes[2].set_title('Correlated − independent')
    fig.colorbar(im_delta, ax=axes[2], label='Difference')
    for ax in axes:
        ax.set_xticks(np.arange(len(SIGMAS)), [f'{x:g}' for x in SIGMAS])
        ax.set_yticks(np.arange(len(ALPHAS)), [f'{x:g}' for x in ALPHAS])
        ax.set(xlabel='RMS disorder σ', ylabel='Decay exponent α')
    fig.savefig('1D_correlation_heatmaps.png', dpi=160)
    plt.close(fig)

    confirm_results = Parallel(n_jobs=workers, backend='loky')(
        delayed(confirm_case)(N, rep)
        for N in N_CONFIRM for rep in range(CONFIRM_REPS))
    confirm = np.empty((len(N_CONFIRM), CONFIRM_REPS, len(RHOS)))
    full_curves = np.empty((CONFIRM_REPS, len(RHOS), len(FULL_TIMES)))
    for N, rep, values, curves in confirm_results:
        confirm[N_CONFIRM.index(N), rep] = values
        if N == 128:
            full_curves[rep] = curves

    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout='constrained')
    for k, rho in enumerate(RHOS):
        axes[0].plot(FULL_TIMES, full_curves[:, k].mean(axis=0),
                     label=rf'$\rho={rho:g}$', linewidth=1)
    axes[0].set(xscale='log', xlabel='time', ylabel='Mean survival probability',
                title=r'Confirmed time curves ($N=128$)')
    axes[0].legend()
    for ni, N in enumerate(N_CONFIRM):
        paired_diff = confirm[ni, :, :] - confirm[ni, :, 0, None]
        centers, low, high = [], [], []
        for k in range(len(RHOS)):
            m, lo, hi = mean_ci(paired_diff[:, k])
            centers.append(m); low.append(m - lo); high.append(hi - m)
        axes[1].errorbar(RHOS, centers, yerr=[low, high], marker='o',
                         capsize=3, label=f'N={N}')
    axes[1].axhline(0, color='black', linewidth=0.8)
    axes[1].set(xlabel='Same-distance bond correlation ρ',
                ylabel='Change in late-time survival vs ρ=0',
                title='Paired mean difference and 95% CI')
    axes[1].legend()
    fig.savefig('1D_correlation_confirmation.png', dpi=160)
    plt.close(fig)

    np.savez('1D_correlation_test_data.npz', scan=scan, confirm=confirm,
             full_curves=full_curves, full_times=FULL_TIMES,
             sigmas=SIGMAS, alphas=ALPHAS, rhos=RHOS,
             n_confirm=N_CONFIRM, sigma_confirm=SIGMA_CONFIRM,
             alpha_confirm=ALPHA_CONFIRM, W=W, gamma=GAMMA)
    for ni, N in enumerate(N_CONFIRM):
        independent = confirm[ni, :, 0]
        correlated = confirm[ni, :, -1]
        delta = correlated - independent
        m, lo, hi = mean_ci(delta)
        print(f'N={N}: iid={independent.mean():.5f}, correlated={correlated.mean():.5f}, '
              f'difference={m:.5f}, 95% CI=[{lo:.5f}, {hi:.5f}]')
    print('Largest scan difference:', float(difference.min()), float(difference.max()))


if __name__ == '__main__':
    main()
