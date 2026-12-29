"""Single-excitation ion-chain test of spatially correlated site-factor errors."""

import os

import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed
from scipy.stats import t as student_t
from threadpoolctl import threadpool_limits


ALPHA = 1.5
SIGMA_U = 0.10
LENGTHS = [0, 1, 2, 4]  # 0 means independent site errors
SIZES = [64, 128, 256]
REPS = 60
FULL_TIMES = np.logspace(-5, 10, 400)
TAIL_TIMES = np.logspace(5, 10, 160)


def site_errors(innovations, sigma_u, ell):
    """Stationary Gaussian AR(1): Cov(u_i,u_j)=sigma_u**2 exp(-|i-j|/ell)."""
    if ell == 0:
        return sigma_u * innovations
    a = np.exp(-1 / ell)
    u = np.empty(len(innovations))
    u[0] = sigma_u * innovations[0]
    for i in range(1, len(u)):
        u[i] = a * u[i - 1] + sigma_u * np.sqrt(1 - a * a) * innovations[i]
    return u


def run_rep(N, rep, sigma_u=SIGMA_U):
    rng = np.random.default_rng(np.random.SeedSequence([45321, N, rep]))
    innovations = rng.standard_normal(N)
    sites = np.arange(N)
    distance = np.abs(sites[:, None] - sites[None, :])
    distance[distance == 0] = 1
    ideal = distance.astype(float) ** (-ALPHA)
    np.fill_diagonal(ideal, 0)
    upper = np.triu_indices(N, 1)
    ideal_upper = ideal[upper]
    times = FULL_TIMES if N == 128 else TAIL_TIMES
    curves = []
    fitted_scales = []
    with threadpool_limits(limits=1):
        for ell in LENGTHS:
            u = site_errors(innovations, sigma_u, ell)
            couplings = ideal * np.outer(1 + u, 1 + u)
            # Least-squares global J, fitted separately for each realization.
            J_fit = np.dot(ideal_upper, couplings[upper]) / np.dot(ideal_upper, ideal_upper)
            fitted_scales.append(J_fit)
            H = couplings / J_fit
            E, V = np.linalg.eigh(H)
            weights = np.abs(V) ** 2
            phases = np.exp(-1j * np.outer(times, E))
            amplitudes = phases @ weights.T
            curves.append(np.mean(np.abs(amplitudes) ** 2, axis=1))
    curves = np.array(curves)
    tail = curves[:, times >= 1e5]
    half = tail.shape[1] // 2
    if np.any(np.abs(tail[:, :half].mean(axis=1) - tail[:, half:].mean(axis=1)) > 0.05):
        raise ValueError('Late-time curve did not settle')
    return N, rep, tail.mean(axis=1), curves if N == 128 else None, fitted_scales


def interval(values):
    values = np.asarray(values)
    mean = values.mean()
    half = student_t.ppf(0.975, len(values) - 1) * values.std(ddof=1) / np.sqrt(len(values))
    return mean, mean - half, mean + half


def main():
    results = Parallel(n_jobs=min(4, os.cpu_count() or 1), backend='loky')(
        delayed(run_rep)(N, rep) for N in SIZES for rep in range(REPS))
    plateau = np.empty((len(SIZES), REPS, len(LENGTHS)))
    J_fit = np.empty_like(plateau)
    full_curves = np.empty((REPS, len(LENGTHS), len(FULL_TIMES)))
    for N, rep, means, curves, scales in results:
        ni = SIZES.index(N)
        plateau[ni, rep] = means
        J_fit[ni, rep] = scales
        if N == 128:
            full_curves[rep] = curves

    weak_results = Parallel(n_jobs=min(4, os.cpu_count() or 1), backend='loky')(
        delayed(run_rep)(128, 1000 + rep, 0.05) for rep in range(REPS))
    weak_plateau = np.array([result[2] for result in weak_results])

    fig, axes = plt.subplots(1, 3, figsize=(15, 4), layout='constrained')
    for li, ell in enumerate(LENGTHS):
        label = 'independent sites' if ell == 0 else rf'$\ell={ell}$'
        axes[0].plot(FULL_TIMES, full_curves[:, li].mean(axis=0), label=label, linewidth=1)
    axes[0].set(xscale='log', xlabel='time', ylabel='Mean return probability',
                title=r'Time evolution ($N=128$)')
    axes[0].legend()

    for ni, N in enumerate(SIZES):
        centers, low, high = [], [], []
        delta_centers, delta_low, delta_high = [], [], []
        for li in range(len(LENGTHS)):
            m, lo, hi = interval(plateau[ni, :, li])
            centers.append(m); low.append(m - lo); high.append(hi - m)
            d, dlo, dhi = interval(plateau[ni, :, li] - plateau[ni, :, 0])
            delta_centers.append(d); delta_low.append(d - dlo); delta_high.append(dhi - d)
        axes[1].errorbar(LENGTHS, centers, yerr=[low, high], marker='o', capsize=3, label=f'N={N}')
        axes[2].errorbar(LENGTHS, delta_centers, yerr=[delta_low, delta_high],
                         marker='o', capsize=3, label=f'N={N}')
    axes[1].set(xlabel='Site-error correlation length ℓ', ylabel='Late-time return probability',
                title='Mean and 95% CI')
    axes[1].legend()
    axes[2].axhline(0, color='black', linewidth=0.8)
    axes[2].set(xlabel='Site-error correlation length ℓ',
                ylabel='Change vs independent sites', title='Paired difference and 95% CI')
    axes[2].legend()
    fig.suptitle(rf'Site-factor disorder: $\sigma_u={SIGMA_U}$, $\alpha={ALPHA}$; global $J$ fitted')
    fig.savefig('1D_site_factor_correlation.png', dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4), layout='constrained')
    for sigma_u, values in [(0.05, weak_plateau), (SIGMA_U, plateau[1])]:
        centers, low, high = [], [], []
        for li in range(len(LENGTHS)):
            m, lo, hi = interval(values[:, li] - values[:, 0])
            centers.append(m); low.append(m - lo); high.append(hi - m)
        ax.errorbar(LENGTHS, centers, yerr=[low, high], marker='o', capsize=3,
                    label=rf'$\sigma_u={sigma_u:g}$')
    ax.axhline(0, color='black', linewidth=0.8)
    ax.set(xlabel='Site-error correlation length ℓ',
           ylabel='Change in late-time return vs independent sites',
           title=r'Weak-error check ($N=128$, $\alpha=1.5$)')
    ax.legend()
    fig.savefig('1D_site_factor_weak_error.png', dpi=160)
    plt.close(fig)

    np.savez('1D_site_factor_correlation_data.npz', plateau=plateau,
             weak_plateau=weak_plateau,
             J_fit=J_fit, full_curves=full_curves, full_times=FULL_TIMES,
             sizes=SIZES, lengths=LENGTHS, alpha=ALPHA, sigma_u=SIGMA_U)
    for ni, N in enumerate(SIZES):
        base = plateau[ni, :, 0]
        for li, ell in enumerate(LENGTHS[1:], start=1):
            m, lo, hi = interval(plateau[ni, :, li] - base)
            print(f'N={N}, ell={ell}: independent={base.mean():.5f}, '
                  f'correlated={plateau[ni, :, li].mean():.5f}, '
                  f'difference={m:.5f}, 95% CI=[{lo:.5f}, {hi:.5f}]')
    print('Fitted J range:', float(J_fit.min()), float(J_fit.max()))
    for li, ell in enumerate(LENGTHS[1:], start=1):
        m, lo, hi = interval(weak_plateau[:, li] - weak_plateau[:, 0])
        print(f'sigma_u=0.05, N=128, ell={ell}: difference={m:.5f}, '
              f'95% CI=[{lo:.5f}, {hi:.5f}]')


if __name__ == '__main__':
    main()
