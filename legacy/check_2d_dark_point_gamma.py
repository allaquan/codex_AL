"""Paired gamma sweep at the darkest iid-bond point of the 2D heatmap."""

import numpy as np
import matplotlib.pyplot as plt
from joblib import Parallel, delayed
from scipy.stats import t as student_t
from threadpoolctl import threadpool_limits

import matched_site_factor_heatmaps_2d_side30 as model


GRID = np.load('2D_matched_site_factor_heatmaps_side30_data.npz')
row, col = np.unravel_index(np.argmin(GRID['means'][:, 1:, 0]),
                            GRID['means'][:, 1:, 0].shape)
col += 1  # skip zero RMS disorder when choosing a dark point
ALPHA = float(GRID['alphas'][row])
SIGMA = float(GRID['sigmas'][col])
GAMMA_VALUES = np.array([0.0, 1.0, 2.0, 5.0, 10.0])
REPS = 24
NAMES = ['iid bonds', 'site ℓ=0', 'site ℓ=0.5', 'site ℓ=1']


def trial(rep):
    rng = np.random.default_rng(np.random.SeedSequence([77913, rep]))
    onsite_unit = rng.uniform(-0.5, 0.5, model.COUNT)
    pair_noise = rng.standard_normal(len(model.pair_r))
    innovations = rng.standard_normal(model.COUNT)
    scale = SIGMA / model.pair_r**ALPHA
    noise_components = [scale * pair_noise]
    for ell in model.LENGTHS:
        u = model.SIGMA_U * (innovations if ell == 0
                             else model.field_factors[ell] @ innovations)
        c = model.pair_correlations[ell]
        factor = (1 + u[model.upper[0]]) * (1 + u[model.upper[1]])
        variance = 2 * model.SIGMA_U**2 * (1 + c) + model.SIGMA_U**4 * (1 + c**2)
        eta = (factor - (1 + model.SIGMA_U**2 * c)) / np.sqrt(variance)
        noise_components.append(scale * eta)
    values = np.empty((len(GAMMA_VALUES), len(noise_components)))
    with threadpool_limits(limits=1):
        for gi, gamma in enumerate(GAMMA_VALUES):
            for mi, noise in enumerate(noise_components):
                values[gi, mi] = model.return_plateau(-gamma + noise,
                                                      model.W * onsite_unit)
    return values


def main():
    values = np.array(Parallel(n_jobs=4, backend='loky')(
        delayed(trial)(rep) for rep in range(REPS)))
    means = values.mean(axis=0)
    fig, ax = plt.subplots(figsize=(7, 4), layout='constrained')
    for mi, name in enumerate(NAMES):
        y = means[:, mi]
        sem = values[:, :, mi].std(axis=0, ddof=1) / np.sqrt(REPS)
        ci = student_t.ppf(0.975, REPS - 1) * sem
        ax.errorbar(GAMMA_VALUES, y, yerr=ci, marker='o', capsize=3, label=name)
    ax.set(xlabel='Uniform hopping γ', ylabel='Late-time return probability',
           yscale='log', ylim=(0.002, 1.1),
           title=rf'Dark 2D point: $\alpha={ALPHA:.3f}$, $\sigma={SIGMA:.3f}$')
    ax.legend()
    fig.savefig('2D_dark_point_gamma_check.png', dpi=160)
    plt.close(fig)
    np.savez('2D_dark_point_gamma_check_data.npz', values=values, means=means,
             gamma_values=GAMMA_VALUES, alpha=ALPHA, sigma=SIGMA, model_names=NAMES)
    for mi, name in enumerate(NAMES):
        base = means[-1, mi]
        print(name, 'means', np.round(means[:, mi], 6),
              'gamma0/gamma10', round(means[0, mi] / base, 3),
              'gamma5/gamma10', round(means[3, mi] / base, 3))


if __name__ == '__main__':
    main()
