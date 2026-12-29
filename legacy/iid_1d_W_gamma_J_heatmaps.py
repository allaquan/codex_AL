"""Independent-bond 1D survival heatmaps across W, gamma, and J."""

import os

import matplotlib.pyplot as plt
import numpy as np
from joblib import Parallel, delayed
from matplotlib.colors import LogNorm
from threadpoolctl import threadpool_limits


N = 128
W_VALUES = np.array([10.0, 30.0, 60.0])
GAMMA_VALUES = np.array([0.0, 10.0])
J_VALUES = np.array([0.0, 10.0])
ALPHAS = np.array([0, 0.5, 1, 1.5, 2, 3], dtype=float)
SIGMAS = np.array([0, 2, 4, 8, 16, 24], dtype=float)
REPS = 4
TIMES = np.logspace(5, 10, 128)


sites = np.arange(N)
direct = np.abs(sites[:, None] - sites[None, :])
distance = np.minimum(direct, N - direct)
upper = np.triu_indices(N, 1)
pair_r = distance[upper]


def return_plateau(hopping_upper, onsite):
    H = np.zeros((N, N))
    H[upper] = hopping_upper
    H[(upper[1], upper[0])] = hopping_upper
    np.fill_diagonal(H, onsite)
    E, V = np.linalg.eigh(H)
    phases = np.exp(-1j * np.outer(TIMES, E))
    amplitudes = phases @ (np.abs(V) ** 2).T
    curve = np.mean(np.abs(amplitudes) ** 2, axis=1)
    return curve


def run_panel(wi, gi, ji):
    W, gamma, J = W_VALUES[wi], GAMMA_VALUES[gi], J_VALUES[ji]
    panel = np.empty((len(ALPHAS), len(SIGMAS)))
    with threadpool_limits(limits=1):
        for ai, alpha in enumerate(ALPHAS):
            decay = pair_r**(-alpha)
            for si, sigma in enumerate(SIGMAS):
                curves = []
                for rep in range(REPS):
                    # Common draws across parameters sharpen comparisons;
                    # each unordered bond still has an independent xi_ij.
                    rng = np.random.default_rng(np.random.SeedSequence([81931, rep]))
                    onsite = W * rng.uniform(-0.5, 0.5, N)
                    xi = rng.standard_normal(len(pair_r))
                    hopping = -gamma - J * decay + sigma * decay * xi
                    curves.append(return_plateau(hopping, onsite))
                mean_curve = np.mean(curves, axis=0)
                half = len(mean_curve) // 2
                if abs(mean_curve[:half].mean() - mean_curve[half:].mean()) > 0.05:
                    raise ValueError('Late-time curve did not settle')
                panel[ai, si] = mean_curve.mean()
    return wi, gi, ji, panel


def main():
    cases = Parallel(n_jobs=min(4, os.cpu_count() or 1), backend='loky')(
        delayed(run_panel)(wi, gi, ji)
        for wi in range(len(W_VALUES))
        for gi in range(len(GAMMA_VALUES))
        for ji in range(len(J_VALUES)))
    maps = np.empty((len(W_VALUES), len(GAMMA_VALUES), len(J_VALUES),
                     len(ALPHAS), len(SIGMAS)))
    for wi, gi, ji, panel in cases:
        maps[wi, gi, ji] = panel

    fig, axes = plt.subplots(len(W_VALUES), 4, figsize=(14, 10),
                             sharex=True, sharey=True, layout='constrained')
    norm = LogNorm(vmin=0.01, vmax=1.0, clip=True)
    for wi, W in enumerate(W_VALUES):
        for gi, gamma in enumerate(GAMMA_VALUES):
            for ji, J in enumerate(J_VALUES):
                col = gi * len(J_VALUES) + ji
                ax = axes[wi, col]
                im = ax.imshow(maps[wi, gi, ji], origin='lower', aspect='auto',
                               cmap='viridis', norm=norm)
                ax.set_title(rf'$W={W:g},\ \gamma={gamma:g},\ J={J:g}$')
                ax.set_xticks(np.arange(len(SIGMAS)), [f'{x:g}' for x in SIGMAS])
                ax.set_yticks(np.arange(len(ALPHAS)), [f'{x:g}' for x in ALPHAS])
                if wi == len(W_VALUES) - 1:
                    ax.set_xlabel(r'RMS bond disorder $\sigma$')
                if col == 0:
                    ax.set_ylabel(r'Power-law exponent $\alpha$')
    bar = fig.colorbar(im, ax=axes, shrink=0.8,
                       ticks=[0.01, 0.03, 0.1, 0.3, 1])
    bar.ax.set_yticklabels(['1%', '3%', '10%', '30%', '100%'])
    bar.set_label('Late-time return probability (log scale)')
    fig.suptitle(rf'Iid bond noise only, $N={N}$; {REPS} realizations per point')
    fig.savefig('1D_iid_W_gamma_J_heatmaps_N128.png', dpi=160)
    plt.close(fig)

    np.savez('1D_iid_W_gamma_J_heatmaps_N128_data.npz', maps=maps,
             W_values=W_VALUES, gamma_values=GAMMA_VALUES, J_values=J_VALUES,
             alphas=ALPHAS, sigmas=SIGMAS, N=N, reps=REPS, times=TIMES)
    print('Saved', maps.shape, 'range', float(maps.min()), float(maps.max()))


if __name__ == '__main__':
    main()
