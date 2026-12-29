# Login-node convergence probe

Run on `login02` with one BLAS thread. These are exploratory measurements at selected parameter points, not a 1% convergence certificate for the whole grid. Raw data and the probe script stay local in this folder.

## Definitions and setup

- The simulated time range is **10^5 to 10^10** in the Hamiltonian's units (hbar = 1), with logarithmically spaced samples. This is distinct from elapsed computation time.
- Retained-site probability is the mean of `|<s|exp(-iHt)|s>|^2` over selected starting sites, log-spaced times, and disorder realizations, matching `cluster/scan.py`.
- Eigenstate participation ratio is `PR_n = 1 / sum_i |v_in|^4`. Reported `PR/N` is the arithmetic mean over all eigenstates of `PR_n/N` for size comparisons. PR uses neither time samples nor starting-site samples.
- Physics parameters: `W=30`, `gamma=10`, `J=0`, `sigma_u=0.1`; 1D `alpha=1`, `sigma=12`; 2D `alpha=1.09`, `sigma=10.91`. Models tested: independent bond disorder (`iid`, q=0) and independent site-factor disorder (`site_ell0`, q=1, ell=0). The 1D geometry is a periodic ring; 2D is an open square.
- 1D uses 16 realizations per size and model; 2D uses 8. Each row's runtime is **mean elapsed seconds per realization and model**, including matrix construction, diagonalization, and return-probability evaluation at 120, 240, and 480 times. The requested 128-site and 30x30 cases were also rerun with 960 times; those longer runtimes are shown separately below.

## Size sweep and calculation times

`P` uses 480 time samples and all sites in 1D, or 64 evenly spaced starting sites in 2D. The listed `N` is the total number of sites.

| Dimension | Size | N | Model | PR/N | P | Seconds per draw | Draws |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 1D | 64 | 64 | iid | 0.22994 | 0.08538 | 0.012 | 16 |
| 1D | 64 | 64 | site_ell0 | 0.13331 | 0.18806 | 0.011 | 16 |
| 1D | 128 | 128 | iid | 0.17492 | 0.05993 | 0.040 | 16 |
| 1D | 128 | 128 | site_ell0 | 0.08376 | 0.16314 | 0.040 | 16 |
| 1D | 256 | 256 | iid | 0.13738 | 0.04088 | 0.107 | 16 |
| 1D | 256 | 256 | site_ell0 | 0.04703 | 0.15890 | 0.104 | 16 |
| 1D | 512 | 512 | iid | 0.10778 | 0.02896 | 0.307 | 16 |
| 1D | 512 | 512 | site_ell0 | 0.02682 | 0.15169 | 0.302 | 16 |
| 2D | 16x16 | 256 | iid | 0.29004 | 0.01439 | 0.076 | 8 |
| 2D | 16x16 | 256 | site_ell0 | 0.09235 | 0.07430 | 0.075 | 8 |
| 2D | 24x24 | 576 | iid | 0.28937 | 0.00638 | 0.235 | 8 |
| 2D | 24x24 | 576 | site_ell0 | 0.06297 | 0.04899 | 0.233 | 8 |
| 2D | 30x30 | 900 | iid | 0.29026 | 0.00397 | 0.538 | 8 |
| 2D | 30x30 | 900 | site_ell0 | 0.05195 | 0.04066 | 0.524 | 8 |
| 2D | 40x40 | 1600 | iid | 0.29268 | 0.00226 | 2.059 | 8 |
| 2D | 40x40 | 1600 | site_ell0 | 0.04046 | 0.03518 | 2.024 | 8 |

At the requested sizes, adding 960 time samples raised the per-draw elapsed time to 0.070 s (1D iid), 0.068 s (1D site_ell0), 0.749 s (2D iid), and 0.729 s (2D site_ell0). The eigensolver portion alone averaged 0.004 s for 1D 128 and about 0.31 s for 2D 30x30.

One full point from each original example config was also run with one thread: 1D index 37 (`alpha=1`, `sigma=12`, 16 realizations, 6 models, 128 times) took **1.11 s** and 40 MB maximum resident memory. 2D index 29 (`alpha=1.09`, `sigma=10.91`, 3 realizations, 4 models, 120 times) took **4.74 s** and 136 MB maximum resident memory. The 2D example includes the correlated-site models omitted from the size sweep. The example configs were subsequently raised to the 3% sampling settings described below.

## Parameter checks at requested sizes

Relative changes below use the larger sample count as reference and average across the available disorder draws. Agreement of two sample counts does not by itself establish statistical convergence.

| Case | 120 vs 960 times | 240 vs 960 times | 480 vs 960 times | Realization mean SEM for P |
| --- | ---: | ---: | ---: | ---: |
| 1D 128 iid, all sites | +0.01% | -0.10% | -0.10% | 1.80% |
| 1D 128 site_ell0, all sites | +0.05% | +0.17% | -0.03% | 2.13% |
| 2D 30x30 iid, 64 sites | -1.29% | +0.09% | -1.22% | 1.13% |
| 2D 30x30 site_ell0, 64 sites | -0.62% | +0.10% | +0.04% | 4.81% |

At 1D 128 and 960 times, 64 evenly spaced starting sites differed from all 128 by +0.40% (iid) and -0.73% (site_ell0). At 2D 30x30 and 240 times, the following starting-site differences were measured against all 900 sites:

| Starting sites | iid | site_ell0 |
| ---: | ---: | ---: |
| 16 | +7.80% | +25.72% |
| 32 | +2.68% | -5.83% |
| 64 | +0.32% | -4.97% |
| 128 | +1.99% | +5.69% |
| 256 | -1.04% | -1.96% |
| 512 | -0.14% | -1.22% |
| 900 | 0% | 0% |

The 2D site selection uses the scan's deterministic evenly spaced indices. Its error is nonmonotonic, so doubling from 64 to 128 is not guaranteed to improve the estimate.

## Conclusions at a 1% change threshold

- **Time samples:** The *averaged* 1D 128-site results agree within 1% from 120 through 960 samples at this point. In 2D, 240 agrees with 960 within 1% for both tested models, but the iid 480 result differs by 1.22%; the nonmonotonic behavior prevents a robust 1% recommendation from these few tests. Individual realization differences can exceed 1% even where ensemble means agree.
- **Starting sites:** At the tested 1D 128-site point, 64 sites agree with all sites within 1%. For the 2D site-factor model, even 512 evenly spaced sites differed from all 900 by 1.22% at 240 times; use all sites to meet the observed 1% criterion at this point, or redesign the site sampling and verify it.
- **Realizations:** Current sample counts do not establish a 1% ensemble mean. As a rough extrapolation from observed variance, a 95% confidence half-width of 1% of the mean P would need about 200 (1D iid), 280 (1D site_ell0), 40 (2D iid), or 710 (2D site_ell0) independent realizations at the requested sizes and site counts. These estimates assume similar variance at larger sample counts and do not address other parameter points.
- **Size:** The requested sizes are not converged to 1% for P across the tested size steps. From 128 to 256 sites in 1D, P changed by -31.8% (iid) or -2.6% (site_ell0). From 30x30 to 40x40 in 2D, P changed by -43.0% (iid) or -13.5% (site_ell0). For iid 2D, PR/N was comparatively stable (+0.83% from 30x30 to 40x40), while site_ell0 PR/N changed -22.1%. A decreasing raw P for an extended state is expected and should be interpreted as finite-size scaling rather than a numerical failure.

These results cover two disorder models at one `(alpha, sigma)` point per dimension. They do not certify the full grid or the correlated `ell>0` models. Login-node timings are indicative only; compute-node speed and shared-node load can differ.

## Follow-up: 3% sampling check

At the same representative points, the updated example settings use **40 realizations and 240 log-spaced time samples**. The 1D example uses all 128 starting sites; the 2D example uses all 900. A full point with all models took **3.10 s** in 1D and **73.46 s** in 2D on this login node. Maximum resident memory was about 42 MB and 145 MB, respectively.

For retained-site probability, approximate 95% confidence half-widths from the 40 realization samples were **1.84–2.26%** across all six 1D models and **0.71–1.64%** across all four 2D models. For PR/N, separate probes of iid and `site_ell0` gave half-widths below 1.8% at the requested sizes. At 2D 30x30, 240 versus 960 time samples differed by -0.57% (iid) and +0.03% (`site_ell0`) with 256 starting sites; paired 95% intervals for those differences stayed within 3%. Using all sites removes starting-site sampling error. These checks concern sampling at the selected points; physical size trends remain as described above.

## Requested size and cost comparison

The following single-core probes used `alpha=1, sigma=12` in 1D or `alpha=1.09, sigma=10.91` in 2D, 240 time samples, and iid or `site_ell0`. The 1D probes averaged all sites. The 2D 50x50 probe averaged 64 sites. Error columns are approximate 95% half-widths **as a percentage of the ensemble mean** from the listed realization count, not errors relative to an infinite lattice. Runtime is per realization and model, including diagonalization and return probability.

| Size | Draws/model | P error: iid / site | PR/N error: iid / site | Time/draw: iid / site | Peak memory |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1D 200 | 16 | 2.62% / 2.17% | 1.82% / 1.84% | 0.03 / 0.03 s | 42 MB |
| 1D 500 | 16 | 2.84% / 2.24% | 1.26% / 1.84% | 0.14 / 0.14 s | 60 MB |
| 1D 1000 | 16 | 2.16% / 1.38% | 1.34% / 1.46% | 0.63 / 0.62 s | 123 MB |
| 2D 50x50 | 8 | 1.81% / 8.43% | 0.15% / 1.06% | 6.30 / 6.18 s | 457 MB (iid) |
| 2D 80x80 | projected | ~0.8% / ~3.8%* | ~0.07% / ~0.47%* | ~106 s | ~3 GB* |
| 2D 100x100 | projected | ~0.8% / ~3.8%* | ~0.07% / ~0.47%* | ~403 s | ~7.3 GB* |

`*` The 80x80 and 100x100 estimates were **not measured**. Runtime uses the measured 50x50 cost scaled by the cube of site count; memory uses the square of site count. Projected error assumes 40 realizations and the same relative realization variance as the 50x50, 64-site probe. Actual errors could differ, especially for the site-factor model. The memory projection is for the simple iid probe; the full correlated-site scan stores extra matrices and can exceed the default 8 GB at large sizes.

Finite-size changes were still large: from 1D 200 to 500, P changed -38.1% (iid) and -4.6% (`site_ell0`); from 500 to 1000 it changed -27.7% and -1.2%. From 2D 40x40 to 50x50, P changed -36.8% and -18.6%. PR/N in iid 2D changed only +0.79% from 40x40 to 50x50, while `site_ell0` PR/N changed -18.2%. No finite-size error is claimed for the `sigma>0` models at 80x80 or 100x100 without calculations at those sizes.

## Uniform hopping with no bond disorder: size comparison

This separate reference sets `W=30`, `gamma=10`, `J=0`, and **`sigma=0`**. Onsite disorder remains. It uses 16 matched onsite draws at every size, 240 log-spaced times from `10^5` to `10^10`, all starting sites in 1D, and 64 evenly spaced starting sites in 2D. PR is the mean unnormalized eigenstate participation ratio. Relative changes compare each row with the preceding size in the same dimension.

| Dimension | Size | Retained P | P change | Mean PR | PR change |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1D | 128 | 0.43867 | — | 3.711 | — |
| 1D | 200 | 0.43833 | -0.08% | 3.755 | +1.18% |
| 1D | 500 | 0.44038 | +0.47% | 3.776 | +0.55% |
| 1D | 1000 | 0.44183 | +0.33% | 3.776 | 0.00% |
| 2D | 20x20 | 0.43637 | — | 3.782 | — |
| 2D | 30x30 | 0.44742 | +2.53% | 3.771 | -0.27% |
| 2D | 50x50 | 0.44339 | -0.90% | 3.790 | +0.51% |
| 2D | 80x80 | 0.44080 | -0.58% | 3.791 | +0.02% |
| 2D | 100x100 | 0.43555 | -1.19% | 3.792 | +0.03% |

Directly comparing 20x20 with 50x50 gives **+1.61% in P** and **+0.23% in PR**. The paired 95% uncertainty for that P difference is about ±2.82 percentage points, so the observed means are close but do not firmly establish a less-than-3% size difference. At `sigma=0`, the hopping has no distance dependence; the 2D shape affects this calculation through the number and selection of sites. The 80x80 and 100x100 reference values used the exact rank-one eigenproblem, validated against dense diagonalization through 50x50 (PR agreement to numerical precision; P difference below `10^-6`). These small size differences apply to this zero-bond-disorder reference, not to the `sigma>0` models above.
