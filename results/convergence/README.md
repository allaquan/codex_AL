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

One full point from each actual example config was also run with one thread: 1D index 37 (`alpha=1`, `sigma=12`, 16 realizations, 6 models, 128 times) took **1.11 s** and 40 MB maximum resident memory. 2D index 29 (`alpha=1.09`, `sigma=10.91`, 3 realizations, 4 models, 120 times) took **4.74 s** and 136 MB maximum resident memory. The 2D example includes the correlated-site models omitted from the size sweep.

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
