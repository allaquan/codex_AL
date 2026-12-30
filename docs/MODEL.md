# Mathematical model

For sites `i != j`, the current grid runner uses

\[
H_{ii}=\epsilon_i,\qquad \epsilon_i\sim\mathrm{Uniform}(-W/2,W/2),
\]
\[
H_{ij}=-\gamma-\frac{J}{r_{ij}^{\alpha}}
       +\frac{\sigma}{r_{ij}^{\alpha}}\eta_{ij}(q,\ell),
\]
\[
\eta_{ij}=\cos(\pi q/2)\,\xi_{ij}
           +\sin(\pi q/2)\,\zeta_{ij}(\ell),
\qquad \xi_{ij}=\xi_{ji}\sim\mathcal N(0,1)
\]
with independent `xi` for distinct unordered bonds. The two sources `xi` and `zeta` are independent. The coefficient choice keeps unit variance for each bond at every `q`.

For the site-factor source, draw a static Gaussian field with

\[
\mathbb E[u_i]=0,\qquad
\operatorname{Cov}(u_i,u_j)=\sigma_u^2\exp(-r_{ij}/\ell)\quad(\ell>0).
\]
At `ell=0`, the `u_i` are independent. With `c_ij=exp(-r_ij/ell)` for positive `ell`, and `c_ij=0` for `ell=0`, the exact centered, standardized site factor is

\[
\zeta_{ij}(\ell)=
\frac{(1+u_i)(1+u_j)-(1+\sigma_u^2c_{ij})}
{\sqrt{2\sigma_u^2(1+c_{ij})+\sigma_u^4(1+c_{ij}^2)}}.
\]

At `q=0`, bonds are independent. At `q=1, ell=0`, site errors are independent but bonds sharing an endpoint are correlated. For `0<q<1`, both physical noise sources contribute. `ell` is measured in lattice spacings. The eight correlated scans compare `ell=0,1,2,5` at `q=1`, `sigma_u=0.1`, `W=30`, `gamma=10`, and `J=0`.

In 1D, `r_ij=min(|i-j|,N-|i-j|)` on a periodic ring. In 2D, `r_ij` is Euclidean distance on an open square lattice. The random term has RMS `sigma/r^alpha`; `sigma` is the RMS disorder at nearest-neighbor distance. The uniform `-gamma` does **not** decay with distance in these comparisons.

For each Hamiltonian and starting site `s`, the measured quantity is

\[
P_s(t)=|\langle s|e^{-iHt}|s\rangle|^2.
\]

The grid runner averages `P_s(t)` over the configured starting sites, the logarithmically spaced time samples from `10^time_log10_min` to `10^time_log10_max`, and independent Hamiltonian realizations. It saves individual realization averages as well as the final mean. This is a finite time-window average, not an analytic infinite-time limit. The older example configs use `10^5` to `10^10`; the six uncorrelated and eight correlated scans use 240 samples from `10^6` to `10^10`, all in units `hbar=1`.
