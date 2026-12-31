# Persistent return at large system size: proof using standard results

## The result, in one sentence

For the isotropic model with **no nearest-neighbor hopping** ($J=0$), independent uniform on-site energies, and fixed positive $W$ and $\gamma$, the *disorder-averaged infinite-time return probability* approaches a positive constant as $N\to\infty$.

This version cites standard spectral and probability results while retaining the model-specific convergence argument. It does **not** calculate that constant in closed form. Numerical evaluation gives a value near $0.44$. It also does not prove the same limit for $J=0.1$ or for the probability at one chosen finite time.

### What is averaged?

Start a particle at a chosen site $i_0$. For one list of random on-site energies, let $P_{i_0}(t)$ be the probability of finding it at that same site at time $t$. Its infinite-time average is

$$
\overline P_{i_0}^{\,\infty}
=\lim_{T\to\infty}\frac1T\int_0^T P_{i_0}(t)\,dt.
$$

The theorem concerns $\mathbb E_\epsilon[\overline P_{i_0}^{\,\infty}]$: first take this time average for each finite system, then average over independently drawn energy lists, and finally let $N$ grow. It says there is a number $C>0$ for which

$$
\boxed{\lim_{N\to\infty}\mathbb E_\epsilon[\overline P_{i_0}^{\,\infty}]=C.}
\qquad\text{(Theorem)}
$$

The word *constant* means a limit that does not shrink when more sites are added. It does not mean the finite-$N$ return is exactly equal to $C$ at every size.

## Part I. Exact facts at finite $N$

### 1. The model has one collective hopping channel

The manuscript's isotropic hopping is $-\gamma$ between every pair of different sites. Let $D=\sum_i\epsilon_i|i\rangle\langle i|$ and let $|u\rangle=\sum_i|i\rangle$. When $J=0$, the Hamiltonian is

$$
H=D+\gamma I-\gamma|u\rangle\langle u|.
$$

The term $\gamma I$ shifts every energy by the same amount. It changes neither eigenstates nor probabilities, so we remove it and work with

$$
K=D-\gamma|u\rangle\langle u|.
\tag{1}
$$

This is an exact rewrite, not an approximation. The operator $|u\rangle\langle u|$ has every matrix entry equal to one; combining it with $+\gamma I$ leaves zero on the diagonal and $-\gamma$ between distinct sites.

### 2. Find an eigenstate from its energy

The standard secular equation and eigenvector formula for a diagonal matrix plus a rank-one perturbation apply to (1) with rank-one coefficient $-\gamma$ and vector $u=(1,\ldots,1)^T$; see [ScaLAPACK Working Note 132, §2.1](https://www.netlib.org/lapack/lawnspdf/lawn132.pdf), equations (2.6)–(2.7). In the present notation they give

$$
(\epsilon_i-E)c_i=\gamma\sum_j c_j.
\tag{2}
$$

$$
c_i\propto\frac1{\epsilon_i-E}.
\tag{3}
$$

and the exact secular equation

$$
\boxed{1=\gamma\sum_i\frac1{\epsilon_i-E}.}
\tag{4}
$$

Independent continuous on-site energies are distinct almost surely. Between consecutive ordered energies $\epsilon_{(k)}<\epsilon_{(k+1)}$, the right-hand side of (4) increases from $-\infty$ to $+\infty$, so there is one eigenvalue in each of the $N-1$ gaps, plus one below $\epsilon_{(1)}$. We call the latter the **collective eigenstate**. The normalized version of the cited eigenvector formula is

$$
\boxed{|\phi_E(i)|^2=
\frac{(\epsilon_i-E)^{-2}}{\sum_j(\epsilon_j-E)^{-2}}.}
\tag{5}
$$

Sites close to $E$ in **on-site energy** can therefore have large weights even if they are far apart in physical space. The formulas and interlacing are standard rank-one spectral facts; their application to this hopping model is the point needed below.

### 3. Convert long-time return into an eigenstate average

The standard long-time return/IPR identity follows by expanding the initial state in the nondegenerate eigenbasis and time averaging; see [van Nieuwenburg, Baum, and Refael, “From Bloch oscillations to many-body localization in clean interacting systems,” equation (7)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6511026/). For this model it reads

$$
\boxed{\overline P_{i_0}^{\,\infty}
=\sum_E|\phi_E(i_0)|^4.}
\tag{6}
$$

This identity holds for each finite disorder realization. Average it over every possible starting site and exchange the two finite sums:

$$
\frac1N\sum_i\overline P_i^{\,\infty}
=\frac1N\sum_E\underbrace{\sum_i|\phi_E(i)|^4}_{\operatorname{IPR}(\phi_E)}.
\tag{7}
$$

The expression under the brace is the eigenstate's **inverse participation ratio**, or IPR. An IPR near one means the state has large weight on very few sites; an IPR of order $1/N$ is typical of a state spread approximately uniformly over $N$ sites.

Since the $\epsilon_i$ are identically distributed, no site label is statistically special at $J=0$. Thus, after disorder averaging, the return from our chosen $i_0$ equals the site average in (7). The large-$N$ question becomes:

> What happens to the IPR of a typical eigenstate as $N$ grows?

### 4. It is enough to study one randomly chosen gap eigenstate

Choose one of the $N-1$ eigenstates lying between sorted site energies, with each gap equally likely. Call its IPR $I_N$. This random choice is independent of the disorder. The average in (7) can now be written exactly as

$$
\mathbb E_\epsilon[\overline P_{i_0}^{\,\infty}]
=\frac{N-1}{N}\mathbb E[I_N]
+\frac1N\mathbb E[\operatorname{IPR}_{\rm coll}].
\tag{8}
$$

Every normalized eigenstate has IPR at most one. The collective-state term is therefore at most $1/N$ and disappears as $N\to\infty$. **The theorem follows if we can show that $I_N$ has a positive limiting mean.**

### Why weak $N$ dependence is expected

There is a simpler scaling argument behind the full limit proof. Let $E$ be an eigenvalue in a gap between consecutive on-site energies, and write the typical energy spacing as $\Delta_N=W/N$. Define dimensionless distances $x_j=(\epsilon_j-E)/\Delta_N$. Equation (5) gives the following **exact** expression for the IPR of this gap eigenstate:

$$
\operatorname{IPR}(\phi_E)
=\frac{\sum_j(\epsilon_j-E)^{-4}}
{\left[\sum_j(\epsilon_j-E)^{-2}\right]^2}
=\frac{\sum_j x_j^{-4}}
{\left[\sum_j x_j^{-2}\right]^2}.
$$

Thus the overall spacing scale $W/N$ cancels exactly. For a typical gap in a uniform random energy list, a site $m$ ranks away in *energy order* is at a distance of order $m\Delta_N$ from $E$. In these dimensionless units its contribution to the normalization is therefore of order $m^{-2}$, and its contribution to the IPR numerator is of order $m^{-4}$. Both rank sums converge: levels beyond rank $M$ have typical tails of order $\sum_{m>M}m^{-2}$ and $\sum_{m>M}m^{-4}$. The gap state's weight is consequently controlled mainly by a few nearby energies, even as the total number of sites grows.

Equation (8) then connects this picture to return: the disorder-averaged return is the mean gap-state IPR, up to the collective state's contribution of at most $1/N$ and the prefactor $(N-1)/N$. We therefore expect the return to vary weakly with $N$ once the local energy-spacing statistics have settled. This is a **scaling argument**, not an assertion of exact equality at finite $N$: the dimensionless gaps and the position of $E$ within its gap fluctuate. Part II follows those random quantities and proves the $N\to\infty$ plateau rigorously.

## Part II. Follow the randomly chosen eigenstate as $N$ grows

This is the only technically demanding part. We must follow **both** the random site energies and the eigenvalue lying between them. Looking only at the mean spacing $W/N$ would not be enough.

### 5. Replace uniform energy spacings by exact exponential gaps

Use the standard exponential representation of uniform order-statistic spacings: the $N+1$ spacings, including both end spacings, have the joint law of $N+1$ independent mean-one exponentials divided by their sum $T_N$; see [DasGupta, *Graduate Probability*, Theorem 1.90](https://www.stat.purdue.edu/~dasgupta/gradprob.pdf). This is an exact identity in distribution, not an approximation by mean spacings.

Here is a way to use that construction at **every** $N$ on the same random sample. Draw one $U$ uniformly from $(0,1)$ and choose gap number

$$
K_N=1+\lfloor (N-1)U\rfloor.
\tag{9}
$$

Thus $K_N$ is uniform among the $N-1$ gaps between adjacent site energies, and $K_N/N\to U$. Independently, draw one infinite sequence of mean-one exponential spacings to the right of the chosen gap and another to its left. Add them cumulatively to make energy points $\xi_m$:

$$
\xi_0=0,\qquad
\xi_m=g_1^++\cdots+g_m^+,\qquad
\xi_{-m}=-(g_1^-+\cdots+g_m^-),\quad m\geq1.
\tag{10}
$$

The $g$'s are the independent exponential spacings. At size $N$, retain $K_N-1$ points to the left and $N-K_N$ to the right. Add two independent exponential end spacings; $T_N$ is the sum of these $N+1$ spacings. The actual site energies, measured relative to the left endpoint of the selected gap, have the same distribution as $W\xi_m/T_N$ for the retained indices. A common energy offset puts them in $[-W/2,W/2]$ and changes none of the differences used below.

The strong law of large numbers gives $T_N/N\to1$ almost surely; see [DasGupta, Theorem 1.80](https://www.stat.purdue.edu/~dasgupta/gradprob.pdf). The important gain is that the nearby $\xi_m$ themselves do **not** change as $N$ grows: each larger system includes more points from the same two sequences. Their typical physical spacing is $W/T_N$, of order $W/N$.

### 6. Show that the selected eigenvalue has a limit

Measure the selected eigenvalue from the left endpoint of its gap in the **same raw exponential-gap units** as the $\xi_m$. Call its position $y_N$, so $0<y_N<\xi_1$. The physical energy difference from point $m$ is $W(\xi_m-y_N)/T_N$. Substituting this directly into the exact secular equation (4) gives

$$
\boxed{\sum_{m=-(K_N-1)}^{N-K_N}\frac1{\xi_m-y_N}
=\frac{W}{\gamma T_N}.}
\tag{11}
$$

This choice of units removes the common random spacing factor from every term on the left. The right side tends to zero because $T_N$ grows like $N$.

The many distant energies still matter. At rank $m$ to the right, $\xi_m$ is roughly $m$, so its contribution is roughly $+1/m$. At rank $m$ to the left, $\xi_{-m}$ is roughly $-m$, giving roughly $-1/m$. Subtract those leading pieces and pair left with right. The random corrections have a finite sum. The remaining, *unpaired* harmonic terms have the limit

$$
\sum_{m=1}^{N-K_N}\frac1m-\sum_{m=1}^{K_N-1}\frac1m
\longrightarrow\log\frac{1-U}{U}.
\tag{12}
$$

The logarithm records where the selected gap sits in the whole energy band. Ignoring the distant energies would miss it.

It follows that the candidate limiting position $y$, between $0$ and $\xi_1$, must solve

$$
\boxed{\log\frac{1-U}{U}
+\lim_{M\to\infty}\sum_{m=-M}^{M}\frac1{\xi_m-y}=0.}
\tag{13}
$$

The two-sided sum always includes the same number of ranks on each side. We now check that this equation is well defined and that the finite roots actually approach its root.

**Why the infinite sum exists.** The $m$th point on either side is a sum of $m$ independent mean-one exponentials. Its mean is $m$, its variance is $m$, and its mean absolute deviation from $m$ is at most $\sqrt m$. The law of large numbers also says that, eventually, its magnitude is at least $m/2$. For a trial $y$ in a closed interval inside $(0,\xi_1)$, subtracting $+1/m$ from the right reciprocal or adding $1/m$ to the left reciprocal leaves an error bounded by a fixed multiple of

$$
\frac{|\text{$m$th cumulative gap}-m|+|y|}{m^2}.
$$

The expected sum of these upper bounds is finite because $\sum_m m^{-3/2}<\infty$. Thus the correction series converges almost surely and uniformly on every such closed interval. The $+1/m$ and $-1/m$ terms cancel under symmetric pairing.

**Why the finite roots converge.** Apply the same subtraction to the finite sum in (11). The correction terms converge to the infinite correction series just described; both truncation lengths $K_N-1$ and $N-K_N$ tend to infinity because $0<U<1$. Their remaining harmonic terms converge by (12), and $W/(\gamma T_N)\to0$. Therefore the finite left side of (11), minus its right side, converges uniformly on closed intervals inside $(0,\xi_1)$ to the left side of (13).

Each of these functions is strictly increasing in $y$. Near $0$ it tends to $-\infty$, from the $m=0$ term; near $\xi_1$ it tends to $+\infty$, from the $m=1$ term. Equation (13) therefore has exactly one root $y$. Pick two points close to $y$, one on each side. For all sufficiently large $N$, the finite function has opposite signs at those points too, forcing its unique root between them. Making the two points arbitrarily close proves

$$
y_N\longrightarrow y\quad\text{almost surely under this coupling.}
\tag{14}
$$

### 7. Now the IPR can be taken to the limit

Formula (5) says that probabilities in the chosen eigenstate are proportional to inverse squared energy distances. The common physical scale $W/T_N$ cancels from the ratio, so its finite IPR is **exactly**

$$
I_N=
\frac{\displaystyle\sum_{m=-(K_N-1)}^{N-K_N}(\xi_m-y_N)^{-4}}
{\left[\displaystyle\sum_{m=-(K_N-1)}^{N-K_N}(\xi_m-y_N)^{-2}\right]^2}.
\tag{15}
$$

For any fixed number of nearby points, $y_N\to y$ lets us take the limit of their terms. We also need to show the **distant sites collectively** do not leave an extra contribution. Cumulative exponential gaps grow like their rank $|m|$. Beyond a sufficiently large rank, and for sufficiently large $N$, the distance $|\xi_m-y_N|$ is at least a fixed multiple of $|m|$. Hence the far-site terms are bounded by

$$
\text{denominator tail}\ \leq\ C_2\sum_{|m|>M}|m|^{-2},
\qquad
\text{numerator tail}\ \leq\ C_4\sum_{|m|>M}|m|^{-4}.
\tag{16}
$$

Both bounds go to zero as $M\to\infty$, uniformly for sufficiently large $N$ on the coupled sample. The finite numerator and denominator in (15) therefore converge separately. The limiting denominator is positive, giving

$$
I_N\longrightarrow
I_\infty:=
\frac{\displaystyle\sum_{m\in\mathbb Z}(\xi_m-y)^{-4}}
{\left[\displaystyle\sum_{m\in\mathbb Z}(\xi_m-y)^{-2}\right]^2}.
\tag{17}
$$

The limiting IPR satisfies $0<I_\infty<1$: the sums are finite and positive, and at least two sites have positive weight. Every finite IPR also satisfies $0\leq I_N\leq1$. Bounded convergence therefore permits us to take expectations:

$$
\mathbb E[I_N]\longrightarrow \mathbb E[I_\infty]=:C>0.
\tag{18}
$$

Finally, insert (18) into the exact identity (8). The collective contribution is at most $1/N$. We obtain the theorem:

$$
\boxed{\mathbb E_\epsilon[\overline P_{i_0}^{\,\infty}]
\longrightarrow C=\mathbb E[I_\infty]>0.}
\tag{19}
$$

This also shows why the limit is the same for all **fixed** positive $W$ and $\gamma$: in (11), they enter only through $W/(\gamma T_N)$, which vanishes.

## What does this say about the number $0.44$?

Equation (17) describes a random limiting IPR, and (18) defines its mean $C$. The proof establishes that $C$ exists and is positive; it does **not** simplify the expectation to a familiar exact number.

There are two ways to estimate it numerically without time propagation:

1. For several finite $N$, draw the on-site energies, diagonalize the $J=0$ Hamiltonian or solve (4), compute each eigenstate's IPR, average over states and disorder, and check convergence.
2. Sample $U$ and the two sequences of exponential gaps directly, solve (13), compute (17), and average the results. Increase the number of sampled gaps to check truncation error.

Both routes give a value near $0.44$ in preliminary calculations. That decimal remains a **numerical estimate** of $C$, not an analytical closed form. It should be reported with disorder-sampling and numerical-truncation uncertainties.

## Limits of the theorem

- The order of limits is fixed: infinite-time average at each finite $N$, then disorder average, then $N\to\infty$. It does not prove that the instantaneous $P_{i_0}(t)$ becomes constant.
- The conclusion is an **ensemble mean**. It does not say every disorder realization has the same return.
- The proof uses independent *uniform* site energies and $J=0$. The rank-one identity remains true at $J=0.1$, but the explicit eigenstate formula (5) does not, so that case needs additional analysis.
- The equally spaced $1/3$ example is a different calculation; $1/3$ is not used in this proof and is not a general lower bound for the random model.

## References for the standard inputs

1. [ScaLAPACK Working Note 132, §2.1](https://www.netlib.org/lapack/lawnspdf/lawn132.pdf), equations (2.6)–(2.7): secular equation and normalized eigenvector of a diagonal matrix with a rank-one update.
2. [van Nieuwenburg, Baum, and Refael, “From Bloch oscillations to many-body localization in clean interacting systems”](https://pmc.ncbi.nlm.nih.gov/articles/PMC6511026/), equation (7): infinite-time return as an IPR when the spectrum is nondegenerate.
3. [DasGupta, *Graduate Probability*](https://www.stat.purdue.edu/~dasgupta/gradprob.pdf), Theorems 1.80 and 1.90: strong law of large numbers and exact exponential representation of uniform spacings.

The convergence of the selected secular root and of its IPR in Part II is specific to the present model and is proved here rather than attributed to these references.
