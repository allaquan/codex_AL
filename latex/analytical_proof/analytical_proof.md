# Rank-one spectral mechanism for persistent local memory

## Reader's guide: what each part establishes

The question is simple: **after the full evolution stops resembling the short-range evolution, why can a particle still retain substantial probability at its starting site?** This note approaches that question through the eigenstates of the full isotropic Hamiltonian.

| Part | Purpose | Status of its conclusion |
| --- | --- | --- |
| Section 1 | Rewrite identical all-to-all hopping in a form that exposes its special structure. | Exact for the manuscript's isotropic hopping, with any $J$. |
| Section 2 | Solve the eigenvalues and eigenvectors after setting $J=0$. | Exact for each finite disorder realization. |
| Section 3 | Connect those eigenvectors to the probability of returning to the starting site. | Exact infinite-time average at finite $N$ and $J=0$. |
| Section 4 | Explain how to estimate the random-model value near $0.44$ without simulating long-time dynamics. | Numerical disorder average of an exact finite-$N$ formula. |
| Section 5 | Give an example that can be taken to $N\to\infty$ by hand. | Exact limiting result for an equally spaced, nonrandom energy set. |
| Section 6 | Prove that the disorder-averaged $J=0$ return converges to a positive constant as $N\to\infty$. | Analytical limit theorem; its constant has an exact random-process formula but no closed-form evaluation here. |
| Sections 7–8 | Reconnect the $J=0$ calculation to $J=0.1$ and shielding. | Interpretation and scope, with remaining questions identified. |

**Three different numbers must be kept separate.** The value near $0.44$ comes from numerically averaging the random $J=0$ model. The value $1/3$ belongs to a particular equally spaced example at the center of its energy band; it is **not a proven lower bound for the random model**. The manuscript's $J=0.1$ return is a result for a different Hamiltonian. Similarity between these numbers is informative, but it does not make them mathematically identical.

## Scope and conventions

This note develops the analytical argument behind the isotropic-hopping results in `main.tex`. It uses the manuscript's site basis $|i\rangle$, number of sites $N$, nearest-neighbor hopping $J$, on-site energies $\epsilon_i\sim\mathcal U[-W/2,W/2]$, isotropic coupling $\gamma>0$, and time unit $t_0=\hbar/\Omega_0$. The manuscript uses $J=0.1$, $W=30$, and $\gamma=10$ in its isotropic simulations. The main derivation below is **exact at finite $N$ when $J=0$**. Results about the actual $J=0.1$ lattice require a separate comparison or perturbative bound.

The purpose is to identify a spectral mechanism for local memory after the fidelity used to diagnose cooperative shielding has decayed. The spectral mechanism exists at all times: it does not switch on at the shielding time.

Here **disorder realization** means one complete list $(\epsilon_1,\ldots,\epsilon_N)$ drawn from the stated distribution. An **eigenstate** is a stationary state of the Hamiltonian; its eigenvalue is its energy. The **site weight** $q_{in}$ is the probability of finding eigenstate $n$ at site $i$. A **disorder average** repeats a calculation over many independently drawn lists and averages the outputs.

## 1. Write isotropic hopping as a rank-one operator

The manuscript defines

$$
H=H_0+V_{\mathrm{iso}},\qquad
H_0=-J\sum_{(i,j)\in\mathcal B}(|i\rangle\langle j|+|j\rangle\langle i|)
       +\sum_{i=1}^{N}\epsilon_i|i\rangle\langle i|,
$$

and

$$
V_{\mathrm{iso}}=-\gamma\sum_{1\leq i<j\leq N}
 (|i\rangle\langle j|+|j\rangle\langle i|).
$$

Let $|u\rangle=\sum_i|i\rangle$ be the **unnormalized** uniform vector and let $|s\rangle=N^{-1/2}|u\rangle$. Since

$$
|u\rangle\langle u|=\sum_{i,j}|i\rangle\langle j|
=I+\sum_{i\ne j}|i\rangle\langle j|,
$$

the hopping operator has the exact identity

$$
\boxed{V_{\mathrm{iso}}=\gamma I-\gamma|u\rangle\langle u|
=\gamma I-\gamma N|s\rangle\langle s|.} \tag{1}
$$

To see the identity without matrix notation, look at one entry. The operator $|u\rangle\langle u|$ has entry $1$ for every pair $(i,j)$, including $i=j$. Subtracting it from $I$ leaves $0$ on the diagonal and $-1$ at every off-diagonal position. Multiplication by $\gamma$ gives exactly the hopping matrix in the manuscript. The extra $\gamma I$ is therefore required; it is not an additional physical interaction.

This identity is independent of lattice dimension, geometry, boundary conditions, and the particular values of the $\epsilon_i$. It also makes clear why the all-to-all matrix elements should not be treated as independent random hopping channels: they are entries of one rank-one operator.

The phrase **rank one** means $|u\rangle\langle u|$ maps any vector $|v\rangle$ onto a multiple of the single vector $|u\rangle$: $|u\rangle\langle u|v\rangle=\langle u|v\rangle|u\rangle$. Despite the $N(N-1)$ nonzero off-diagonal entries, this part of the operator acts through one collective direction.

For the spectral calculation set $J=0$, write $D=\sum_i\epsilon_i|i\rangle\langle i|$, and remove the scalar shift $\gamma I$:

$$
H_{J=0}=D+\gamma I-\gamma|u\rangle\langle u|,
\qquad K\equiv H_{J=0}-\gamma I=D-\gamma|u\rangle\langle u|. \tag{2}
$$

$H_{J=0}$ and $K$ have identical eigenvectors. Their eigenvalues differ by $\gamma$, and their survival probabilities are identical because the shift contributes only the global phase $e^{-i\gamma t/\hbar}$.

## 2. Solve the finite-$N$ eigenvalue problem exactly

We now ask which energies $E_n$ and states $|\phi_n\rangle$ are allowed by $K$. Take an eigenpair $K|\phi_n\rangle=E_n|\phi_n\rangle$, expand $|\phi_n\rangle=\sum_i c_i^{(n)}|i\rangle$, and define $S_n=\sum_j c_j^{(n)}$. The quantity $S_n$ is the sum of that eigenstate's amplitudes over all sites. At site $i$, $D$ contributes $\epsilon_i c_i^{(n)}$, while $-\gamma|u\rangle\langle u|$ contributes the same number $-\gamma S_n$ at every site. Thus the component equations are

$$
(\epsilon_i-E_n)c_i^{(n)}=\gamma S_n. \tag{3}
$$

For distinct $\epsilon_i$, a nonzero eigenvector must have $S_n\ne0$: otherwise (3) would require a nonzero component at an energy $E_n=\epsilon_i$, and then $S_n$ could not vanish. Hence

$$
c_i^{(n)}=\frac{\gamma S_n}{\epsilon_i-E_n}. \tag{4}
$$

Summing (4) over $i$ and cancelling $S_n$ gives the **secular equation**

$$
\boxed{1=\gamma\sum_{i=1}^{N}\frac{1}{\epsilon_i-E_n}.} \tag{5}
$$

“Secular equation” simply means an equation whose solutions are the allowed eigenenergies. Once one root $E_n$ is known, (4) fixes the relative amplitude on every site. The overall multiplier $\gamma S_n$ disappears when we normalize the eigenstate so that its probabilities add to one.

Normalizing (4) gives the exact site weight

$$
\boxed{q_{in}\equiv|\langle i|\phi_n\rangle|^2
=\frac{(\epsilon_i-E_n)^{-2}}
{\displaystyle\sum_{j=1}^{N}(\epsilon_j-E_n)^{-2}}.} \tag{6}
$$

The sign of $c_i^{(n)}$ is fixed by the sign of $\epsilon_i-E_n$, up to a common phase. Formula (6) says that **proximity in on-site energy**, rather than proximity in lattice position, selects the large components. Thus it permits spatially separated peaks without requiring a spatially extended background. It does not, by itself, say how many peaks carry appreciable weight in a random realization.

For example, two sites at opposite ends of a chain can have similar $\epsilon_i$. If an eigenenergy lies near both values, both inverse-square factors in (6) can be large. They can then form two visible spatial peaks despite their large separation. This is an explanation of *how* multicenter structure can arise; the exact peak locations remain realization dependent.

### Interlacing and the collective eigenvalue

To find all the roots without diagonalizing an $N\times N$ matrix, first sort the distinct site energies as $\epsilon_{(1)}<\cdots<\epsilon_{(N)}$. The parentheses indicate **energy order**, not site position: $\epsilon_{(1)}$ is the smallest drawn value, wherever its site happens to lie. Define $f(E)=\gamma\sum_i(\epsilon_i-E)^{-1}$. On every interval between poles,

$$
f'(E)=\gamma\sum_i(\epsilon_i-E)^{-2}>0.
$$

Between $\epsilon_{(k)}$ and $\epsilon_{(k+1)}$, $f$ rises from $-\infty$ to $+\infty$, so $f(E)=1$ has exactly one root there. It also has one root below $\epsilon_{(1)}$ and none above $\epsilon_{(N)}$. Consequently,

$$
E_0<\epsilon_{(1)}<E_1<\epsilon_{(2)}<\cdots
<E_{N-1}<\epsilon_{(N)}. \tag{7}
$$

Every root is simple. The lowest root is the collective state. For bounded $\epsilon_i$ and fixed $\gamma$, its energy is $-\gamma N+O(W)$; its weight on each fixed site is $O(N^{-1})$. The other $N-1$ roots lie inside the disorder-energy band. The existence of one collective root should not be confused with the behavior of those bulk roots.

This interlacing is also a practical numerical safeguard: if a solver returns two roots in one gap or misses a gap, it has failed. There must be one root below the smallest $\epsilon_i$ and exactly one root in each adjacent energy gap.

## 3. Derive the infinite-time local memory

Now switch from the *shape of one eigenstate* to the time evolution of a particle prepared at site $i_0$. The manuscript's site-initialized survival probability is

$$
P_{i_0}(t)=|\langle i_0|e^{-iHt/\hbar}|i_0\rangle|^2.
$$

**Relation to the manuscript's plot:** this is the same *definition* as the observable called $P(t)$ in the manuscript, with $i_0$ written explicitly to identify the starting site. The figure uses the manuscript's $J=0.1$ Hamiltonian and plots values at finite times $t$; the worked calculation below first uses the simpler $J=0$ Hamiltonian. For either Hamiltonian, $\overline P_{i_0}^{\,\infty}$ is one number obtained by averaging its own $P_{i_0}(t)$ curve over $[0,T]$ and then letting $T\to\infty$. A late-time plateau near $0.44$ can be close to this time-average value, but an individual value $P_{i_0}(t)$ need not equal it: finite systems generally retain temporal fluctuations. If the plotted curve is also averaged over disorder realizations, that is an additional, separate average and should be identified in the figure caption.

For $J=0$, use the eigenbasis of $K$ and the fact that the common $\gamma$ shift cancels from the modulus:

$$
\langle i_0|e^{-iH_{J=0}t/\hbar}|i_0\rangle
=e^{-i\gamma t/\hbar}\sum_n q_{i_0n}e^{-iE_nt/\hbar}. \tag{8}
$$

Equation (8) says that the return **amplitude** is a sum of oscillations. The coefficient $q_{i_0n}$ is large when eigenstate $n$ has large weight at the starting site. The observable probability is the squared magnitude of this entire sum, not the sum of the individual probabilities.

Squaring produces diagonal terms $q_{i_0n}^2$ and cross terms proportional to $e^{-i(E_n-E_m)t/\hbar}$. Because the $E_n$ are distinct, each cross term has zero ordinary long-time average: integrating the oscillation and dividing by $T$ leaves a term bounded by a constant times $1/T$. Therefore, at every finite $N$ with distinct site energies,

$$
\boxed{\overline P_{i_0}^{\,\infty}
\equiv\lim_{T\to\infty}\frac1T\int_0^T P_{i_0}(t)\,dt
=\sum_{n=0}^{N-1}q_{i_0n}^{2}.} \tag{9}
$$

Substitution of (6) yields an explicit formula involving only roots of the secular equation:

$$
\boxed{\overline P_{i_0}^{\,\infty}
=\sum_{n=0}^{N-1}
\left[
\frac{(\epsilon_{i_0}-E_n)^{-2}}
{\displaystyle\sum_j(\epsilon_j-E_n)^{-2}}
\right]^2.} \tag{10}
$$

Equation (10) is an **exact finite-size spectral answer for the $J=0$ model**, not an assumed dynamical plateau. A finite-window value of $P(t)$ or a disorder-averaged curve need not equal (10) exactly. Their relation depends on the observation window, the averaging protocol, and dephasing.

Here “infinite-time average” means averaging the probability from $t=0$ to $t=T$ and only then taking $T\to\infty$. It does **not** mean that $P(t)$ becomes a perfectly constant function at late times. A finite system can keep fluctuating while its time average is well defined.

The time-average identity in (9) is actually more general than the $J=0$ derivation around it. For **any finite Hermitian Hamiltonian with distinct eigenvalues**, including the manuscript's $J=0.1$ Hamiltonian, expanding in its *actual* eigenstates $|\Phi_n\rangle$ gives

$$
\overline P_{i_0}^{\,\infty}
=\sum_n|\langle i_0|\Phi_n\rangle|^4.
$$

What is special to $J=0$ is the explicit inverse-square formula (6) for those eigenstate weights, and therefore the explicit root formula (10). For $J=0.1$, one can still calculate the infinite-time average by diagonalizing the full Hamiltonian and summing the fourth powers, but (6) must not be inserted for its eigenstates.

The eigenstate inverse participation ratio is $\operatorname{IPR}_n=\sum_i|\phi_n(i)|^4=\sum_iq_{in}^2$. Exchanging two finite sums gives another exact identity:

$$
\boxed{\frac1N\sum_{i_0=1}^{N}\overline P_{i_0}^{\,\infty}
=\frac1N\sum_{n=0}^{N-1}\operatorname{IPR}_n.} \tag{11}
$$

This identity uses an average over **all starting sites**. The manuscript's $P(t)$ starts at a site near the lattice center; a disorder or site average must be defined explicitly before comparing a numerical value with (11). Moreover, the manuscript's wave-packet participation ratio $\mathrm{PR}(t)=1/\sum_i|\psi_i(t)|^4$ is not the reciprocal of the right side of (11): time averaging and taking a reciprocal do not commute.

## 4. How to estimate the random-model value near 0.44

**Purpose of this section:** turn the exact equations into a repeatable numerical measurement for random on-site disorder. This calculation does not use the equally spaced example in Section 5. It does not simulate time evolution.

### What is averaged, and why?

One draw of $(\epsilon_1,\ldots,\epsilon_N)$ gives one Hamiltonian and one value of $\overline P_{i_0}^{\,\infty}$ for each starting site $i_0$. A different draw gives a different value. To characterize the model rather than a particular lucky or unlucky draw, repeat the construction for $R$ independent realizations, labeled $r=1,\ldots,R$.

For the site-averaged observable, calculate

$$
\widehat P_N=\frac{1}{R}\sum_{r=1}^{R}
\left[\frac{1}{N}\sum_{i_0=1}^{N}
\overline P_{i_0}^{\,\infty}(r)\right].
$$

Equation (11) lets us compute the quantity in square brackets as the mean eigenstate IPR, if that is more convenient. This is the route used for the numerical estimates in the earlier analytical note. It is especially efficient because one diagonalization gives every eigenstate weight at every site.

For comparison with the manuscript's specific centrally located starting site, instead calculate $R^{-1}\sum_r\overline P_{i_0}^{\,\infty}(r)$ with that *same geometric site index* in every realization. At $J=0$, independent identically distributed $\epsilon_i$ make all site labels statistically equivalent, so the two methods have the same disorder expectation. Their **finite-sample estimates and uncertainties can differ**. At $J=0.1$, a geometric center and boundary sites are generally not equivalent, so one must match the starting-site protocol directly.

### One realization, step by step

1. Choose $N$, $W$, and $\gamma$. To match the isotropic parameters in the manuscript, use $W=30$ and $\gamma=10$, while setting $J=0$ for this exact reference calculation.
2. Draw $N$ independent values $\epsilon_i$ uniformly from $[-15,15]$. Retain their site labels if calculating the return for a selected $i_0$.
3. Sort a copy of these values. Find the one root of (5) below the smallest energy and the one root in each gap between consecutive sorted energies. A bracketed root solver works because of the interlacing proved in Section 2. Equivalently, diagonalize $K=D-\gamma|u\rangle\langle u|$ directly.
4. For each root $E_n$, compute the weights $q_{in}$ using (6). Check that $\sum_iq_{in}=1$ for every $n$; this catches indexing or normalization errors.
5. Square the weights and sum over $n$ to get $\overline P_{i_0}^{\,\infty}$ from (9). For a site average, also average over $i_0$, or use (11).

This gives the **exact infinite-time return for that finite realization**, up to numerical precision in the roots and arithmetic. The only approximation so far is numerical rounding. No assumption that adjacent energies are equally spaced has entered.

### Repeat and assess the estimate

Repeat the five steps for many independently drawn realizations. Report the mean $\widehat P_N$, the number $R$ of realizations, and an uncertainty for the mean. The realization, rather than each individual site or eigenstate, should be the unit used for an ordinary disorder-sampling error bar: sites and eigenstates from one realization share the same random energies and are correlated.

Then repeat at several system sizes. The earlier analytical note reports site-averaged values close to $0.44$ for $N=100,250,500,1000$. The point of that comparison is that the estimates change little as $N$ grows over the tested range. **It does not by itself prove** that the exact $N\to\infty$ disorder average exists or equals $0.44$. The numerical study should also state whether the lowest collective eigenstate was included; Equation (11) includes all $N$ states, and dropping one changes the finite-$N$ definition even though its contribution is expected to vanish in the large-$N$ site average.

There is a second check worth making: calculate the same return both from (6)–(10) and from a direct eigendecomposition of $K$ for several small random realizations. The two should agree to numerical precision. This checks the implementation of the secular roots and their weights without relying on a long-time simulation.

## 5. Why a nonzero size-independent return is possible: a solved example

**Purpose of this section:** demonstrate, by a calculation that can be completed on paper, that local return need not shrink to zero as the system grows. This is a *different energy ensemble* from the random one used to estimate $0.44$. Readers interested mainly in reproducing that random estimate can go directly from Section 4 to Section 6.

The finite-$N$ formulas above do not *by themselves* prove that the random-disorder return converges to a positive constant as $N\to\infty$. Section 6 addresses that question. First, we can see what a nonzero limit looks like in a simpler model whose value can be calculated by hand: choose a fully solvable, equally spaced set of site energies.

Let $N$ be odd and set

$$
\epsilon_j=\left(j-\frac{N+1}{2}\right)\Delta,
\qquad \Delta=\frac{W}{N},\qquad j=1,\ldots,N. \tag{12}
$$

Choose the site $i_0=(N+1)/2$, whose on-site energy is zero. Consider a bulk root between $\epsilon_{(k)}$ and $\epsilon_{(k+1)}$, written $E_k=\epsilon_{(k)}+\alpha_k\Delta$ with $0<\alpha_k<1$.

The parameter $\alpha_k$ records **where the root sits within its gap**: $\alpha_k=0$ would be at the left energy, $\alpha_k=1$ at the right energy, and $\alpha_k=1/2$ at the midpoint. Inserting this form of $E_k$ into (5), and multiplying by $\Delta/\gamma$, gives

$$
\frac{\Delta}{\gamma}
=\sum_{j=1}^{N}\frac{1}{j-k-\alpha_k}. \tag{13}
$$

To understand large $N$, let the gap index $k$ increase so that $k/N\to x\in(0,1)$. The right side then has the limit

$$
\log\frac{1-x}{x}-\pi\cot(\pi\alpha), \tag{14}
$$

while $\Delta/\gamma\to0$. Thus the limiting root fraction satisfies

$$
\pi\cot(\pi\alpha(x))=\log\frac{1-x}{x}. \tag{15}
$$

At the **center of the energy band**, $x=1/2$, the logarithm vanishes and (15) gives $\alpha(1/2)=1/2$. In other words, roots near the central site approach the midpoints of their adjacent energy gaps. This conclusion follows from the secular equation in this particular limit; it is not an assumption that all roots lie at midpoints. For roots a fixed number $m$ of gaps away from the central site, (6) and the standard partial-fraction sum give

$$
\sum_{\ell\in\mathbb Z}\frac{1}{(\ell+1/2)^2}=\pi^2,
\qquad
q_{i_0,m}\longrightarrow\frac{1}{\pi^2(m+1/2)^2}. \tag{16}
$$

The first expression in (16) supplies the normalization. Its second expression says that eigenstates several energy gaps away contribute progressively less to the central site's return, falling as the inverse square of the gap count. These weights sum to one. The collective root carries vanishing weight at the central site as $N\to\infty$. Squaring and summing the weights gives

$$
\lim_{N\to\infty}\overline P_{i_0}^{\,\infty}
=\frac{1}{\pi^4}\sum_{m\in\mathbb Z}\frac{1}{(m+1/2)^4}
=\boxed{\frac13}. \tag{17}
$$

The interchange of the limit and sum is justified here by the inverse-square decay of the normalized weights away from the central roots: the squared-weight tail is bounded by a convergent inverse-fourth-power tail. Equation (17) is a **constructive proof of nonvanishing local memory** in an $N\to\infty$ rank-one model. It is not a proof that the random model has the same constant.

The center-of-band qualification matters. Equation (15) shows that roots in a general bulk region are not exactly halfway between the equally spaced energies. For a site at bulk fraction $x$, the analogous limiting return is

$$
\frac{\sin^4(\pi\alpha)}{\pi^4}
\sum_{m\in\mathbb Z}\frac{1}{(m+\alpha)^4}
=\frac{2+\cos(2\pi\alpha)}{3},
\qquad \alpha=\alpha(x). \tag{18}
$$

This equals $1/3$ at $x=1/2$ and generally differs elsewhere. Spatial position and position in the **ordered energy list** are unrelated once random site energies are assigned to lattice sites; the word “center” in this example refers to energy rank, not a geometric center. Random spacings also vary from gap to gap, so there is no reason for their disorder average to equal the regularly spaced value $1/3$.

**Is $1/3$ a lower bound?** Equation (18) shows a limited sense in which it is: within this *equally spaced, large-$N$, bulk-site family*, $\cos(2\pi\alpha)\geq-1$, so the limiting return is at least $1/3$, with equality at the band center. It is **not a general lower bound** on the return of a site in the random-energy model. For example, take $N=4$, $\gamma=10$, and site energies $(\epsilon_1,\epsilon_2,\epsilon_3,\epsilon_4)=(-14,8,9,7)$, all within the manuscript's $W=30$ interval. Directly diagonalizing $K=D-\gamma|u\rangle\langle u|$ and applying (9) gives $\overline P_{2}^{\,\infty}\approx0.2801<1/3$. This example does not settle whether the *disorder-averaged, large-$N$* random return has some other lower bound; that would require its own proof. Thus the $1/3$ calculation should be presented as an existence example and, only within the equally spaced bulk family, a minimum.

## 6. A positive large-$N$ return for random energies at $J=0$

### Result and short proof

Fix $W,\gamma>0$ as $N$ grows, and draw the $\epsilon_i$ independently from $\mathcal U[-W/2,W/2]$. For any fixed site $i_0$, first take the infinite-time average defined in (9), then average over disorder. We claim

$$
\boxed{\lim_{N\to\infty}\mathbb E[\overline P_{i_0}^{\,\infty}]
=C,\qquad 0<C<1.} \tag{19}
$$

Here is the whole argument. Equation (11) equates the **site-averaged return** with the **eigenstate-averaged IPR**. At $J=0$, all site labels have the same disorder distribution, so the disorder expectation of the return from our chosen site equals the expected site average.

Sort the on-site energies. There is one collective eigenstate below the band and one eigenstate in each of the $N-1$ gaps between consecutive energies. Choose one of the gap eigenstates uniformly at random, independently of the disorder, and call its gap index $K_N$. Then the exact finite-$N$ identity is

$$
\mathbb E[\overline P_{i_0}^{\,\infty}]
=\frac{N-1}{N}\mathbb E[\operatorname{IPR}_{K_N}]
+\frac1N\mathbb E[\operatorname{IPR}_{\mathrm{coll}}]. \tag{20}
$$

The collective term is at most $1/N$. The remaining mathematical step is the following lemma, proved below:

$$
\boxed{\operatorname{IPR}_{K_N}\ \xrightarrow{\mathrm d}\ \mathcal I,
\qquad 0<\mathcal I<1.} \tag{21}
$$

Every finite-size IPR is also between $0$ and $1$. This bound means that convergence in distribution in (21) also gives convergence of the expectations. Thus (20) has the limit

$$
\boxed{C=\mathbb E[\mathcal I]>0.} \tag{22}
$$

That proves (19). **Size independent** here means convergence to one number as $N\to\infty$; it does not mean equality at every finite $N$. For fixed positive $W$ and $\gamma$, the rescaled secular equation retains only the term $W/(\gamma N)\to0$, so the limiting $C$ is the same for those fixed parameter choices.

### Technical justification of the lemma

Only this part needs the random-gap notation. Its purpose is to prove (21), rather than merely write down a possible limiting formula.

**1. Put all system sizes on the same random sample.** Choose one $U$ uniformly from $(0,1)$ and set $K_N=1+\lfloor(N-1)U\rfloor$. Then $K_N$ is uniform among the $N-1$ gaps and $K_N/N\to U$. The natural spacing scale is $\Delta=W/N$. Uniform order statistics have an exact representation by independent exponential gaps divided by their total. Use two fixed, independent sequences of mean-one exponential gaps, one to either side of the selected gap. In units of $\Delta$, their limiting energy positions are

$$
\xi_0=0,\qquad
\xi_m=g_1^++\cdots+g_m^+,\qquad
\xi_{-m}=-(g_1^-+\cdots+g_m^-),\quad m\geq1. \tag{23}
$$

The $g_j^\pm$ are independent $\operatorname{Exp}(1)$ variables. For every $N$, taking the required number of gaps from these same sequences and dividing by their total reproduces the exact finite-$N$ distribution. The total divided by $N$ tends to one, so every fixed number of scaled neighboring energies converges to the corresponding $\xi_m$.

**2. Follow the eigenvalue, not just the site energies.** Let $z_N$ be the eigenvalue in the chosen gap, measured from its left endpoint in units of $\Delta$. Rescale the exact secular equation (5). Its finite sum has a left and right $1/m$ tail. Pair those tails: their random remainders converge, while the unpaired ordinary terms give
$H_{N-K_N}-H_{K_N-1}\to\log[(1-U)/U]$.
Consequently, $z_N$ tends to the unique $z\in(0,\xi_1)$ solving

$$
\boxed{\log\frac{1-U}{U}
+\lim_{M\to\infty}\sum_{m=-M}^{M}\frac{1}{\xi_m-z}=0.} \tag{24}
$$

The symmetric sum converges: cumulative exponential gaps differ from $m$ by mean absolute size at most $\sqrt m$ and eventually exceed $m/2$ almost surely. After pairing left and right, the correction is bounded by a summable series of order $\sum m^{-3/2}$. Exponential concentration also makes the relative finite-$N$ gap-normalization error eventually at most $N^{-1/3}$ almost surely; even multiplied by $\log N$, it vanishes. These bounds make the finite secular functions converge uniformly on closed intervals strictly inside the limiting gap $(0,\xi_1)$. Each function is strictly increasing there and crosses zero once; bracketing its root on either side of $z$ proves $z_N\to z$.

**3. Pass to the IPR.** Formula (6) gives eigenstate weights proportional to inverse squared energy distances. Since the nearby scaled energies and $z_N$ converge, each fixed term in the finite IPR converges. The far terms cannot accumulate a hidden contribution: exponential gap sums grow linearly with $|m|$, so their inverse-square and inverse-fourth-power tails are bounded by constant multiples of $\sum_{|m|>M}|m|^{-2}$ and $\sum_{|m|>M}|m|^{-4}$. Both tails vanish as $M$ grows. The numerator and denominator therefore converge separately, giving

$$
\mathcal I=
\frac{\displaystyle\sum_{m\in\mathbb Z}(\xi_m-z)^{-4}}
{\left[\displaystyle\sum_{m\in\mathbb Z}(\xi_m-z)^{-2}\right]^2}.
\tag{25}
$$

The denominator is finite and positive. At least two sites have nonzero weight, so $0<\mathcal I<1$. This completes the proof of the lemma (21).

**What this does not prove.** The constant $C=\mathbb E[\mathcal I]$ can be estimated numerically from (24)–(25), giving a value near $0.44$, but it is not evaluated in closed form here. The result concerns the disorder-averaged infinite-time return at $J=0$. It does not establish the same limit for $J=0.1$ or for the plotted $P(t)$ at a fixed time.

## 7. Restoring the lattice and relating the result to shielding

When $J=0.1$ is restored, the Hamiltonian is

$$
H=D-J\sum_{(i,j)\in\mathcal B}(|i\rangle\langle j|+|j\rangle\langle i|)
+\gamma I-\gamma|u\rangle\langle u|. \tag{26}
$$

The rank-one identity (1) remains exact, but the diagonal derivation of (4)–(6) no longer applies: nearest-neighbor hopping couples the components in the eigenvalue equation. For $J/W\ll1$, the $J=0$ model is a motivated reference problem, not an exact solution of (26). The earlier numerical note reports close values for the $J=0$ reference and the $J=0.1$ one- and two-dimensional models at selected sizes; those numbers should be independently reproduced with documented averaging and uncertainties before being used as manuscript evidence.

The manuscript's shielding fidelity $F(t)$ compares evolution under $H$ and $H_0$ for a random superposition of excited eigenstates. Its site-initialized $P(t)$ measures a different observable, with a different initial state. Therefore decay of $\overline{F(t)}$ establishes loss of dynamical agreement with $H_0$ under that protocol; it does **not** mathematically imply that $P(t)$ must decay to zero. Conversely, a nonzero value of (9) does not prove the manuscript's measured shielding half-decay time $\tau_{1/2}$.

The energy-spacing scale $W/N$ suggests a dephasing time of order $\hbar N/W$, consistent *in scaling* with the shielding lifetime quoted in the manuscript. This dimensional observation does not determine the fidelity coefficient or prove that the two times are identical.

## 8. Claim suitable for the revised narrative

The exact conclusion is: homogeneous isotropic hopping is a rank-one perturbation of the short-range Hamiltonian. In the $J=0$ limit, its eigenvalues obey (5), its eigenstate weights obey (6), and its infinite-time site return obeys (10). The equally spaced central-energy example gives the explicit limit $1/3$. For the manuscript's **random on-site energies**, Section 6 proves that the disorder-averaged infinite-time return converges to a positive, size-independent constant $C$ and characterizes it by (25). Its value near $0.44$ remains a numerical evaluation of that constant. Extending this convergence theorem to $J=0.1$ is a separate task.

Cooperative shielding concerns the time interval over which the full and short-range evolutions agree in the chosen excited-state protocol. The spectral calculation concerns the local memory of the full Hamiltonian. Their different definitions make it possible for shielding fidelity to decay while a substantial site return persists. In the manuscript, the contribution of the new analysis is to **connect that persistent return to the rank-one spectral structure**, while stating precisely which quantitative and thermodynamic conclusions remain to be demonstrated.
