# Conserving construction and complete channel error

A transition probability alone does not establish a quantum channel: coherences and correlations with a reference must also be controlled. The constructions below leave no uncharged reference, flag or work system. They implement an approximation to the complete beta-swap defined in [the model](model.md).

## 1. Spin decomposition

An ensemble of $`n`$ spin-half bath particles decomposes as a direct sum of spin-$`j`$ representations,

```math
\mathcal H_B=\bigoplus_j V_j\otimes\mathbb C^{g_j},
\qquad
g_j={n\choose n/2-j}-{n\choose n/2-j-1}.
```

Here $`j=n/2,n/2-1,\ldots`$ down to zero or one-half, and nonexistent multiplicities are zero. Each spin has state $`\tau=\mathrm{diag}(q,1-q)`$ with fixed $`1/2\lt q\lt 1`$. Write $`b=(1-q)/q`$, $`h=-\ln b`$ and $`Z=e^{h/2}+e^{-h/2}`$. The bath density operator is $`e^{hJ_{B,z}}/Z^n`$. Conditional on spin $`j`$, multiplicities are uniformly mixed and the distance $`r=j-m`$ below the highest magnetic weight has distribution

```math
\Pr(r\mid j)=\frac{b^r}{\sum_{s=0}^{2j}b^s},
\qquad 0\le r\le 2j.
```

In particular, $`\mathbb E(r\mid j)\le b/(1-b)`$. Also, for any fixed $`0\lt \kappa\lt q-1/2`$, the probability of $`j\lt \kappa n`$ is exponentially small in $`n`$: the measured bath magnetic weight is a binomial up-count minus $`n/2`$, and $`j\ge |m|`$. The proof uses this concentration to bound errors on all outcomes, not to postselect.

Coupling the target spin half to the bath yields two possible total spins $`J=j\pm1/2`$. For a fixed $`J`$, call its two multiplicity branches $`a_J`$ (bath spin $`J-1/2`$) and $`b_J`$ (bath spin $`J+1/2`$). Schur's lemma gives the exact form of every allowed SU(2)-invariant unitary,

```math
U=\bigoplus_J I_{V_J}\otimes U_J,
```

where $`U_J`$ is an arbitrary unitary acting on the sum of the two multiplicity branches. Neither $`J`$ nor a magnetic weight is read out. The basis formula describes a single unitary.

## 2. The branch exchanges

1. In each total-spin block $`J`$, pair orthonormal multiplicity basis vectors of its two branches until the smaller branch is exhausted.
2. Exchange each pair exactly and leave unmatched vectors unchanged.
3. Use these exchanges independently for each $`J`$, and identically for each magnetic weight within $`J`$; discard the bath only after the unitary.

For example, if a block has three basis labels in $`a_J`$ and two in $`b_J`$, exchange two disjoint pairs and leave the last label in $`a_J`$ alone. This prescription commutes with all three total spin components and requires no directional reference apart from the supplied bath. It is an abstract collective unitary construction, not a local-gate synthesis bound.

The ratio of neighboring bath multiplicities is

```math
\frac{g_{j-1}}{g_j}
=\frac{(2j-1)(n/2+j+1)}
{(2j+1)(n/2-j+1)}.
```

When both sectors exist, $`g_{j-1}\ge g_j`$ holds exactly when $`4j^2\ge n+2`$. Thus, in typical sectors $`j\ge\kappa n`$, for sufficiently large $`n`$, the entire bath-$`j`$ branch of total spin $`J_-=j-1/2`$ is exchanged into bath spin $`j-1`$.

For a down target and bath magnetic weight $`m=j-r`$, the Clebsch–Gordan squared coefficients into $`J_+=j+1/2`$ and $`J_-`$ are

```math
u=\frac{r+1}{2j+1},\qquad
v=\frac{2j-r}{2j+1}.
```

The $`J_-`$ piece is transferred to bath spin $`j-1`$. Its down-output probability is $`v\,r/(2j-1)`$, from the coefficient for a down target in that smaller bath spin. The $`J_+`$ piece has down-output probability at most $`u`$ and ends in bath spin $`j`$ or $`j+1`$. These sectors are orthogonal. Therefore, conditional on any multiplicity state in a typical sector,

```math
\Pr(\downarrow\mid\downarrow;j,r)
\le \frac{r+1}{2j+1}+\frac{r}{2j-1}.
```

Averaging over the truncated geometric law and charging the exponentially small atypical contribution at error at most one yields down-input failure $`\delta=O_q(1/n)`$. The sharper optimal population limit and converse are separate results in [the population law](population-law.md). A slightly adjusted conserving rotation will attain the same prefactor for complete-channel error, as proved in [the diamond-prefactor construction](diamond-prefactor.md).

## 3. Coherence of the same construction

Because the input bath is invariant under z rotations and the joint unitary commutes with total $`J_z`$, the reduced channel is phase covariant. Its off-diagonal matrix units transform as

```math
\Lambda_U(|\uparrow\rangle\langle\downarrow|)
=c\,|\uparrow\rangle\langle\downarrow|,
\qquad
\Lambda_U(|\downarrow\rangle\langle\uparrow|)
=\bar c\,|\downarrow\rangle\langle\uparrow|.
```

The desired beta-swap has $`c=0`$. To bound $`|c|`$, initialize any pure bath basis vector with given $`j,m=j-r`$ and multiplicity label. Let the two final-bath vectors obtained by retaining the target's initial up or down value be $`f_\uparrow`$ and $`f_\downarrow`$. The corresponding coherence contribution is their inner product (up to complex conjugation). On typical $`j`$, split this overlap into the three orthogonal output bath spins. For each one, the following estimates use only Clebsch–Gordan coefficients and the fact that the relevant multiplicity subblock has norm at most one.

| Final bath spin | Bound on up-up amplitude | Bound on down-down amplitude |
| --- | --- | --- |
| $`j-1`$ | $`\sqrt{r/(2j+1)}`$ | $`\sqrt{r/(2j-1)}`$ |
| $`j+1`$ | $`\sqrt{(r+1)/(2j+3)}`$ | $`\sqrt{(r+1)/(2j+1)}`$ |
| $`j`$ | $`1`$ | $`(r+1)/(2j+1)`$ |

For bath spin $`j-1`$, the input up-target coefficient in $`J_-`$ gives the first factor and the output down-target coefficient gives the second. For bath spin $`j+1`$, the output up-target coefficient in $`J_+`$ and input down-target coefficient give the two bounds. If the output retains bath spin $`j`$ itself, then only the residual $`J_+`$ part can contribute because $`J_-`$ has been exchanged completely. The down-down amplitude has both the input and output coefficient $`\sqrt{(r+1)/(2j+1)}`$.

By orthogonality between distinct bath spins and Cauchy–Schwarz inside each one, the overlap is at most

```math
\frac{r}{\sqrt{(2j+1)(2j-1)}}+
\frac{r+1}{\sqrt{(2j+1)(2j+3)}}+
\frac{r+1}{2j+1}.
```

Average over multiplicity, $`r`$ and $`j`$, bounding atypical overlap by one. The geometric mean and linear typical $`j`$ give $`|c|=O_q(1/n)`$ for exactly the unitary used in the population construction.

## 4. Reference-safe error bound

Every allowed unitary preserves the total product state $`\tau^{\otimes(n+1)}`$ and hence the reduced channel preserves $`\tau`$. If the probability of up given down is $`1-\delta`$, the probability of down given up is $`b(1-\delta)`$. Both population matrix units consequently have trace-norm error from beta-swap at most $`2\delta`$. The off-diagonal matrix units have trace-norm error $`|c|`$.

For a target-reference state $`\rho=\sum_{s,t}|s\rangle\langle t|\otimes\rho_{st}`$, the diagonal-block trace weights sum to one, and positivity gives $`\|\rho_{\uparrow\downarrow}\|_1\leq\sqrt{\mathrm{Tr}\rho_{\uparrow\uparrow}\mathrm{Tr}\rho_{\downarrow\downarrow}}\leq1/2`$. Thus, using the trace-norm triangle inequality and multiplicativity on tensor products,

```math
\|[(\Lambda_U-\mathcal B_b)\otimes I](\rho)\|_1
\le 2\delta+|c|.
```

The state-input characterization of diamond norm for a difference of channels gives

```math
\delta\ \le\ \frac12\|\Lambda_U-\mathcal B_b\|_\diamond
\ \le \delta+\frac{|c|}{2}.
```

The lower bound simply tests the down input. The straightforward full branch exchange already gives complete-channel error $`O_q(1/n)`$; it also protects correlations with any external reference. Its residual coherence need not vanish. The stronger [adjusted conserving construction](diamond-prefactor.md) chooses a weak multiplicity-space rotation of order $`1/n`$ that exactly cancels the coherence for all sufficiently large bath sizes while preserving the sharp leading population coefficient. This makes the half-diamond error equal to the population failure for that adjusted channel.

## 5. Matched commuting-charge construction

If only $`J_z`$ is conserved, in a sector with $`k`$ total up spins the down-target subspace has dimension $`d_k={n\choose k}`$ and the up-target subspace has dimension $`a_k={n\choose k-1}`$. Exchange $`\min(a_k,d_k)`$ orthonormal computational basis vectors between the two target subspaces and fix unmatched vectors in each sector. Conditional on a down input and $`k`$ bath up spins, the initial bath is uniform on the $`d_k`$ labels. Therefore the resulting error is the exact rank-limited population optimum

```math
\delta_z=\sum_{k=0}^n \Pr(K=k)
\left[1-\min\left(1,\frac{a_k}{d_k}\right)\right],
\qquad K\sim\mathrm{Bin}(n,q).
```

The only way this exchange permutation can preserve coherence between up and down inputs with a common bath label is if both input basis vectors remain fixed. For a fixed bath up-count $`k`$, an unpaired down label can occur only if $`k\lt (n+1)/2`$, whereas an unpaired up label can occur only if $`k\gt (n-1)/2`$: the latter is in total-count sector $`k+1`$. Thus for odd $`n`$ there is no common bath up-count at which both residual sets are nonempty.

For even $`n\geq2`$, the only overlap in possible up-counts is $`k=n/2`$. At that count, each residual set has cardinality

```math
d_k-\binom n{k-1}=\frac{2d_k}{n+2},
```

so their total cardinality is at most $`d_k`$. The down residual labels in sector $`k`$ and the up residual labels in sector $`k+1`$ can be chosen independently; choose them disjoint and exchange the remaining matched labels. This makes $`c=0`$ exactly also for even $`n`$. No additional system is needed.

The population lower bound and the zero-coherence channel error upper bound therefore coincide for all $`n\geq1`$:

```math
e_n^{U(1)}=\delta_n^{U(1)}=\delta_z.
```

With the refined population asymptotic in [the population law](population-law.md), the half-diamond error is of order $`n^{-3/2}e^{-nD(1/2\|q)}`$ at fixed $`q`$.

These two complete-channel constructions use precisely the same product bath, permit arbitrary collective interaction within their respective symmetry classes, and differ only in whether two additional noncommuting spin components must be conserved.
