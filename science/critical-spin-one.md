# Critical branching with a spin-one target

The [qubit beta-swap theorem](diamond-prefactor.md) establishes a sharp difference between single-component and all-component conservation for an identical product reservoir. A multilevel target can instead be limited by a branching bottleneck that dominates the non-Abelian recoupling loss. This chapter gives a sharp leading law for that regime, independently of finite numerical optimization.

## 1. One fixed bath and one specified channel

The target is spin one with energy basis $`\lvert e\rangle`$, $`e=0,1,2`$, and z-spin weight $`1-e`$. Each bath spin one-half has energies 0 and 1 and unit-gap Gibbs state $`\tau=\operatorname{diag}(1,r)/(1+r)`$. Fix the positive root $`r=(\sqrt 5-1)/2`$. The branching is critical because $`r+r^2=1`$. The ideal channel $`\mathcal T`$ destroys every coherence and maps basis states as follows:

| Input | Output |
|---|---|
| $`\lvert0\rangle`$ | $`r\lvert1\rangle\langle1\rvert+r^2\lvert2\rangle\langle2\rvert`$ |
| $`\lvert1\rangle`$ or $`\lvert2\rangle`$ | $`\lvert0\rangle\langle0\rvert`$ |

The ideal channel preserves the target Gibbs state proportional to $`\operatorname{diag}(1,r,r^2)`$. As in the qubit model, allow only one arbitrary joint unitary on the target and $`n`$ independent bath spins, then discard the bath. Require exact commutation either with total z-spin or with all three components. No external reference frame, catalyst, control system prepared separately, measurement or postselection is allowed. A passive mathematical reference in the half-diamond distance is not an implementation resource.

Denote the optimal half-diamond errors by $`e_n^Z`$ and $`e_n^{SU(2)}`$. Write $`q_{\downarrow}=r/(1+r)=r^2`$ for the bath down probability (the original qubit theorem uses the *up* probability $`q`$). Define

~~~math
b_k=\binom nk,\quad p_k=\frac{b_k r^k}{(1+r)^n},\quad B_n=\max_k\{p_k+r^2p_{k-1}\},
~~~

with zero values outside the support.

**Theorem.** Both optimal channel errors satisfy

~~~math
\boxed{B_n\le e_n^Z\le e_n^{SU(2)}\le B_n+O(n^{-1})}.
~~~

The implied constants are independent of $`n`$ at this fixed $`r`$. In particular,

~~~math
\begin{aligned}
e_n^Z\sim e_n^{SU(2)}&\sim\frac{C_*}{\sqrt n},\\
C_*&=\frac{1+r^2}{\sqrt{2\pi r^3}}\approx1.134720466.
\end{aligned}
~~~

The upper bound is realized by a deterministic all-component-conserving unitary and applies to the complete channels. The [finite-bath analysis](critical-spin-one-finite.md) gives exact results at two and three bath spins, the exact z-only optimum at four, and a strict four-spin symmetry separation. It does not determine the exact four-spin invariant optimum.

## 2. Branching rank converse

Let $`t`$ be the conserved total excitation. The sector's ground-target subspace has dimension $`b_t`$; its two excited-target subspaces have dimensions $`b_{t-1}`$ and $`b_{t-2}`$. For any z-conserving unitary, a ground-target input retains ground probability at least

~~~math
\sum_t\frac{r^t}{(1+r)^n}[b_t-b_{t-1}-b_{t-2}]_+,
~~~

where $`[x]_+=\max(0,x)`$. Indeed, the ground-to-excited subblock has rank at most the combined excited dimension; its squared Frobenius norm cannot exceed that rank. Each bath weight is constant in that sector. The ideal ground-target output has no ground probability, so this is a half-diamond lower bound.

The successive ratio $`b_{t-1}/b_t=t/(n-t+1)`$ is increasing on the binomial support, so $`b_{t-1}/b_t+b_{t-2}/b_t`$ is nondecreasing. The positive differences occupy an initial interval. The cumulative signed sum through index $`k`$ telescopes, since $`r+r^2=1`$:

~~~math
\sum_{t\le k}(p_t-rp_{t-1}-r^2p_{t-2})=p_k+r^2p_{k-1}.
~~~

Taking the maximum shows that the rank bound is exactly $`B_n`$. Every all-component-conserving unitary also conserves z.

## 3. An effective multiplicity problem

The bath spin decomposition uses spin $`j=n/2-l`$, $`0\le l\le\lfloor n/2\rfloor`$, with multiplicity $`g_l=b_l-b_{l-1}`$. Set this to zero outside the range. In a spin basis state $`\lvert j,j-h,\alpha\rangle`$ ($`0\le h\le2j`$, $`1\le\alpha\le g_l`$) the probability is $`r^{l+h}/(1+r)^n`$.

Choose a fixed central interval for $`l/n`$ around $`q_{\downarrow}`$, contained in $`(0,1/2)`$. Then $`j\ge cn`$ for fixed $`c\gt0`$, the conditional distribution of $`h`$ has bounded geometric moments, and the complement has exponentially small probability by the binomial tail bound (probability at $`l`$ is at most $`p_l/(1-r)`$). Temporarily extend the geometric weight to all nonnegative $`h`$ and normalize:

~~~math
\begin{aligned}
Z_n&=\sum_l\frac{g_l r^l}{(1+r)^n(1-r)}=1+O(e^{-cn}),\\
w_l&=\frac{r^l}{(1+r)^n(1-r)Z_n},\quad W_l=g_lw_l.
\end{aligned}
~~~

Here and below the positive tail exponent may change. On the central interval the omitted geometric tail starts at $`2j+1\ge2cn`$; the complement already has exponentially small probability. Thus the bookkeeping normalization alters the physical distribution by exponentially small mass. It is an intermediate mathematical model, not a different supplied bath.

Group effective states $`\lvert e,l,\alpha\rangle`$ by $`t=l+e`$. Each block has dimensions $`d_e=g_{t-e}`$. For $`d_1+d_2\gt0`$ put

~~~math
f_t=\min\left(1,\frac{d_0}{d_1+d_2}\right),
~~~

and otherwise take $`f_t=1`$. Choose integer match counts $`M_{t,e}`$, $`e=1,2`$, with sum $`\min(d_0,d_1+d_2)`$ and $`|M_{t,e}-f_td_e|\le1`$ by flooring and allocating the last match to a remaining label. Exchange each matched excitation basis label with a distinct ground label and fix the others. This is a reversible permutation; the fraction of matches for each excitation is balanced up to integer rounding.

The ground-input residual in the effective channel is

~~~math
\widetilde B_n=\sum_t w_t[g_t-g_{t-1}-g_{t-2}]_+
=\max_t(W_t+r^2W_{t-1}).
~~~

The equality follows by the same telescoping argument: the ratio

~~~math
\frac{g_{t-1}}{g_t}=\frac{t(n-2t+3)}{(n-t+2)(n-2t+1)}
~~~

is increasing on the support. Moreover

~~~math
W_l=\frac{p_l-rp_{l-1}}{(1-r)Z_n}
~~~

on the multiplicity support. Uniformly in $`l`$, $`|p_l-p_{l-1}|=O(n^{-1})`$: Fourier inversion bounds the difference by a constant times $`\int_0^\pi u\exp(-cn u^2)\,du`$. Beyond the multiplicity support the binomial probabilities are exponentially small. Consequently $`\widetilde B_n=B_n+O(n^{-1})`$.

For the excitation-input failures $`\delta_1,\delta_2`$, integer rounding costs exponentially little (each rounding error has weight at most $`w_l`$). Hence

~~~math
\delta_e=\sum_l W_l(1-f_{l+e})+O(e^{-cn}),\qquad e=1,2.
~~~

On the central interval the multiplicity ratios are smooth rational functions of $`t`$ with bounded $`O(n^{-1})`$ increments. The function $`\min(1,1/x)`$, extended continuously at zero, is Lipschitz on the nonnegative half-line, so $`f_t`$ also has increments $`O(n^{-1})`$ there. The remaining probability is exponentially small, giving $`\delta_1-\delta_2=O(n^{-1})`$.

A matched ground-to-excitation exchange has weights $`w_t`$ and $`w_{t-e}=r^{-e}w_t`$ for the two corresponding target inputs. Thus

~~~math
P(e\mid0)=r^e(1-\delta_e),\qquad
\widetilde B_n=r\delta_1+r^2\delta_2.
~~~

The population column total-variation errors are precisely $`\widetilde B_n,\delta_1,\delta_2`$. Their maximum is $`B_n+O(n^{-1})`$ because the two excitation errors agree to that order and $`r+r^2=1`$.

## 4. One deterministic signed permutation controls coherence

For a fixed $`l`$, each multiplicity label $`\alpha`$ has three possible input target levels in three different effective blocks. The permutation sends them to three target values and three bath labels. Group the labels by the triple of output target values and by the three pairwise indicators of equality of the output bath labels. There are at most $`27\cdot8`$ groups at each $`l`$.

Divide each group into quartets. Assign the three target-level inputs the three mutually orthogonal sign columns (+,+,+,+), (+,+,-,-), (+,-,+,-) on that quartet. Append the signs to the columns of the permutation. Every coefficient of an off-diagonal matrix unit $`\lvert e\rangle\langle f\rvert`$ with $`e\ne f`$ has contributions precisely from matching output bath labels, weighted by products of these signs and the common $`w_l`$. All contributions of a complete quartet cancel; each group leaves at most three labels. Thus every effective off-diagonal coefficient is $`O(n(1+r)^{-n})`$, without changing any populations.

This controls *both* gap-one inputs $`\lvert0\rangle\langle1\rvert`$ and $`\lvert1\rangle\langle2\rvert`$, their cross transfers, and the gap-two input $`\lvert0\rangle\langle2\rvert`$. The signs are part of the chosen unitary; no randomization or separate dephasing is implemented.

For the population part of the reduced channel difference, the half-diamond distance is the largest column total-variation distance. Indeed, on a target-reference input state its diagonal target blocks $`\rho_{ee}`$ are positive and their traces sum to one; the triangle inequality bounds the trace distance by that largest column error, attained on the corresponding basis input. The omitted coherence entries have exponentially small diamond norm because the target dimension is fixed. The effective channel therefore has half-diamond error $`B_n+O(n^{-1})`$.

## 5. Lift to a physical rotationally invariant unitary

A bath spin $`j`$ coupled to target spin one admits total spins $`J=j-1,j,j+1`$ when $`j\ge1`$. In a sector with $`t=n/2+1-J`$, the bath branches correspond to the effective labels $`l=t-e`$. Choose the above signed permutation on this multiplicity space tensored with the identity on the spin-$`J`$ irrep. At boundaries where not all three bath branches exist or a branch has $`j\lt1`$, choose identity instead. These boundary blocks affect only exponentially unlikely input sectors for large $`n`$. This is an exact SU(2)-invariant physical unitary with no measurement or selective control of the magnetic weight $`M`$.

Use Clebsch–Gordan phases for coupling bath $`j`$ then target spin 1. Write $`m_b=j-h`$ and $`m=1-e`$. The dominant total spin is $`J=j+m`$. Its three Clebsch–Gordan coefficients, for $`m=1,0,-1`$ respectively, are

~~~math
\begin{aligned}
&\sqrt{\frac{(j+m_b+1)(j+m_b+2)}{2(j+1)(2j+1)}},\\
&\frac{m_b}{\sqrt{j(j+1)}},\\
&\sqrt{\frac{(j+m_b)(j+m_b-1)}{2j(2j+1)}}.
\end{aligned}
~~~

For $`h\le j/2`$ they are nonnegative and differ from one by $`O((h+1)/j)`$. Other coefficients are $`O(\sqrt{(h+1)/j})`$ by normalization. Discarding the tail $`h\gt j/2-O(1)`$ in the estimate (not in the operation) costs exponentially small probability for central $`j`$.

Condition on initial bath $`(j,h)`$, averaging uniformly over multiplicity labels. For a target transition $`e\to a`$ and given output bath spin $`j'`$, let $`A`$ be the matrix of amplitudes from initial multiplicity labels to final ones. It is a sum of at most three products of input/output Clebsch–Gordan coefficients and rectangular subblocks of the chosen multiplicity unitaries. Each subblock has operator norm at most one. z-conservation gives $`m_b'=m_b+a-e`$.

The two Clebsch–Gordan factors are simultaneously dominant exactly when $`j'=j+a-e`$. Then $`h'=h`$, the dominant product is $`1+O((h+1)/j)`$, and each other product has two small factors. Thus $`A`$ differs from its effective subblock in operator norm by $`O((h+1)/j)`$. For any other $`j'`$ each product has at least one small factor, so $`\|A\|_{\mathrm{op}}=O(\sqrt{(h+1)/j})`$. The only possibilities have $`|j'-j|\le2`$ and $`|h'-h|\le4`$.

A channel coefficient from $`\lvert e\rangle\langle f\rvert`$ to $`\lvert a\rangle\langle b\rvert`$ vanishes unless $`a-e=b-f`$ by z-covariance. Otherwise the trace over the bath gives a normalized Frobenius Gram of the two amplitude matrices at each initial $`(j,h)`$ and final $`j'`$. Equality of the energy shifts implies that the dominant $`j'`$ relation is the same for both matrices. On that branch the Gram differs from the effective one by $`O((h+1)/j)`$. On every other branch both amplitude matrices are small, giving again $`O((h+1)/j)`$, *not* a square-root error. Explicitly $`\|A\|_F\le\sqrt{g_l}\|A\|_{\mathrm{op}}`$; Cauchy–Schwarz on the normalized Gram removes the multiplicity dimension. There are at most five final $`j'`$ values.

Averaging with $`j\ge cn`$ on the central interval and the bounded geometric mean of $`h`$ makes the discrepancy $`O(1/n)`$ for every coefficient. The exceptional spin sectors, high-h tail and fictitious normalization contribute exponentially small mass. In fixed target dimension, the diamond norm of a channel discrepancy is bounded by a constant times its largest matrix-unit coefficient: expand an arbitrary target-reference state into its nine blocks and use $`\|\rho_{ef}\|_1\le\sqrt{\operatorname{Tr}\rho_{ee}\operatorname{Tr}\rho_{ff}}`$. The full physical channel is therefore within $`O(1/n)`$ half-diamond distance of the effective one. This proves the claimed upper bound for all-component conservation and hence for z-only conservation.

## 6. Leading law, reservoir dimension, and the comparison boundary

By the local central limit theorem for the fixed-parameter binomial, its maximal probability is $`(2\pi n q_{\downarrow}(1-q_{\downarrow}))^{-1/2}(1+o(1))`$. Two adjacent probabilities near its mode attain this same leading value, while each probability is at most the maximum. Since $`q_{\downarrow}(1-q_{\downarrow})=r^3`$, it follows that $`B_n\sim C_*/\sqrt n`$ as asserted. Inverting gives the leading required number of supplied particles:

~~~math
\begin{aligned}
n_{\min}(\varepsilon)&=\frac{C_*^2}{\varepsilon^2}(1+o(1)),\\
D_{\min}(\varepsilon)&=\exp\!\left(\frac{(\ln2)C_*^2}{\varepsilon^2}(1+o(1))\right).
\end{aligned}
~~~

Ignoring unused bath spins shows that the error is nonincreasing with supplied spin count. The dimension formula charges the entire independent spin-half bath, of dimension $`2^n`$. For the same critical branching target, sufficiently engineered arbitrary-spectrum finite thermal baths instead have dimension cost $`\exp(\Theta(1/\varepsilon))`$; see [Thermal-Bath-Branching-Cost](https://github.com/GoGoKo699/Thermal-Bath-Branching-Cost/blob/main/science/iid-spin-bath.md). The resource models are different. In the identical product reservoir, the critical multilevel branching deficit dominates the $`O(n^{-1})`$ recoupling discrepancy; in contrast, the qubit beta-swap has exponential versus inverse-linear error under the two conservation laws. This is a counterpoint to a universal leading penalty from additional noncommuting charges, not a contradiction of the qubit result.

The theorem does not show equality of the two finite-size optima or their subleading terms, efficient circuit synthesis, a cooling-time bound, or a generalization to arbitrary spin, temperature or correlated bath. See the [finite-size exact and interval witnesses](critical-spin-one-finite.md), [verification](../verification/README.md) and [related-work boundary](../references/RELATED_WORK.md).
