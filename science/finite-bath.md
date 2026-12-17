# First useful bath size and an exact three-spin optimum

Does noncommuting-charge conservation forbid raising the target polarization above the bath altogether? No. The distinction is already measurable with three bath spins.

Fix $`1/2<q<1`$, let $`a=q(1-q)`$ and start the target in $`I/2`$. In the same model as [the main result](model.md), use precisely $`n`$ identically polarized spin-half bath particles and a single joint SU(2)-invariant unitary. Allow no other system, measurement, or postselection. The objective in this section is the target's up probability, not complete-channel diamond accuracy.

## 1. Exact threshold at three bath spins

For baths of one and two spins, the optimal up probability is exactly $`q`$. This holds even if we impose only z-spin conservation, by the rank-limited formula in [the population law](population-law.md); SWAP with one bath spin attains it while conserving all spin components.

With three bath spins and only z-spin conservation, the sector counts give

~~~math
p_{\uparrow,z}^{\max}
=q+\frac{a(2q-1)}2.
~~~

With simultaneous conservation of all three spin components, the exact optimum is

~~~math
p_{\uparrow,\mathrm{SU(2)}}^{\max}
=q+\frac{a(2q-1)(3-2a)}{18(1-2a)}.
~~~

Since $`a\in(0,1/4)`$, this is strictly greater than $`q`$ and strictly less than the z-conserving optimum. For example, at $`q=0.7`$ the three bounds are:

| Allowed control and bath size | Up probability from $`I/2`$ |
| --- | ---: |
| One or two bath spins, either conservation law | 0.700000 |
| Three bath spins, all three charges | 0.720759 |
| Three bath spins, z charge only | 0.742000 |

The infinite-bath beta-swap target is $`1-(1-q)/(2q)\approx0.785714`$ at this polarization. None of these probabilities is an arbitrary-input reset guarantee.

## 2. Reduction to a weighted overlap

Let $`P=|\uparrow\rangle\langle\uparrow|\otimes I_B`$, $`\gamma=\tau^{\otimes4}`$, and define

~~~math
T(U)=\operatorname{Tr}(\gamma PUPU^\dagger).
~~~

The input state is $`\gamma[P/(2q)+(I-P)/(2(1-q))]`$. Every invariant unitary commutes with $`\gamma`$; using $`\operatorname{Tr}(\gamma P)=q`$ gives

~~~math
p_\uparrow(U)
=\frac{q^2-(2q-1)T(U)}{2a}.
~~~

Thus maximizing the up probability is equivalent to minimizing $`T(U)`$.

Three bath spins have total bath spins $`1/2`$ (multiplicity two) and $`3/2`$ (multiplicity one). After coupling the target, total spins $`J=0,1,2`$ have multiplicities $`2,3,1`$ respectively. Only the $`J=1`$ block mixes bath-spin branches; its decomposition has dimensions two and one.

For a fixed $`J,M`$, the target-up projector's diagonal block equals $`p_A I`$ on the bath-$`(J-1/2)`$ branch and $`p_BI`$ on the bath-$`(J+1/2)`$ branch, with

~~~math
p_A=\frac{J+M}{2J},\qquad
p_B=\frac{J+1-M}{2J+2}.
~~~

An absent branch is omitted. The only off-diagonal blocks connect neighboring $`J,J+1`$ at the same $`M`$ through their common bath spin. Each is a signed identity embedding with coefficient magnitude

~~~math
k_{J,M}=\frac{\sqrt{(J+1)^2-M^2}}{2J+2}.
~~~

These formulas are the usual spin-half Clebsch–Gordan coefficients. The Gibbs weight of each multiplicity basis vector at fixed total $`M`$ is $`q^{M+2}(1-q)^{2-M}`$.

## 3. Optimization over the multiplicity unitaries

Write the $`J=1`$ multiplicity unitary in two-plus-one block form. The cosine-sine decomposition forces its two-dimensional same-branch block to have singular values $`1,x`$, and the other same-branch scalar to have magnitude $`x`$, for a single variable $`0\le x\le1`$. The diagonal-block contributions to $`T`$ depend only on $`x^2`$, so orientations and phases in those blocks do not affect those contributions.

The cross-block terms have the form $`2w_0\operatorname{Re}\operatorname{Tr}(A U_0^\dagger)`$ and $`2w_1\operatorname{Re}(U_2\bar D)`$, where $`A`$ is the two-plus-two same-branch block, $`D`$ the one-plus-one same-branch scalar, and $`w_0,w_1>0`$ are thermal-weighted squared Clebsch–Gordan coefficients. Trace norm bounds give minima $`-2w_0(1+x)`$ and $`-2w_1x`$. These are simultaneously attainable.

Indeed, choose $`U_0=-I_2`$, $`U_2=-1`$, and order the $`J=1`$ branch labels as two for the bath spin $`1/2`$, then one for bath spin $`3/2`$. Set

~~~math
U_1=\begin{pmatrix}
1&0&0\\
0&x&-\sqrt{1-x^2}\\
0&\sqrt{1-x^2}&x
\end{pmatrix}.
~~~

Use the identical block for every $`M`$ in the corresponding total spin. The resulting full unitary preserves total spin exactly. This shows the cross-term minimization is not a relaxation of the unitary constraint.

For completeness, the weighted-overlap contributions can be evaluated without constructing any four-spin matrices. Define

~~~math
v=\sum_{M=-1}^{1}q^{M+2}(1-q)^{2-M}
\left(\frac{3M}{4}\right)^2
=\frac{9a(1-2a)}{16},
~~~

and for $`J=0,1`$ define

~~~math
w_J=\sum_{M=-J}^{J}q^{M+2}(1-q)^{2-M}k_{J,M}^2.
~~~

One obtains

~~~math
w_0=\frac{a^2}{4},
\qquad
w_1=\frac{3a-2a^2}{16},
\qquad
w_0+w_1=\frac{a(3+2a)}{16}.
~~~

The first diagonal-block term follows from writing $`P_{1,M}=p_BI+(p_A-p_B)\Pi_A`$ with rank-two projector $`\Pi_A`$. Its trace after conjugation includes $`(p_A-p_B)^2\|\Pi_AU_1\Pi_A\|_F^2=(3M/4)^2(1+x^2)`$; all other diagonal contributions are constant in $`x`$. Together with the two cross terms, for the optimized phases the minimized weighted overlap is a quadratic,

~~~math
T_{\min}(x)=\mathrm{const}+vx^2-2(w_0+w_1)x.
~~~

The optimal $`x`$ is therefore

~~~math
x_*=\frac{3+2a}{9(1-2a)}\in[0,1].
~~~

Evaluating the constant using the diagonal blocks above, the resulting maximum population at fixed $`x`$ is equivalently

~~~math
p_\uparrow(x)=q+\frac{a(2q-1)(3-2a)}{18(1-2a)}
-\frac{9(2q-1)(1-2a)}{32}(x-x_*)^2.
~~~

This proves the displayed exact optimum against every permitted SU(2)-invariant unitary, not only the explicit rotation. In particular, the fixed, temperature-independent choice $`x=1/3`$ yields

~~~math
p_\uparrow(1/3)=q+\frac{a(2q-1)}6>q
~~~

throughout $`1/2<q<1`$.

## 4. Significance and limits

The first three-spin improvement is a deterministic collective operation that overshoots the bath's up polarization even while preserving all three total-spin charges. Its success does not depend on measuring spin sectors, conditioning on outcomes, a pure work ancilla, or preparing a correlated reservoir. The sharp finite-bath optimum also exhibits a strict penalty from transverse conservation. It is a small, exactly analyzable instance of the larger comparison in [the population law](population-law.md) and the [complete channel guarantee](channel-and-construction.md).

The optimum in this section is for the population objective from $`I/2`$. It is not a proof that the same unitary minimizes complete-channel half-diamond error at three spins.

The [finite verifier](../verification/check_channel_and_finite.py) constructs the actual conserving unitary, checks its commutators with physical total-spin generators, evaluates all four qubit matrix units of the implemented channel, and checks the exact thermal-weighted quadratic with rational arithmetic.
