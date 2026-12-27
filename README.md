# Noncommuting Charge Cooling

**How much larger must a finite thermal reservoir be when an interaction must conserve three noncommuting spin components instead of just one?**

Consider a target spin one-half and a reservoir of $`n`$ independently prepared, identically polarized spins, with up probability $`1/2\le q\lt1`$. The task is to implement a beta-swap. It sends a down spin to up, reverses an up spin with the probability required to preserve the thermal state, and erases coherence. We apply one joint conserving unitary and discard the reservoir. We compare exact conservation of total z-spin with exact conservation of all three total spin components, without an extra reference system.

## Fixed bath polarization

Let $`e_n`$ be the minimum half-diamond distance to beta-swap. At fixed $`1/2\lt q\lt1`$,

~~~math
\begin{aligned}
e_n^{U(1)}&=\mathbb E_{K\sim\mathrm{Bin}(n,q)}
  \left[\max\left(0,1-\frac{K}{n-K+1}\right)\right]\\
&=\Theta_q\left(n^{-3/2}e^{-nD(1/2\Vert q)}\right),\\
\lim_{n\to\infty} n e_n^{SU(2)}&=\frac{2(1-q)}{(2q-1)^2},\\
D(1/2\Vert q)&=-\frac12\log(4q(1-q)).
\end{aligned}
~~~

| Exact conservation | Optimal bath-spin cost for error at most $`\epsilon`$ |
| --- | --- |
| Total z-spin only | $`\Theta_q(\log(1/\epsilon))`$ |
| All three total spin components | $`\frac{2(1-q)}{(2q-1)^2\epsilon}(1+o(1))`$ |

The additional noncommuting charges change the reservoir-size law from logarithmic to inverse-linear in the desired accuracy. The sharp non-Abelian coefficient applies to the entire channel, even on inputs entangled with a reference. This is not a gate-count, cooling-time or arbitrary-input reset theorem.

### Why the rates differ

For z-spin conservation alone, the bottleneck is a rare binomial sector in which there are fewer cooled target states than initially hot target states. A reversible sector exchange saturates that rank bound and can erase coherence. For all-component conservation, typical angular-momentum sectors themselves have unavoidable Clebsch–Gordan leakage. Matching exchanges between adjacent bath-spin multiplicity branches attain the population coefficient; weak deterministic rotations of the same exchanges remove residual target coherence without increasing that coefficient.

The effect appears at small sizes, too. For example, a maximally mixed target and a bath with $`q=0.7`$ give:

| Bath and control | Maximum target up probability |
| --- | ---: |
| One or two spins, either model | 0.700000 |
| Three spins, all three charges | 0.720759 |
| Three spins, z only | 0.742000 |
| Ideal beta-swap | 0.785714 |

See the [exact finite-bath analysis](science/finite-bath.md) for the three-spin optimum and an attaining unitary.

## A weakly polarized reservoir

What happens if a larger bath has less polarization per spin? Put $`p=2q-1`$. For **any** $`p\to0`$ as $`n\to\infty`$, the [weak-polarization law](science/weak-polarization.md) gives

~~~math
e_n^{SU(2)}
\sim\int_0^1 x^2 e^{-np^2(1-x^2)/2}\,dx .
~~~

With all components conserved, **the error vanishes exactly when $`np^2\to\infty`$**. A single rule for exchanging multiplicity labels attains the law without knowing $`p`$. The error measures how uncertain the bath direction remains, even though the unitary never measures that direction.

For example, take $`p=1/\sqrt n`$. The optimal error tends to about $`0.275222`$ under full spin conservation. Under z-spin conservation alone it falls as $`0.166631/\sqrt n`$.

## Critical spin-one branching

For a spin-one rather than a spin-half target, let the energies be 0, 1, 2, fix the critical Gibbs ratio $`r=(\sqrt5-1)/2`$, and target the dephasing channel that sends both excitations to ground and the ground to the excited mixture $`(r,r^2)`$. Use the same independent spin-half reservoir and the same two conservation laws. Write $`p_k=\binom nk r^k/(1+r)^n`$ and $`B_n=\max_k(p_k+r^2p_{k-1})`$. The [complete-channel theorem](science/critical-spin-one.md) gives

~~~math
\begin{aligned}
B_n&\le e_n^Z\le e_n^{SU(2)}\le B_n+O(n^{-1}),\\
\lim_{n\to\infty}\sqrt n\,e_n^Z
&=\lim_{n\to\infty}\sqrt n\,e_n^{SU(2)}
=\frac{1+r^2}{\sqrt{2\pi r^3}}.
\end{aligned}
~~~

Unlike the original qubit task, the leading error is governed by branching rather than the smaller recoupling correction. Both gap-one coherences, their transfers and the gap-two coherence are controlled by one deterministic invariant unitary. The [finite analysis](science/critical-spin-one-finite.md) also certifies a strict four-bath-spin separation: the z-only optimum is $`B_4=2\sqrt5-4\approx0.472136`$, while the invariant optimum lies between approximately 0.474365079 and 0.4985.

**Sister:** [Thermal-Bath-Branching-Cost](https://github.com/GoGoKo699/Thermal-Bath-Branching-Cost) compares arbitrary engineered thermal baths with the [identical-spin resource law](https://github.com/GoGoKo699/Thermal-Bath-Branching-Cost/blob/5628770dbec780545c71daa53d190d704790928c/science/iid-spin-bath.md). At criticality arbitrary-spectrum bath dimension has optimal order $`\exp(\Theta(1/\varepsilon))`$, while the fixed independent spins require $`\exp(\Theta(1/\varepsilon^2))`$ under either symmetry. The different rate concerns the bath-supply restriction, not a stronger conservation law on the same bath.

## Explore the result

- [Scientific account](science/README.md): precise task, converse and constructive bounds, boundary behavior.
- [Complete-channel coefficient](science/diamond-prefactor.md): deterministic coherence cancellation.
- [Critical spin-one channel](science/critical-spin-one.md): sharp leading branching law under both symmetries; [finite certificates](science/critical-spin-one-finite.md).
- [Verification](verification/README.md): finite-size calculations and direct matrix checks.
- [Related work](references/RELATED_WORK.md): finite-bath cooling, non-Abelian thermodynamics and covariant purification.
- [Learning route](learning/README.md) and [30 milestones](learning/MILESTONES.md): from the review of noncommuting charges to the new spin-sector arguments.
- [Machine-readable orientation](llms.txt).

## Scope

These laws count independent bath spins under exact conservation and unrestricted collective unitaries. The qubit results cover fixed interior and vanishing polarization. The spin-one result uses the specified critical ratio. Gate synthesis, interaction time and approximate conservation remain outside the comparison. See [related work](references/RELATED_WORK.md) for the scope of the literature review.

## Reproduce the crossover checks

From the repository root with Python 3.10 or later and NumPy, run

~~~bash
python verification/check_weak_polarization.py
~~~

The [verification guide](verification/README.md) lists the remaining checks and their dependencies.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
