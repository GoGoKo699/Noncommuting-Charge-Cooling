# Noncommuting Charge Cooling

**How much larger must a finite thermal reservoir be when an interaction must conserve three noncommuting spin components instead of just one?**

Consider a target spin and a reservoir of $`n`$ independently prepared, identically polarized spins, with up probability $`1/2\lt q\lt1`$. The task is the complete Gibbs-preserving beta-swap channel, not unconditional replacement by a pure state. Only a single joint conserving unitary and discarding the reservoir are permitted. We compare exact conservation of total z-spin with exact conservation of all three total spin components, without an extra reference system.

## Main result

Let $`e_n`$ be the minimum half-diamond distance to beta-swap. At fixed $`q`$,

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

## Explore the result

- [Scientific account](science/README.md): precise task, converse and constructive bounds, boundary behavior.
- [Complete-channel coefficient](science/diamond-prefactor.md): deterministic coherence cancellation.
- [Verification](verification/README.md): finite-size calculations and direct matrix checks.
- [Related work](references/RELATED_WORK.md): finite-bath cooling, non-Abelian thermodynamics and covariant purification.
- [Learning route](learning/README.md) and [30 milestones](learning/MILESTONES.md): from the review of noncommuting charges to the new spin-sector arguments.
- [Machine-readable orientation](llms.txt).

## Scope

The theorem concerns independent finite-spin baths, exact conservation, globally permitted unitaries and fixed nonzero imperfect polarization. It is not uniform as polarization tends to zero and does not give efficient gate synthesis. The related-work comparison is targeted, not an exhaustive priority claim.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
