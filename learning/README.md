# Learn noncommuting-charge cooling

Take a polarized bath of otherwise identical spin-one-half particles and a target spin initially pointing down. An ordinary SWAP transfers the bath polarization to the target. A finite collection of bath spins can do much better: it can approximate the extremal Gibbs-preserving beta-swap. The key question is whether exact conservation of all three spin components changes how many bath spins must be supplied.

At fixed $`1/2\lt q\lt1`$, compare two unitary control models with the same product bath and target channel:

| Conservation requirement | Optimal complete-channel error order |
|---|---|
| Total z spin only | $`\exp[-\Theta_q(n)]`$ |
| All three total spin components | $`\Theta_q(1/n)`$ |

The sharp full-rotational-symmetry coefficient is also attained for the complete channel: $`\lim_{n\to\infty}n e_n^{SU(2)}=2(1-q)/(2q-1)^2`$. In the commuting case, disjoint unmatched bath labels make the finite-size population optimum exactly attainable in half-diamond distance. A deterministic weak rotation of the multiplicity exchange cancels coherence without changing the limiting population coefficient. [Read the prefactor proof](../science/diamond-prefactor.md).

Consequently the number of supplied bath spins needed for error $`\varepsilon`$ scales as $`\Theta_q(\log(1/\varepsilon))`$ and $`\Theta_q(1/\varepsilon)`$, respectively. This is a comparison of achievable error using unrestricted collective conserving unitaries, not a bound on their duration or gate count. The bounds include coherent target inputs, not merely a selected readout of a known down-spin.

## What if each bath spin becomes less polarized?

Take $`p=2q-1=1/\sqrt n`$. The mean longitudinal spin is then $`\sqrt n/2`$ and its standard deviation is close to the same value. In the [weak-polarization calculation](../science/weak-polarization.md) the optimal error tends to about $`0.275222`$ when all three components must be conserved. With one conserved component the error tends to zero. The [source bridge](MAJIDY_BRIDGE.md) explains why representing the bath by directions gives a bound without giving the device a direction record.

## Compare two target channels

Changing only the target to spin one and choosing the critical ratio $`r=(\sqrt5-1)/2`$ gives a different result: both symmetry classes have the sharp leading half-diamond error $`(1+r^2)/\sqrt{2\pi r^3n}`$. The [critical spin-one chapter](../science/critical-spin-one.md) follows branching rank counting, matched multiplicity exchanges, deterministic sign cancellation and the full Clebsch–Gordan Gram estimate; [finite checks](../science/critical-spin-one-finite.md) show a strictly higher invariant error at four bath spins. The [sister resource comparison](https://github.com/GoGoKo699/Thermal-Bath-Branching-Cost/blob/5628770dbec780545c71daa53d190d704790928c/science/iid-spin-bath.md) distinguishes the identical independent bath assumption from arbitrary bath-Hamiltonian design.

## Reading route

The single anchor is the 2023 Perspective by **Majidy, Braasch Jr., Lasek, Upadhyaya, Kalev and Yunger Halpern**, *Noncommuting conserved charges in quantum thermodynamics and beyond*. The [source bridge](MAJIDY_BRIDGE.md) identifies its relevant sections, maps its notation and develops the project's missing steps.

The [30-milestone project map](MILESTONES.md) gives a common sequence of project-level understanding targets: 12 background/preliminaries milestones and 18 narrative/innovation milestones. The first phase connects conservation, Gibbs preservation and spin representations; the second derives the matched optimum and the complete-channel comparison.

For a short initial route, read these in order:

1. [Model and beta-swap task](../science/model.md): understand what the target channel does, what the two conservation laws mean, and which resources are absent.
2. [Population law](../science/population-law.md): compare rank matching in magnetic sectors with the multiplicity exchange and leakage mechanism of full spin conservation.
3. [Channel and construction](../science/channel-and-construction.md): check the reference-safe complete-channel bounds, then [read the exact coherence cancellation](../science/diamond-prefactor.md) that attains the rotationally invariant sharp coefficient.
4. [Finite-bath example](../science/finite-bath.md): see how one, two and three supplied spins differ.
5. [Critical spin-one comparison](../science/critical-spin-one.md): explain why the leading symmetry penalty vanishes at criticality, even though the four-spin optima differ.
6. [Vanishing polarization](../science/weak-polarization.md) explains the angular cost, its channel interpretation and the condition for accurate transfer.
7. [Interpretation](../science/interpretation.md): recover the matched physical resource comparison, assumptions, limitations and connection with earlier work.

The [science index](../science/README.md) links the complete proof route. The [verification guide](../verification/README.md) describes reproducible finite calculations and their scope. The exact finite checks support the equations; the asymptotic theorems depend on the written arguments. The [primary references](../references/RELATED_WORK.md) identify the inherited scientific results; the single anchor remains distinct from the original research references.
