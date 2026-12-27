# From noncommuting charges to finite-spin cooling

A spin can exchange polarization with a bath without violating conservation of total spin. But the ability to conserve one component does not imply the ability to conserve all three. This project asks how much a finite bath costs when the desired operation is a specific extremal population transfer, including its action on coherent inputs.

## One selected source

**Shayan Majidy, William F. Braasch Jr., Aleksander Lasek, Twesh Upadhyaya, Amir Kalev, and Nicole Yunger Halpern, *Noncommuting conserved charges in quantum thermodynamics and beyond*.** Nature Reviews Physics **5**, 689–698 (2023), [DOI: 10.1038/s42254-023-00641-9](https://doi.org/10.1038/s42254-023-00641-9). Read the [authors' open copy of the published article](https://quantumsteampunk.umiacs.io/public/docs/Majidy_23_Noncommuting_NatRevPhys.pdf) or [arXiv:2306.00054v2](https://arxiv.org/abs/2306.00054v2), revised 7 September 2023. Section numbering and equation labels below refer to the open [v2 preprint PDF](https://arxiv.org/pdf/2306.00054v2).

The review supplies the thermodynamic setting and the reason rotational symmetry constrains dynamics. Its discussion of the non-Abelian thermal state and representations is particularly relevant. The binomial and Schur-sector optimizations, precise Clebsch–Gordan weights, finite-bath coherence control, and matched resource law are supplied by this project's scientific account, not asserted as results of the review. The [primary research literature](../references/RELATED_WORK.md) remains necessary for scientific attribution and does not constitute a second educational anchor.

| Targeted reading (one anchor) | Connection to the project |
|---|---|
| §I, Introduction and collective spin-exchange example | M01–M04: local spin components, globally conserved sums, and commuting versus noncommuting charges. |
| §II, Early work, especially Eqs. (3)–(4) and the resource-theory discussion | M05–M08: generalized Gibbs weights and restrictions on available operations. The project assumes the supplied bath state rather than proving thermalization. |
| §III, New physics, Wigner–Eckart discussion | M10–M11, M17–M19: label states by total spin and magnetic weight; understand angular-momentum coupling coefficients. Specific spin-half formulas are derived here. |
| Appendix A, Schur's lemma and non-Abelian symmetry | M10, M17–M20: the degeneracy mechanism. Use the project's explicit factor-space convention, which distinguishes the multiplicity of an irrep from its dimension. |
| §III and §V, Outlook | M28–M30: symmetry can restrict control; distinguish the finite-bath operation from dynamical equilibration or claims about general thermalization speeds. |

## Conventions and the physical task

Work in units with $`\hbar=1`$. The target $`S`$ is spin one-half. The bath $`B`$ consists of exactly $`n`$ spins, each in the same state $`\tau=\mathrm{diag}(q,1-q)`$ in the up/down basis, where $`1/2\lt q\lt1`$. The resource is the initially supplied number of bath spins, not their Hilbert-space dimension and not a number of repeated experiments.

| Review notation | Project specialization |
|---|---|
| Small system and environment, $`\mathcal S,\mathcal E`$ | Target $`S`$ and bath $`B`$, a tensor product of $`n`$ independent qubits |
| Globally conserved $`Q_a^{\mathrm{tot}}`$ | $`J_a=J_{S,a}+J_{B,a}`$ for $`a=x,y,z`$ |
| Generalized thermal state | $`\tau^{\otimes n}=e^{hJ_{B,z}}/Z^n`$, with $`h=\ln[q/(1-q)]`$ |
| Spin and magnetic quantum numbers | $`j,m`$ for a bath irrep, $`J,M`$ for a total-system irrep |
| Irrep space and multiplicity | $`V_j`$ of dimension $`2j+1`$ and $`\mathbb C^{g_j}`$ of dimension $`g_j`$ |

An admissible operation is a joint unitary commuting either with $`J_z`$ only or with all three $`J_x,J_y,J_z`$. Its target output is obtained by the partial trace over the bath:

```math
\Lambda_U(\rho)=\mathrm{Tr}_B[U(\rho\otimes\tau^{\otimes n})U^\dagger].
```

Measurements, postselection, extra spins, external directional references and catalysts are absent. A formal decomposition of this bath into spin sectors does **not** involve an operational measurement or free resource. See the [model](../science/model.md).

## Population transfer versus a complete channel

Define $`b=(1-q)/q`$. Both allowed classes of unitary preserve the thermal state and are covariant under rotations about the z axis on the reduced target. The complete channel is therefore specified by its downward-input failure probability $`\delta`$ and coherence multiplier $`c`$, defined by

```math
\Lambda_U(\lvert\uparrow\rangle\langle\downarrow\rvert)
=c\lvert\uparrow\rangle\langle\downarrow\rvert.
```

| Input | Desired beta-swap output |
|---|---|
| Up | Up with probability $`1-b`$, down with probability $`b`$ |
| Down | Up with probability one |
| Up/down coherence | Zero |

Gibbs preservation fixes the down-from-up transfer to $`b(1-\delta)`$. For example, at $`q=3/4`$, $`b=1/3`$. An initially maximally mixed target would leave an ideal beta-swap with up probability $`5/6`$, better than the ordinary SWAP output $`3/4`$. The same channel leaves a target originally in $`\tau`$ unchanged. It is not a reset to the up state regardless of input.

For a population experiment, $`\delta`$ is a directly observable error probability. For a **complete channel**, the convention is the half-diamond distance: a worst-case half-trace distance over target inputs that may be entangled with a passive reference used to define the norm. Testing the down input provides a lower bound, but a construction must also bound $`c`$. The reference in this distance convention is not an available bath resource or a controlling ancilla. See [channel and construction](../science/channel-and-construction.md). The [sharp complete-channel prefactor](../science/diamond-prefactor.md) shows more: a deterministic small adjustment to the multiplicity branch exchanges cancels coherence exactly at sufficiently large bath size while preserving the leading population coefficient. It is not a separate dephasing resource.

## The two ways of counting the bath

When only $`J_z`$ is conserved, count the up-spins. At exactly $`k`$ bath ups and a target down, the conserved sector has $`\binom nk`$ input basis states and $`\binom n{k-1}`$ target-up basis states. A reversible transfer cannot embed more states than the destination dimension; a pairwise basis exchange attains this limit. The initial bath weight in this sector is binomial. Large-deviation estimates after the dimension comparison give exponentially small failure. Choose disjoint unmatched bath labels for the two target inputs when both could retain the target; this erases coherence and makes the same finite-size failure exactly optimal in half-diamond distance.

When all three charges are conserved, use the Schur decomposition

```math
(\mathbb C^2)^{\otimes n}
=\bigoplus_j V_j\otimes\mathbb C^{g_j},
\qquad
g_j=\binom n{n/2-j}-\binom n{n/2-j-1}.
```

The multiplicity formula follows by subtracting consecutive magnetic-sector dimensions: each copy of a spin-$`j`$ representation contributes exactly one state at each weight $`m=-j,\ldots,j`$. The dimension $`2j+1`$ of a representation is distinct from its number of copies $`g_j`$. For total target-plus-bath spin-$`J`$ sectors, every allowed unitary has the form

```math
U=\bigoplus_J I_{V_J}\otimes U_J .
```

This is the project's application of the Schur symmetry principle: the operation may mix multiplicities but cannot choose a different multiplicity transformation for different magnetic weights in the same irrep.

The next step is specific to this bath. With $`r=j-m`$, the conditional law given $`j`$ is proportional to $`b^r`$ for $`0\le r\le2j`$. At fixed polarization and large $`n`$, typical $`j`$ grows linearly, whereas the expectation of $`r`$ stays bounded. Coupling a down target to this bath divides its amplitude between the total spins $`J=j+1/2`$ and $`J=j-1/2`$. The squared weights are

```math
\frac{r+1}{2j+1},\qquad \frac{2j-r}{2j+1}.
```

These are basis-conversion probabilities, not stochastic operations performed by the protocol. Exchanging available multiplicity branches can transfer nearly all population, but the small angular-momentum weights leave an inverse-size error. The converse exploits leakage into orthogonal bath-spin sectors and the cost of retaining amplitude in the same bath-spin sector. The [population-law proof](../science/population-law.md) supplies the complete calculation and the sharp fixed-polarization population coefficient. The [coherence-adjusted construction](../science/diamond-prefactor.md) attains that same coefficient for the optimal complete-channel error.

## From the review's spin sectors to a spread of directions

Keep the representation labels of Appendix A of the review. Now set $`p=2q-1`$ and let $`p`$ tend to zero. The thermal multiplier in the table becomes $`h=\ln[(1+p)/(1-p)]`$, approximately $`2p`$. At $`p=0`$ rotations leave every bath block invariant. One can therefore represent each block by averaging a spin pointing along a uniformly random direction. At nonzero $`p`$, applying the square root of the thermal operator to that ensemble tilts its directions toward the north pole. The [crossover proof](../science/weak-polarization.md) derives the resulting weights.

To see why the angle matters, take a unit direction $`w`$. A channel that reverses populations along this direction and erases their coherence sends a Bloch vector $`v`$ to $`-w(w\cdot v)`$. For a down input, the new up probability is $`(1+w_z^2)/2`$. A uniform direction has mean $`w_z^2=1/3`$, giving failure $`1/3`$. The proof has two more tasks. It rules out better angular performance by complete positivity and realizes the limiting channel with an invariant exchange. Nobody measures $`w`$. Checking a Bell input shows why the remaining coherence can coexist with the same optimal channel error.

## What the bridge does not assume

The review discusses other operational models, including separate batteries or reference frames and constraints from local Hamiltonians. None are supplied here. The fixed-polarization error coefficient alone cannot determine the high-temperature limit. The weak-polarization law supplies that limit. At the opposite endpoint, one perfectly polarized bath spin permits exact transfer by SWAP.

The project establishes a constructive existence result with unrestricted charge-conserving collective controls and a bath-size lower bound against every such control. It does not claim a local gate or time complexity bound, return the bath unchanged, or prove that all non-Abelian systems cool more slowly. This is a finite-interface comparison between two specified exact conservation laws. See the [interpretation](../science/interpretation.md).

Proceed through the [learning overview](README.md), [30 milestones](MILESTONES.md) and [scientific account](../science/README.md).

## Bridge to a critical multilevel target

The same review's §§I–III and Appendix A supply the conservation, Gibbs and representation framework for the spin-one extension. The target spin is now one, but the bath is still exactly n independent spin halves. Count excitation (down probability $`r/(1+r)`$) instead of up probability to align with the energies 0, 1, 2. The [critical branching proof](../science/critical-spin-one.md) develops the new rank shortage when two excited branches compete for ground capacity and shows how it can be matched by a reversible exchange.

The second step lifts a signed permutation on multiplicity labels to the physical total-spin representation, choosing identical multiplicity blocks at every total magnetic weight. In contrast to the qubit result, a gap can occur twice, so tracking a single coherence multiplier would be insufficient. The proof controls both gap-one transfers as a Gram of amplitudes after the bath partial trace, and also controls the gap-two term. This yields a sharp common leading law despite a strict four-spin separation; the [finite-size certificates](../science/critical-spin-one-finite.md) are worth checking independently.

At milestones M26–M30, compare the two target channels and then the sister project's [bath-supply comparison](https://github.com/GoGoKo699/Thermal-Bath-Branching-Cost/blob/5628770dbec780545c71daa53d190d704790928c/science/iid-spin-bath.md): the original qubit result separates conservation laws, whereas the critical spin-one result separates bath-supply classes at leading order. Neither difference is a runtime or circuit-count conclusion.
