# Project understanding map: 30 milestones

This map organizes the science of noncommuting-charge cooling into exactly **30 milestones**. It is project-defined and shared by every reader; it does not assume a particular learner's background or prior assessment.

The allocation is **12 background/preliminaries** milestones and **18 narrative/innovation** milestones. The background connects qubit states, exact spin conservation, Gibbs preservation, channel error and angular-momentum representations into the matched operational question. The narrative then develops two optimal population-transfer mechanisms, their complete-channel implications, finite-size examples, the weak-polarization crossover, the critical spin-one branch and the physical resource comparison.

The selected educational anchor is [Majidy et al., *Noncommuting conserved charges in quantum thermodynamics and beyond*](MAJIDY_BRIDGE.md). Its verified source sections, notation mapping and project-specific bridge are given separately. Section pointers below refer to arXiv:2306.00054v2; "local" indicates derivations supplied by this project rather than the review.

The targets progress from local mechanisms to global conclusions in each phase. Specialist calculations remain in the science chapters.

## Phase I: background/preliminaries

### M01 A target spin and independent bath

**Central question.** What physical systems are supplied once?

**Understanding target.** Interpret the target as a two-level quantum system and the bath as a tensor product of n independent, identically prepared spins. Distinguish the number of bath spins from Hilbert-space dimension and from repetitions of an experiment.

**Prerequisites.** None within the map.

**Conceptual connection.** Know why bath correlations or a refreshed supply would alter the resource model.

**Canonical sources.** [model](../science/model.md); anchor I.

### M02 Spin components and their algebra

**Central question.** Why are x, y, and z spin components not interchangeable classical labels?

**Understanding target.** Recognize Pauli observables divided by two as spin-one-half generators. Explain that their commutator is another spin component times i, and that a spin eigenstate on one axis is generally not an eigenstate on the other two.

**Prerequisites.** M01.

**Conceptual connection.** Identify a physical example of incompatible charges before reasoning about their sum.

**Canonical sources.** [model](../science/model.md); anchor I.

### M03 Additive total charge

**Central question.** How can a target exchange spin while total spin is conserved?

**Understanding target.** Construct a total component as the target operator plus the bath sum, acting on separate tensor factors. Understand exact conservation as commutation with the joint unitary, for every input state, not only an unchanged expectation on one chosen state.

**Prerequisites.** M01, M02.

**Conceptual connection.** Compare ordinary exchange of polarization with a unitary that alters the total charge.

**Canonical sources.** [model](../science/model.md); anchor I.

### M04 The nested control models

**Central question.** What becomes more restrictive when two additional charges must be conserved?

**Understanding target.** Distinguish the U(1) control class conserving only total z spin from the SU(2) class conserving all three. Realize the second is a subset of the first, and that no extra directional reference, catalyst or measurement is available.

**Prerequisites.** M02, M03.

**Conceptual connection.** Explain why a worse optimum under SU(2) need not follow merely from this nesting; it requires a quantitative lower bound.

**Canonical sources.** [model](../science/model.md); anchor I, II.

### M05 Polarization and the generalized Gibbs bath

**Central question.** How do the weights of up and down relate to the thermal state?

**Understanding target.** Define q as the up probability, b=(1−q)/q, and h=−ln b. Connect the diagonal single-spin state to the exponential of its z component, and then its product to the exponential of the total bath z spin.

**Prerequisites.** M01–M03.

**Conceptual connection.** Understand why one selected generalized chemical potential gives a preferred axis without adding a free symmetry-breaking control.

**Canonical sources.** [model](../science/model.md); anchor II, Eqs. (3)–(4).

### M06 A reduced channel from a closed unitary

**Central question.** Why may the target be changed irreversibly although the laboratory operation is unitary?

**Understanding target.** Explain the tensor product of an arbitrary target state with its supplied bath, unitary evolution and bath partial trace. Identify the target reduced channel as the operational output; discarded bath correlations need not be retained.

**Prerequisites.** M01, M03, M05.

**Conceptual connection.** Recognize the distinction between unitary control of the complete system and a nonunitary map on the target.

**Canonical sources.** [model](../science/model.md); anchor II.

### M07 Gibbs preservation and covariance

**Central question.** Which features do both reduced channels necessarily share?

**Understanding target.** Use conservation of J_z to see why a thermal product of target and bath is invariant. Understand covariance under rotations about the z axis and how it forces a simple population-transfer matrix and a coherence multiplier.

**Prerequisites.** M04–M06.

**Conceptual connection.** Explain why exact Gibbs preservation constrains the two opposite transfer probabilities.

**Canonical sources.** [model](../science/model.md); anchor II.

### M08 The extremal beta-swap target

**Central question.** What exactly does it mean to be the coldest Gibbs-preserving population transfer?

**Understanding target.** Derive the desired down-to-up probability one, reverse transfer b, and zero coherence as the specified beta-swap channel. For a maximally mixed input distinguish its output from ordinary SWAP, and for a thermal input recognize that its output is unchanged.

**Prerequisites.** M05–M07.

**Conceptual connection.** Avoid interpreting a beta-swap as a universal reset to a pure state.

**Canonical sources.** [model](../science/model.md); anchor II; local extension in model.

### M09 Population deficit and channel distance

**Central question.** Why is success on a known down input only part of a channel implementation?

**Understanding target.** Distinguish the down-input failure probability from a worst-case half-diamond distance over arbitrary target-reference inputs. Recognize state half-trace distance as the convention and coherence control as necessary for a full channel guarantee.

**Prerequisites.** M06–M08.

**Conceptual connection.** Understand why testing the down input gives a converse but does not alone establish the constructive channel result.

**Canonical sources.** [channel and construction](../science/channel-and-construction.md); anchor Local extension; source §II for operation model.

### M10 Spin irreps and multiplicity spaces

**Central question.** What does it mean that a spin representation appears more than once?

**Understanding target.** Distinguish total spin j, magnetic weight m, and the multiplicity label. A magnetic irrep has 2j+1 distinct weights; g_j counts independent copies of the irrep and need not equal that dimension.

**Prerequisites.** M01–M04.

**Conceptual connection.** Identify which degrees of freedom are constrained by symmetry and which can support invariant control.

**Canonical sources.** [population law](../science/population-law.md); anchor III; Appendix A.

### M11 Adding one spin one-half

**Central question.** Why does the target couple to two different total-spin values?

**Understanding target.** Understand that adding spin one-half to bath spin j gives total spin j+1/2 and, when present, j−1/2. Interpret squared Clebsch–Gordan coefficients as the norm fractions in these orthogonal sectors.

**Prerequisites.** M02, M10.

**Conceptual connection.** Distinguish a mathematical basis transformation from a measurement, additional ancilla or conditional protocol.

**Canonical sources.** [population law](../science/population-law.md); anchor III, Wigner–Eckart discussion.

### M12 The matched operational problem

**Central question.** What makes a comparison of bath-spin efficiency meaningful?

**Understanding target.** Combine the same target, bath, fixed polarization, complete target operation, arbitrary collective unitaries, and exact conservation laws. Understand the task-specific optimal error and why asymptotic estimates at fixed q must not be compared in different temperature regimes.

**Prerequisites.** M01–M11.

**Conceptual connection.** Formulate the sole change between the two experiments and the resource axis against which efficiency will be proved.

**Canonical sources.** [model](../science/model.md); anchor I, II.

## Phase II: narrative/innovation

### M13 Counting the commuting sectors

**Central question.** How many ways can the bath hold exactly k up-spins?

**Understanding target.** Derive the dimensions of target-down and target-up spaces within a fixed J_z sector as neighboring binomial coefficients. Connect the input sector probabilities to K distributed binomially with parameter q.

**Prerequisites.** M05, M12.

**Conceptual connection.** Locate the finite resource obstruction for a reversible transition between unequal-dimensional subspaces.

**Canonical sources.** [population law](../science/population-law.md); anchor Local extension of §II.

### M14 The reversible exchange bound

**Central question.** Why is a dimension mismatch a limit on every unitary, not just on permutations?

**Understanding target.** Bound transfer by the smaller of input and output dimensions using an orthogonal projection and rank. Understand how exchanging matching basis vectors saturates this rank bound within every sector.

**Prerequisites.** M06, M13.

**Conceptual connection.** See a constructive matching method and converse with exactly the same conservation restriction.

**Canonical sources.** [population law](../science/population-law.md); anchor Local extension of §II.

### M15 An exact commuting error

**Central question.** How do the matched sector exchanges determine the optimal down-input error?

**Understanding target.** Read the binomial average of the nonnegative dimension shortfall. Identify which low-up sectors contribute and why no sector with enough output states incurs population error.

**Prerequisites.** M13, M14.

**Conceptual connection.** Connect an elementary finite-size count directly to the optimal error, not a heuristic thermalization probability.

**Canonical sources.** [population law](../science/population-law.md); anchor Local extension of §II.

### M16 From a binomial tail to exponential cost

**Central question.** Why does fixed bath polarization make the difficult commuting sectors rare?

**Understanding target.** Explain the concentration of K around nq and that the dimension threshold lies near n/2. Recognize the large-deviation exponent D(1/2||q), the polynomial prefactor of the exact population law, and its logarithmic bath-size implication at small target error.

**Prerequisites.** M05, M15.

**Conceptual connection.** Distinguish fixed-q exponential scaling from a uniform-temperature theorem and from merely observing a small numerical error.

**Canonical sources.** [population law](../science/population-law.md); anchor Local derivation.

### M17 Multiplicity from magnetic-sector counts

**Central question.** How can the number of spin-j irreps be obtained without constructing a full eigenbasis?

**Understanding target.** Use the count of states at magnetic weight m, subtracting the count at m+1, to obtain the difference of two binomial coefficients for g_j. Relate the highest-spin representation to the other sectors.

**Prerequisites.** M10, M13.

**Conceptual connection.** Replace raw computational-basis sector dimensions by the number of equivalent spin representations.

**Canonical sources.** [population law](../science/population-law.md); anchor III; Appendix A; project derivation.

### M18 The thermal law within Schur sectors

**Central question.** How does the product bath distribute probability over j, m and multiplicities?

**Understanding target.** Explain why the supplied bath is maximally mixed in each multiplicity space conditional on j,m. Define r=j−m and derive its truncated geometric weights proportional to b^r.

**Prerequisites.** M05, M17.

**Conceptual connection.** Understand why typical j grows linearly at fixed q while conditional r has bounded moments, without any postselection.

**Canonical sources.** [population law](../science/population-law.md); anchor II and III.

### M19 Down-input weights and angular-momentum leakage

**Central question.** Where do the factors proportional to the inverse bath spin arise?

**Understanding target.** Calculate the two squared coupling weights (r+1)/(2j+1) and (2j−r)/(2j+1). Explain the distinction between input and output weights and why amplitudes reaching different bath-spin sectors cannot interfere.

**Prerequisites.** M11, M18.

**Conceptual connection.** Identify the small but nonzero weights governing the asymptotic cost before optimizing any block.

**Canonical sources.** [population law](../science/population-law.md); anchor III; project spin-half calculation.

### M20 What all invariant controls can do

**Central question.** What is the full SU(2)-invariant unitary family?

**Understanding target.** Use the decomposition into total-spin sectors J with multiplicities from bath j=J−1/2 and j=J+1/2. Schur's lemma forces identity on each angular-momentum irrep and permits arbitrary unitaries on its multiplicity space.

**Prerequisites.** M04, M17, M19.

**Conceptual connection.** Recognize that a unitary cannot choose a favorable exchange independently at different magnetic weights of the same J sector.

**Canonical sources.** [population law](../science/population-law.md); anchor Appendix A; project block convention.

### M21 The multiplicity exchange construction

**Central question.** How can a collective unitary use the bath without selecting a laboratory axis?

**Understanding target.** Exchange available basis states between the two multiplicity branches within each J block, leaving unmatched states fixed. All magnetic components experience the same exchange. Read the multiplicity inequality that allows complete transfer from one branch on typical sectors.

**Prerequisites.** M18–M20.

**Conceptual connection.** Relate the proposed construction to a reversible permutation in multiplicity coordinates, while not asserting efficient gate synthesis.

**Canonical sources.** [channel and construction](../science/channel-and-construction.md); anchor Local construction.

### M22 An inverse-size achievable population deficit

**Central question.** Why does the invariant exchange almost cool the down input?

**Understanding target.** Combine the block exchange with the Clebsch–Gordan weights and average over the geometric r law. Understand that atypical sectors are exponentially unlikely and typical angular-momentum leakage is of order 1/n.

**Prerequisites.** M18, M19, M21.

**Conceptual connection.** Derive the SU(2) achievability scale without conditioning on a successful bath outcome.

**Canonical sources.** [population law](../science/population-law.md); anchor Local derivation.

### M23 The universal converse mechanism

**Central question.** Why cannot some more elaborate collective invariant unitary remove both leakage paths?

**Understanding target.** Interpret the same-sector and adjacent-sector blocks of an arbitrary U_J. Column unitarity makes their squared Frobenius norms add to the input multiplicity; suppressing one leakage path by keeping amplitude in place leaves costly same-sector error.

**Prerequisites.** M19–M22.

**Conceptual connection.** Distinguish a universal constraint on all unitary blocks from a limitation of the exhibited exchange protocol.

**Canonical sources.** [population law](../science/population-law.md); anchor Local derivation.

### M24 Matching the population scale and coefficient

**Central question.** What information is needed for more than a coarse lower bound?

**Understanding target.** Follow the near-optimality argument that small failure demands nearly full branch transfer on typical sectors. Use the ratio of neighboring multiplicities, concentration and bounded geometric moments to identify the unavoidable first-order orthogonal leakage and its exact fixed-q asymptotic coefficient.

**Prerequisites.** M18, M22, M23.

**Conceptual connection.** Explain why the sharp coefficient applies to the optimal down-input population error rather than automatically to diamond distance.

**Canonical sources.** [population law](../science/population-law.md); anchor Local proof.

### M25 Cancelling coherence with a weak rotation

**Central question.** How does the construction behave on superposed and entangled target inputs?

**Understanding target.** View the coherence multiplier as the overlap of final bath amplitudes from up-up and down-down components. Follow the signed three-sector Gram identity and how an order-1/n deterministic adjustment to the branch exchange produces opposite signs of coherence without changing the leading population coefficient.

**Prerequisites.** M09, M19, M21, M22.

**Conceptual connection.** Use continuity to understand why a parameter can be chosen for exactly zero coherence at sufficiently large n, without a free final dephaser or observing a bath outcome.

**Canonical sources.** [channel and construction](../science/channel-and-construction.md); [sharp complete-channel prefactor](../science/diamond-prefactor.md); anchor Local proof.

### M26 The complete-channel error laws

**Central question.** How are the population and coherence calculations converted into worst-case channel bounds?

**Understanding target.** Use the diagonal and off-diagonal blocks of a target-reference state to bound the half-diamond error between the population deficit and that deficit plus half the coherence magnitude. For zero coherence, recognize equality. Combine with the population limit and the adjusted exchange to recover the sharp SU(2) coefficient; for U(1), explain the disjoint unmatched-label choice and recover the exact finite-size half-diamond optimum, with its exponential order and polynomial prefactor. For the critical spin-one extension, compare the two gap-one self and two cross coefficients: why do equal energy shifts imply simultaneous dominance (or simultaneous suppression) of the Clebsch–Gordan Gram factors?

**Prerequisites.** M09, M16, M23–M25.

**Conceptual connection.** Explain why the full rotationally invariant channel has the same leading coefficient as its population failure, while the commuting complete-channel result gives a matched order rather than its exact asymptotic coefficient. See how the larger spin-one branching deficit instead dominates order-1/n recoupling loss.

**Canonical sources.** [channel and construction](../science/channel-and-construction.md); [sharp complete-channel prefactor](../science/diamond-prefactor.md); [critical spin-one branching](../science/critical-spin-one.md); anchor Local proof.

### M27 Three-spin cooling as a finite example

**Central question.** When is improvement over exchanging a single thermal spin first possible?

**Understanding target.** Read the finite-bath sector and multiplicity optimization for one, two and three bath spins with an initially maximally mixed target. Interpret the explicit three-spin optimum and its comparison to the commuting optimum at the same q. Contrast the spin-one triplet-swap optima at n=2,3 and the strict n=4 separation: exact Z and an invariant interval, not an exact invariant optimum.

**Prerequisites.** M08, M14, M20.

**Conceptual connection.** See the onset of a genuine cooling advantage and the strict conservation penalty before taking the large-n limit.

**Canonical sources.** [finite bath](../science/finite-bath.md); [spin-one certificates](../science/critical-spin-one-finite.md); anchor Local worked example.

### M28 Resource separation at fixed polarization

**Central question.** What does an accuracy requirement cost physically?

**Understanding target.** Combine the complete-channel asymptotic orders for commuting and noncommuting controls. Solve for the required n at small error, comparing logarithmic bath-spin cost with inverse-linear cost; keep constants dependent on fixed q. For critical spin one, derive the same leading inverse-square spin cost for both symmetries from the binomial mode and adjacent probabilities. Distinguish the exponential-in-inverse-square iid bath dimension from the engineered arbitrary-spectrum critical dimension law.

**Prerequisites.** M12, M16, M24, M26.

**Conceptual connection.** Explain why this is a difference in a charged physical resource under matched controls, not an advantage in runtime or gate count.

**Canonical sources.** [interpretation](../science/interpretation.md); [critical spin-one](../science/critical-spin-one.md); [sister bath-supply comparison](https://github.com/GoGoKo699/Thermal-Bath-Branching-Cost/blob/5628770dbec780545c71daa53d190d704790928c/science/iid-spin-bath.md); anchor V.

### M29 When the bath loses its direction

**Central question.** Why can the error stay finite as the bath grows?

**Understanding target.** Resolve a thermal spin sector into coherent states. Show why averaging their directions bounds the axial slope for any invariant unitary. For $`\sqrt n(2q-1)\to a`$ relate the limiting direction to a shifted Gaussian and recover $`F(a)`$. Check the Bell eigenvalues when the exchange leaves coherence $`-F(a)`$. For a diverging scaled polarization, identify why the lower bound must average over all magnetic weights.

**Prerequisites.** M09, M17–M19, M23–M26, M28.

**Conceptual connection.** Distinguish a decomposition used in the proof from a supplied reference frame. Explain why inserting $`2q-1=1/\sqrt n`$ into a fixed-temperature asymptotic gives the wrong prediction.

**Canonical sources.** [Weak polarization](../science/weak-polarization.md), [source bridge](MAJIDY_BRIDGE.md), [primary comparisons](../references/RELATED_WORK.md) and [verification](../verification/README.md). The anchor's sections II–III and Appendix A supply the symmetry background.

### M30 The complete scientific story

**Central question.** How do the two optimization mechanisms yield one matched conclusion?

**Understanding target.** Explain the common physical task, the commuting rank-matching construction, the noncommuting multiplicity-and-coupling constraint, the optimal population error, and the full-channel guarantee in one coherent account. State the accuracy threshold as polarization tends to zero. Explain how a perfectly polarized bath permits an exact SWAP and why extending the resources to include a reference frame changes the question. Explain why the result changes for the critical spin-one target: two branches create a common order-1/sqrt(n) deficit larger than the order-1/n recoupling correction.

**Prerequisites.** M01–M29.

**Conceptual connection.** Recover the end-to-end comparison and its limits without replacing the authoritative proofs or confusing the controlled operation with equilibration.

**Canonical sources.** [interpretation](../science/interpretation.md); [critical spin-one](../science/critical-spin-one.md); anchor I–III, V.

Continue through the [science index](../science/README.md) for the precise proofs. The [learning overview](README.md) supplies a shorter route for an initial reading.
