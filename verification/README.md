# Verification

The proofs of the universal lower bounds and asymptotic limits are in the [scientific account](../science/README.md). The finite checks below independently exercise the constructions, formulas and conventions; numerical convergence is not used as a proof of the limit.

Run from the repository root with Python 3.10 or later and NumPy:

~~~bash
python verification/check_channel_and_finite.py
python verification/check_population_independent.py
python verification/check_diamond_prefactor.py
~~~

| Script | Coverage |
| --- | --- |
| [check_channel_and_finite.py](check_channel_and_finite.py) | Recursively constructed physical spin-coupling basis; actual joint unitaries and spin commutators; matrix-unit channels; three-spin exact rational coefficients, attaining unitary, random finite controls and commuting comparator. |
| [check_population_independent.py](check_population_independent.py) | Separate spin-label enumerator; population expressions versus explicit transition amplitudes at one to ten bath spins, three polarizations. |
| [check_diamond_prefactor.py](check_diamond_prefactor.py) | Direct physical weak-rotation matrices versus signed coherence and population formulas for one to seven bath spins; exact-coherence-free commuting comparator; finite-size sign brackets, roots and convergence. |

The tested input polarizations are interior and fixed. The checks of asymptotic behavior are illustrative finite computations; the uniform-in-rotation-parameter estimate, universal population converse and sharp constant are analytical. These scripts check the actual conserved unitary in small cases rather than fitting a population curve alone. The large-size formulas use representation multiplicities, not exponentially large physical matrices.

## Critical spin-one witnesses

Run these scripts with Python 3.10 or later, NumPy, SymPy and mpmath.

~~~bash
python verification/verify_spin1_critical_finite.py
python verification/verify_su2_spin1_n4_interval.py
python verification/z4_exact.py
python verification/verify_spin1_asymptotic_construction.py
~~~

| Script | Coverage |
|---|---|
| [verify_spin1_critical_finite.py](verify_spin1_critical_finite.py) | Exact symbolic n=2,3 benchmarks, explicit n=4 z-only exchange, both vanishing gap-one cross transfers, all coherence self-coefficients, CP residual, strict invariant lower bound. |
| [verify_su2_spin1_n4_interval.py](verify_su2_spin1_n4_interval.py) | Exact-defined invariant blocks with rational rotation angles; 50-decimal interval verification of the two distinct shifted Choi blocks and singleton residual margins for half-diamond upper bound 0.4985. |
| [z4_exact.py](z4_exact.py) | Second n=4 z-only construction with complete dephasing; numerical unitarity, charge and channel checks. |
| [verify_spin1_asymptotic_construction.py](verify_spin1_asymptotic_construction.py) | Physical Schur-basis channel and effective signed-permutation channel at n=4,6,8,10,12; trace preservation, populations and gap-one/gap-two coefficients. Not a finite optimum calculation or asymptotic proof. |

The [critical spin-one proof](../science/critical-spin-one.md) establishes the uniform leading law analytically. The finite witnesses are documented [separately](../science/critical-spin-one-finite.md).
