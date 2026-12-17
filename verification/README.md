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
