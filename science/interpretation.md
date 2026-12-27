# Interpretation and boundaries

For fixed nonzero imperfect bath polarization, the resource price comes from two mathematically distinct sources. Under one conserved component, a reversible population exchange is obstructed only by rare sectors with too few available output states. With all components conserved, the same total-spin multiplicity action must apply at every magnetic weight; branch leakage occurs even in typical sectors. Exact symmetry is imposed at the unitary level in both cases.

The leading coefficient for the non-Abelian population optimum is positive for every fixed interior polarization. Choosing the weak rotations of the [complete-channel construction](diamond-prefactor.md) makes the same coefficient attainable in half-diamond distance. Thus the minimal bath size to achieve error at most $`\epsilon`$ satisfies

~~~math
n_{SU(2)}(\epsilon)=\frac{2(1-q)}{(2q-1)^2}\epsilon^{-1}(1+o(1)),
\quad
n_{U(1)}(\epsilon)=\Theta_q(\log(1/\epsilon)).
~~~

Bath-size feasibility is monotone because an additional independent bath spin may be left untouched. No gate complexity, time, local interaction Hamiltonian restriction or state preparation cost is included. Adding a free reference frame, catalyst, fresh bath stream or postselection changes the model. Approximate conservation is not covered.

For an input more mixed than the bath, the Gibbs-preserving population optimum raises the up probability above the bath for sufficiently many spins. It is not universal purification. The induced target channel leaves a target prepared in the single-spin thermal state unchanged. The bath is discarded and may change. The [finite-bath result](finite-bath.md) exhibits the first strict improvement for a maximally mixed target at three spins.

The limit of vanishing polarization cannot be exchanged with the large-bath limit. At the maximally mixed bath endpoint the SU(2) covariance obstruction persists, whereas z-only population failures vanish. At a perfectly polarized bath, ordinary spin SWAP resets the target exactly and conserves all components. These special cases are proved in the [population law](population-law.md).

The [weak-polarization law](weak-polarization.md) explains the order of limits. The ratio of mean longitudinal spin to its standard deviation is $`\sqrt n\,p/\sqrt{1-p^2}`$ with $`p=2q-1`$. As $`p\to0`$, bounded ratios leave a distribution of possible directions with angular spread of order one. The optimal error equals half the limiting mean squared sine of that angle whenever the ratio converges to a finite value. For diverging ratios the error instead decays as $`1/(np^2)`$. No direction estimate is used by the unitary.

Approximate conservation, efficient invariant circuit implementations and more general target spins remain open directions.
