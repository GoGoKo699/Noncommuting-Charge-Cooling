# Operational model

Let the target be a spin one-half and the bath consist of exactly $`n`$ independent spin-one-half particles. We use units with $`\hbar=1`$, and define $`J_a=\frac12\sum_{i=0}^{n}\sigma_a^{(i)}`$ for the total spin of target (site zero) and bath. The bath is supplied with up probability $`1/2\le q\lt1`$ in the state

~~~math
\tau^{\otimes n},\qquad \tau=\mathrm{diag}(q,1-q),\qquad b=(1-q)/q.
~~~

Up and down are eigenvectors of $`\sigma_z`$ with eigenvalues +1 and -1. The channel implemented by an allowed unitary is

~~~math
\Lambda_U(\rho)=\mathrm{Tr}_B[U(\rho\otimes\tau^{\otimes n})U^\dagger].
~~~

| Model | Exact constraint |
| --- | --- |
| Abelian | $`[U,J_z]=0`$ |
| Non-Abelian | $`[U,J_a]=0`$ for every $`a=x,y,z`$ |

No auxiliary spins, directional reference, correlations, control ancilla, extra random flag, measurement, postselection, replenishment or external battery are available. An arbitrary collective unitary within the stated symmetry is allowed, without a claim of efficient synthesis. The resource is the initially supplied bath-spin count, not its exponential Hilbert-space dimension.

## Task and metric

The beta-swap $`\mathcal B_b`$ is the extremal qubit population transition preserving $`\tau`$, with input coherences erased:

~~~math
\mathcal B_b\begin{pmatrix}a&z\\\overline z&1-a\end{pmatrix}
=\begin{pmatrix}1-ba&0\\0&ba\end{pmatrix}.
~~~

Down maps to up, whereas up maps to down with probability $`b`$. The error is

~~~math
e_n^G=\min_{U\,\mathrm{allowed\ under}\,G}
\frac12\|\Lambda_U-\mathcal B_b\|_\diamond .
~~~

A passive reference is allowed in the *definition of the norm*, not as a supplied system used by the protocol. Population error is $`\delta=\Pr(\downarrow\mid\downarrow)`$. Because every allowed joint unitary commutes with total $`J_z`$, it preserves the product target-bath state whose logarithm is affine in total $`J_z`$. The reduced channel is phase covariant and preserves $`\tau`$; it is specified by $`\delta`$ and a complex coherence multiplier $`c`$, with reverse population transition $`b(1-\delta)`$. The down input witnesses a channel error of at least $`\delta`$. If $`c=0`$, channel error exactly equals population error, including arbitrary reference inputs.

The [fixed-polarization law](diamond-prefactor.md) takes $`n\to\infty`$ at fixed $`1/2\lt q\lt1`$. The [weak-polarization law](weak-polarization.md) lets $`p=2q-1`$ tend to zero as the bath grows, including $`p=0`$. See also the [endpoint calculations](population-law.md).
