# Finite spin-one branching benchmarks and certificates

Use the [critical spin-one channel and reservoir model](critical-spin-one.md), including $`r=(\sqrt5-1)/2`$ and $`r+r^2=1`$. Write $`w_k=r^k/(1+r)^n`$ for a *single* bath basis-state weight at excitation $`k`$. The total weight at that excitation is $`p_k=\binom nk w_k`$.

| Bath spins $`n`$ | Rank bound $`B_n`$ | Optimal z-only error | Optimal SU(2) error |
|---|---:|---:|---:|
| 2 | 0.618033989 | 0.618033989 | 0.618033989 |
| 3 | 0.527864045 | 0.618033989 | 0.618033989 |
| 4 | 0.472135955 | 0.472135955 | [0.474365079, 0.4985] |

The last SU(2) interval is a rigorous lower bound and an interval-certified upper bound, **not** a claimed exact optimum. The displayed decimals in the first three columns round exact values.

## 1. Two and three bath spins

For two bath spins, the triplet carries unnormalized weights $`(r^2,r^3,r^4)`$ and the singlet has weight $`r^3`$. The unitary that exchanges the target spin one with the triplet representation, and acts as the identity on the target with the singlet, conserves every total spin component. Its reduced channel is

~~~math
\mathcal E(\rho)
=\operatorname{Tr}(\rho)\operatorname{diag}(r^2,r^3,r^4)+r^3\rho.
~~~

Both gap-one self-multipliers and the gap-two multiplier are $`r^3`$; the cross transfers vanish. Thus the channel is not fully dephasing. Nevertheless $`\mathcal E-r^2\mathcal T`$ is completely positive: its Choi matrix is the diagonal nonnegative replacement residual plus $`r^3`$ times the identity-channel Choi matrix. As the trace scaling is $`1-r^2=r`$, this implies

~~~math
\frac12\|\mathcal E-\mathcal T\|_\diamond\le r.
~~~

Indeed $`\mathcal E=r^2\mathcal T+r\mathcal F`$ for a CPTP channel $`\mathcal F`$. On either initially excited target input, the ground output probability is $`r^2`$, giving error at least $`r`$. The rank formula also yields $`B_2=r`$: this triplet swap is optimal for both allowed symmetries.

For three bath spins, the highest energy input $`\lvert2\rangle`$ can reach the ground with probability at most

~~~math
\sum_{k=0}^3 \min\!\left(\binom3k,\binom3{k+2}\right)
\frac{r^k}{(1+r)^3}=\frac{1+r}{(1+r)^3}=r^2.
~~~

The rank estimate here uses only that excitation input and is stronger than the branching witness: $`B_3=5-2\sqrt5\lt r`$. The two-spin triplet swap with an ignored extra bath spin attains error $`r`$ under either constraint. This proves the exact three-spin statement.

## 2. Exact z-only optimum with four bath spins

The rank expression yields $`B_4=2\sqrt5-4`$. An explicit real unitary attains it. Label the bath states in each excitation sector by $`k=0,1,2,3,4`$ and $`i=1,\ldots,\binom4k`$, writing the combined state as $`(e,k,i)`$. Make the following pairwise exchanges in equal-total-energy sectors. All computational-basis labels not specified remain fixed except for the fractional exchange described below.

| Total excitation | Exchanges |
|---|---|
| 1 | (0,1,1) with (1,0,1) |
| 2 | (0,2,i) with (1,1,j) for i = 1,2,3,4 and j = 2,1,3,4 respectively; (0,2,5) with (2,0,1) |
| 3 | (0,3,i) with (2,1,i) for i = 2,3,4; (0,3,1) with the normalized vector defined below |
| 4 | (0,4,1) with (2,2,1) |

The fractional exchange is the real reflection that swaps $`\lvert0,3,1\rangle`$ with

~~~math
\lvert v\rangle=r\lvert1,2,1\rangle+\sqrt r\lvert2,1,1\rangle
~~~

and fixes the orthogonal complement in the same two-dimensional excited-branch space. This is a unitary because $`r+r^2=1`$. The four target transitions that the ideal channel supports have probabilities

~~~math
\begin{aligned}
P(1\mid0)&=(1-B_4)r,& P(2\mid0)&=(1-B_4)r^2,\\
P(0\mid1)&=1-B_4,& P(0\mid2)&=1-B_4 .
\end{aligned}
~~~

This is not enough by itself to conclude a diamond-norm statement. For an energy-covariant channel define its Choi entry

~~~math
C_{(a,e),(b,f)}=\langle a|\mathcal E(|e\rangle\langle f|)|b\rangle .
~~~

It can be nonzero only if $`a-e=b-f`$. The corresponding blocks are indexed by shifts $`-2,-1,0,1,2`$. The nontrivial gap-one cross transfers lie in the two different shift blocks of size two. For this unitary,

~~~math
C_{(0,1),(1,2)}=C_{(1,0),(2,1)}=0.
~~~

The zero-shift coherence entries need not vanish, and in fact

~~~math
\begin{aligned}
C_{(0,0),(1,1)}&=w_2,\\
C_{(1,1),(2,2)}&=5w_2+4w_3+w_4,\\
C_{(0,0),(2,2)}&=w_2 .
\end{aligned}
~~~

These are respectively about 0.05572809, 0.43769410, and 0.05572809. Both gap-one self-coefficients, the two cross-coefficients, and the gap-two coefficient are explicitly checked in [the symbolic verifier](../verification/verify_spin1_critical_finite.py). Subtract $`(1-B_4)C_{\mathcal T}`$: the resulting two shifted blocks are diagonal nonnegative, the singleton shifted blocks are nonnegative, and the zero-shift block is untouched and positive. Thus $`\mathcal E=(1-B_4)\mathcal T+B_4\mathcal F`$ with CPTP $`\mathcal F`$. Its half-diamond error is at most $`B_4`$, matching the universal lower bound.

A [second independent construction](../verification/z4_exact.py) uses a partial exchange in sector 4 instead of sector 3, within-weight row permutations and fixed compensating input phases. It is fully dephasing, has the same maximal column error, and checks the exact z-only optimum to numerical tolerance. The symbolic CP decomposition above is not contingent on those numerical tolerances.

## 3. A strict lower bound for all-component conservation

For four bath spins, consider the total excitation sector 2 (magnetic weight $`M=1`$). Let $`v`$ be the normalized maximal-spin state $`J=3,M=1`$, whose total-spin representation has multiplicity one. Regard the target spin one as the symmetric pair of spin halves; the total state $`v`$ is the fully symmetric six-half state with two down spins. Write $`P`$ for the ground-target projector on this sector and $`Q=I-P`$. Thus

~~~math
\|Pv\|^2=\frac{\binom42}{\binom62}=\frac25,\qquad
\|Qv\|^2=\frac35.
~~~

Every invariant unitary acts on $`v`$ by a phase. For $`x=UQv/\sqrt{3/5}`$, its overlap magnitude with $`v`$ is exactly $`\sqrt{3/5}`$. If $`z=\|Px\|^2`$, Cauchy–Schwarz on the two projectors gives

~~~math
\sqrt{3/5}\le\sqrt{(2/5)z}+\sqrt{(3/5)(1-z)}.
~~~

The right side decreases for $`z\ge2/5`$ and equals the left side at $`z=24/25`$; hence $`z\le24/25`$. The excited-target input subspace in this sector has dimension five, and includes the normalized vector $`Qv/\sqrt{3/5}`$. Completing it to an orthonormal basis bounds the squared Frobenius norm of $`PUQ`$ by $`4+24/25`$ instead of five. Unitarity gives the same squared Frobenius norm for the reverse subblock $`QUP`$. The ground-target dimension is six; its residual trace in this sector is therefore at least $`1+1/25`$ instead of one. All other sectors retain the general rank bounds. After weighting the extra loss by $`w_2`$,

~~~math
e_4^{SU(2)}\ge B_4+w_2/25
=\frac{46\sqrt5-91}{25}.
~~~

This is approximately 0.4743650786, strictly above $`e_4^Z=B_4`$.

## 4. A certified all-component upper bound

The bath decomposes into spin 0, 1, and 2 with multiplicities 2, 3, and 1, respectively. After coupling to the spin-one target, the total spin sectors $`J=0,1,2,3`$ have multiplicities 3, 6, 4, 1. In each multiplicity space use the order of pairs (bath spin, multiplicity index), ordered first by bath spin then by index, starting indices at zero. Each block $`U_J`$ acts identically at all magnetic weights. The Clebsch–Gordan convention here couples target spin first, then bath spin.

Choose $`U_0=I_3`$, $`U_3=-1`$. Let $`U_1=-I_6`$ except for the subblock at indices (0,2,5), which is $`A_0\exp M`$ with

~~~math
A_0=\begin{pmatrix}0&0&1\\0&-1&0\\-1&0&0\end{pmatrix},\qquad
M=\frac1{100}\begin{pmatrix}0&-13&5\\13&0&13\\-5&-13&0\end{pmatrix}.
~~~

Let $`U_2=I_4`$ except for its ordered subblock at indices (0,3), the real rotation

~~~math
\begin{pmatrix}\cos(44/100)&\sin(44/100)\\
-\sin(44/100)&\cos(44/100)\end{pmatrix}.
~~~

These exact definitions give orthogonal multiplicity blocks and hence an exact invariant unitary. No rounding of its matrix entries is required. Read its reduced channel in the energy basis; the Choi coefficients below are rounded for exposition only.

| Coherence coefficient | Approximate value |
|---|---:|
| $`C_{(0,0),(1,1)}`$ (gap-one self) | −0.00813006443 |
| $`C_{(1,1),(2,2)}`$ (gap-one self) | 0.02740476752 |
| $`C_{(0,1),(1,2)}`$ (shift −1 cross) | −0.01145586998 |
| $`C_{(1,0),(2,1)}`$ (shift +1 cross) | −0.00708011702 |
| $`C_{(0,0),(2,2)}`$ (gap-two self) | 0.01114724510 |

Use $`a=1003/2000`$ and consider the Choi residual $`C_{\mathcal E}-a C_{\mathcal T}`$. Its zero-shift block is unchanged and positive. The remaining blocks are certified independently: two singleton diagonal checks and two positive two-by-two shifted blocks. In terms of the transition probabilities and $`c_-=C_{(0,1),(1,2)}`$, $`c_+=C_{(1,0),(2,1)}`$, sufficient remaining conditions are

~~~math
\begin{aligned}
P(0|2)-a&\ge0,&P(2|0)-ar^2&\ge0,\\
P(1|2)&\gt0,&P(0|1)-a-|c_-|^2/P(1|2)&\ge0,\\
P(2|1)&\gt0,&P(1|0)-ar-|c_+|^2/P(2|1)&\ge0 .
\end{aligned}
~~~

The [interval verifier](../verification/verify_su2_spin1_n4_interval.py) computes these six margins with 50-decimal interval arithmetic, using exact squared Clebsch–Gordan coefficients and exact rational angles in Rodrigues' matrix-exponential formula for the skew matrix $`M`$. Each margin is strictly positive, with the smallest greater than 0.0001127485. Hence $`\mathcal E=a\mathcal T+(1-a)\mathcal F`$ for CPTP $`\mathcal F`$. The resulting channel bound including a reference is

~~~math
\frac12\|\mathcal E-\mathcal T\|_\diamond\le1-a=0.4985.
~~~

Together the finite witnesses give a strict separation at four spins with certifiable all-component interval: $`B_4+w_2/25\le e_4^{SU(2)}\le0.4985`$. The highest-input error of the exhibited invariant witness itself is approximately 0.4982048205; it is not a converse for other unitaries. The [asymptotic theorem](critical-spin-one.md) does not require this finite upper bound or any numerical extrapolation.

See [verification](../verification/README.md) for the finite checks and construction checker.
