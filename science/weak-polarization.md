# How much polarization does a bath need?

The [fixed-polarization coefficient](diamond-prefactor.md) diverges as the bath approaches the maximally mixed state. Substituting a varying polarization into that formula can even predict an error above one. The relevant comparison is between the mean spin of the bath and its fluctuations.

## The crossover law

Use the [qubit beta-swap model](model.md). Let $`p=2q-1`$ denote **bath polarization** throughout this chapter. Take any sequence $`p=p_n\ge 0`$ tending to zero as $`n\to\infty`$. Write $`\lambda=\sqrt n\,p`$. With all three components conserved, the minimum down-input failure and the minimum half-diamond error obey

~~~math
\begin{aligned}
\delta_n^{SU(2)} &\sim e_n^{SU(2)} \sim F(\lambda),\\
F(a)&=\int_0^1 x^2 e^{-a^2(1-x^2)/2}\,dx .
\end{aligned}
~~~

Each equivalence is a ratio limit. **The same exchange at each size works for every such sequence.** For each total spin, pair as many multiplicity labels as possible across its two bath-spin branches, swap each pair and leave unmatched labels fixed. Apply this unitary identically at each magnetic weight. Fix the label ordering in advance. The unitary uses neither a polarization estimate nor a measurement of the bath.

Here $`F(0)=1/3`$ and $`F`$ strictly decreases to zero. Substituting $`y=a^2(1-x^2)/2`$ gives

~~~math
a^2 F(a)=\int_0^{a^2/2} e^{-y}\sqrt{1-2y/a^2}\,dy
\longrightarrow 1.
~~~

Thus the optimal error vanishes precisely when $`np^2\to\infty`$. At $`p=1/\sqrt n`$ the error tends to $`F(1)\approx0.275222`$, even though conserving just one spin component gives vanishing error. More precisely, if $`\lambda\to a\lt\infty`$, then

~~~math
\sqrt n\,e_n^{U(1)}
\longrightarrow 2[\phi(a)-a\Phi(-a)]
~~~

for the standard normal density and distribution function. Indeed, in the [exact binomial formula](population-law.md) put $`Y=(2K-n)/\sqrt n`$. Then $`Y`$ converges in law to $`N(a,1)`$. The scaled integrand equals

~~~math
\frac{2(1/\sqrt n-Y)_+}{1-Y/\sqrt n+2/n}.
~~~

On its positive set the denominator is at least one. Bounded second moments of $`Y`$ justify taking expectations, giving twice the mean negative part of the limiting normal variable.

## A direction hidden in the thermal state

First take $`\lambda\to a\lt\infty`$. We will bound every invariant unitary by resolving the bath into an ensemble of spins pointing along random directions. This decomposition is for the proof alone. The controller never learns a direction or a sector.

Let $`g_j`$ be the [bath-spin multiplicity](population-law.md). At $`p=0`$ choose spin $`j`$ with probability $`2^{-n}(2j+1)g_j`$, choose a uniform unit vector $`w`$ and take the spin-coherent state pointing along $`w`$ with maximally mixed multiplicity. This resolves the identity in each irrep by rotational symmetry. For general $`p`$ use the same states and multiply the joint probability by

~~~math
W_n(j,t)=
\frac{(1-p^2)^{n/2+j+1}}{(1-pt)^{2j+2}},
\qquad t=w_z .
~~~

This is the spin thermal representation of [Sidles, Theorem 1](https://arxiv.org/pdf/quant-ph/0401165), including the weight of the bath sector. To check the factors, put $`s=\tfrac12\ln[(1+p)/(1-p)]`$. Relative to the maximally mixed bath the thermal operator in sector $`j`$ is $`(1-p^2)^{n/2}e^{2sJ_z^{(j)}}`$. Apply $`e^{sJ_z^{(j)}}`$ on each side of the coherent resolution. A coherent vector is the symmetric product of $`2j`$ identical spinors. A spinor with initial axial coordinate $`t_0`$ acquires squared norm $`(1+pt_0)/\sqrt{1-p^2}`$ and new coordinate

~~~math
t=\frac{t_0+p}{1+pt_0},
\qquad \frac{dt_0}{dt}=\frac{1-p^2}{(1-pt)^2}.
~~~

The azimuth stays fixed. Multiplication of the norm factors and the Jacobian gives $`W_n`$. In particular the weighted measure has total mass one.

### A bound for arbitrary controls

For fixed $`j`$ and $`w`$ along the north pole, the induced qubit channel commutes with rotations about that pole. Write $`k`$ for its longitudinal Bloch slope and $`h`$ for the common transverse diagonal entry. An axial translation and an antisymmetric transverse part are allowed. Comparing the outputs at the two poles gives $`k\ge-1`$. The overlap of the normalized Choi state with the identity Bell state is $`(1+k+2h)/4`$, hence $`h\ge-(1+k)/2`$.

Invariance rotates the entire channel when $`w`$ rotates. Its laboratory $`zz`$ slope is $`kt^2+h(1-t^2)`$. Put $`T_j=\mathbb E[t^2\mid j]`$. The density of $`|t|`$ is nondecreasing because the sum of $`W_n(j,t)`$ and $`W_n(j,-t)`$ increases weakly for $`t\ge0`$. Thus $`T_j\ge1/3`$, the uniform value. The averaged slope satisfies

~~~math
kT_j+h(1-T_j)
\ge -T_j+\frac{(1+k)(3T_j-1)}2
\ge -T_j .
~~~

Only the **whole** channel must fix the Gibbs state. Its slope is $`-b+(1+b)\delta`$ by the [model](model.md), with $`b=(1-p)/(1+p)`$ and down-input failure $`\delta`$. Averaging the bound over $`j`$ gives

~~~math
\delta\ge(1+p)\,\mathbb E[(1-t^2)/2]-p.
~~~

### The limiting angular law

At zero polarization the variable $`R=2j/\sqrt n`$ tends to the radius of a standard three-dimensional normal. Indeed,

~~~math
2^{-n}(2j+1)g_j=
2^{-n}\binom{n}{n/2-j}\frac{(2j+1)^2}{n/2+j+1}.
~~~

Dividing by the mesh $`2/\sqrt n`$ and using the binomial local limit gives the density $`\sqrt{2/\pi}\,R^2e^{-R^2/2}`$ on compact intervals, with total limiting mass one. By Taylor expansion on bounded $`R`$, the likelihood $`W_n`$ converges uniformly there to $`\exp(aRt-a^2/2)`$. This is exactly the likelihood that shifts a standard normal vector by $`a`$ along the north axis. Its integral is one, so convergence on compact balls leaves no mass at infinity. Under the polarized measure,

~~~math
Rw\ \Longrightarrow\ G\sim N((0,0,a),I_3).
~~~

There is no atom at the origin. The limiting angular cost is therefore

~~~math
\begin{aligned}
\lim_n\mathbb E[(1-t^2)/2]
&=\mathbb E\frac{G_x^2+G_y^2}{2\|G\|^2}\\
&=\int_0^\infty
\frac{e^{-a^2s/(1+2s)}}{(1+2s)^{5/2}}\,ds
=F(a).
\end{aligned}
~~~

The second line follows by integrating $`e^{-s\|G\|^2}`$ over $`s`$ for the reciprocal, taking three Gaussian expectations and setting $`x=(1+2s)^{-1/2}`$. This proves the population lower bound.

## Why the exchange attains the channel bound

Restrict the analysis first to a compact annulus $`0\lt d\le R\le D`$. Both neighboring multiplicity ratios $`g_{j\pm1}/g_j`$ tend uniformly to one by the [multiplicity formula](population-law.md). In each branch the fraction of unmatched labels therefore vanishes.

For a coherent bath pointing north, $`m=j`$. The up input lies entirely in the higher total spin. After exchange into bath spin $`j+1`$ its retained-up probability is $`1/(2j+3)`$ by spin addition. The down input has weight $`2j/(2j+1)`$ in the lower total spin. On transfer to bath spin $`j-1`$ its retained-down probability is zero since the required weight $`m=j`$ is absent. The other branch has weight only $`1/(2j+1)`$. Including unmatched labels, both retained probabilities tend uniformly to zero. Cauchy–Schwarz bounds the coherence magnitude by the geometric mean of those probabilities.

Thus the north channel flips the two populations and erases coherence in the limit. At direction $`w`$ its Bloch matrix tends to $`-ww^{\mathsf T}`$ and its translation vanishes. The probability outside the annulus can be made arbitrarily small by the Gaussian limit. Averaging yields the Bloch matrix

~~~math
\mathrm{diag}(-F(a),-F(a),2F(a)-1).
~~~

The limiting beta-swap has matrix $`\mathrm{diag}(0,0,-1)`$. Their difference is a signed sum of Pauli conjugations with weights in $`I,X,Y,Z`$ order

~~~math
F(a)\,(0,-1/2,-1/2,1).
~~~

The triangle inequality gives half-diamond norm at most $`F(a)`$. A Bell input gives equality since the four conjugations produce orthogonal Bell states. In fixed dimension, entrywise convergence gives diamond-norm convergence. The residual coherence $`-F(a)`$ can be appreciable, yet its inclusion costs nothing beyond the population lower bound.

## When the mean spin dominates fluctuations

It remains to control **relative** error when $`\lambda\to\infty`$ while $`p\to0`$. The angular bound loses an additive $`p`$, which may exceed the expected error. We use the exact [three-sector leakage identity](population-law.md) instead. All estimates below refer to this regime.

Let $`T=\{j\ge np/4\}`$ and $`r=j-m`$. Since $`m=K-n/2`$ has mean $`np/2`$ and $`m\le j`$, Hoeffding's inequality gives $`\Pr(T^c)\le e^{-\lambda^2/8}`$. Write $`\mathbb E_j`$ for conditioning on bath spin. On $`T`$ the truncated geometric law gives

~~~math
\begin{aligned}
\mathbb E_j r
 &=\frac b{1-b}-\frac{(2j+1)b^{2j+1}}{1-b^{2j+1}}
 \sim\frac1{2p},\\
\mathbb E_j (r+1)^2&=O(p^{-2}).
\end{aligned}
~~~

These are uniform because $`jp\ge\lambda^2/4`$ and $`b\le e^{-2p}`$. The second moment follows by comparison with the untruncated geometric law. Concentration of $`m`$ and the bound on $`r`$ give $`2j/(np)\to1`$ in probability.

Write $`u=(r+1)/(2j+1)`$, $`v=1-u`$, $`R_j=g_{j+1}/g_j`$. On $`T`$, eventually $`g_{j-1}\ge g_j\ge g_{j+1}`$ because $`4j^2\ge n+2`$. Also $`R_j\to1`$ in probability since $`j/n\to0`$ and $`j`$ diverges. The two conditional leakage coefficients satisfy

~~~math
\begin{aligned}
L_-(j)&=\mathbb E_j\left[v\frac r{2j-1}\right]
=\frac{\mathbb E_j r}{2j}+O(\lambda^{-4}),\\
L_+(j)&=\mathbb E_j\left[u\frac{2j+1-r}{2j+3}\right]
=\frac{\mathbb E_j(r+1)}{2j}+O(\lambda^{-4}).
\end{aligned}
~~~

Indeed both remainders and $`\mathbb E_j u^2`$ are bounded by a constant times $`\mathbb E_j(r+1)^2/j^2`$. Each $`\lambda^2 L_\pm`$ is uniformly bounded on $`T`$ and tends in probability to $`1/2`$. Consequently

~~~math
S_n=\mathbb E[\mathbf1_T(L_-+R_j L_+)]
\sim \lambda^{-2}.
~~~

**Exchange.** On $`T`$ the same-spin lower block $`D_j`$ vanishes. Using the [signed coherence identity](diamond-prefactor.md) at full exchange, with $`x=1-r/(2j+1)`$, gives

~~~math
\begin{aligned}
\delta&=S_n+O(\lambda^{-4}),\\
c&=-S_n+\mathbb E[\mathbf1_T xu(1-R_j)]
  +O(e^{-\lambda^2/8}).
\end{aligned}
~~~

The multiplicity ratio gives $`1-R_j\le C(j+1)/n`$ on $`T`$, so the correction is $`O(1/(np))=o(\lambda^{-2})`$. In the **difference** from beta-swap, replacing $`b\delta`$ by $`\delta`$ in the up-input population term costs at most $`(1-b)\delta`$ in half-diamond norm. Replacing $`c`$ by $`-\delta`$ costs at most $`|c+\delta|/2`$ by the [block norm bound](diamond-prefactor.md). Both costs are $`o(\lambda^{-2})`$. The remaining difference has the signed Pauli weights above with $`F(a)`$ replaced by $`\delta`$.

**Converse.** It suffices to consider controls with $`\delta=O(\lambda^{-2})`$. Let $`A_j,D_j`$ be the same-spin blocks in the higher and lower total spins and $`s_j`$ the squared Frobenius norm transferred from bath spin $`j`$ to $`j-1`$. The event $`r=0`$ used in the fixed-polarization proof now has vanishing conditional probability on $`T`$. Instead, average over every $`r`$ in the bound

~~~math
\frac{\|uA_j+vD_j\|_F^2}{g_j}
\ge \frac{v^2}{2}\left(1-\frac{s_j}{g_j}\right)-u^2.
~~~

This follows from $`\|X+Y\|_F^2\ge\|Y\|_F^2/2-\|X\|_F^2`$ and column unitarity. The left side is part of the failure. Since $`\mathbb E_j v^2\ge1-O(\lambda^{-2})`$ and $`\mathbb E_j u^2=O(\lambda^{-4})`$, this yields

~~~math
\mathbb E[\mathbf1_T(1-s_j/g_j)]=O(\lambda^{-2}).
~~~

For the lower leakage, multiplying this deficit by $`L_-`$ costs $`O(\lambda^{-4})`$. The upper leakage loses the same order because, writing $`P_j=\Pr(j)`$, the [geometric weight shift](population-law.md) gives $`P_jR_j\le P_{j+1}`$. Indeed the missing upper fraction is $`R_j(1-s_{j+1}/g_{j+1})`$ when the neighbor exists and zero otherwise. Dropping the remaining nonnegative terms gives $`\delta\ge S_n-O(\lambda^{-4})`$.

This proves both ratio limits for diverging $`\lambda`$. Any subsequence has a further subsequence on which $`\lambda`$ converges in the extended half-line. The two arguments therefore give the ratio law for arbitrary drifting polarization. The [finite checks](../verification/README.md) test the channel and the angular integral independently.
