# Sharp population-transfer law

## Setting and statement

The target is one spin-1/2, initially down. The only supplied resource is a bath of $`n`$ independent spin-1/2 systems, each in $`\tau=\mathrm{diag}(q,1-q)`$ in the up/down basis. Fix $`1/2\lt q\lt 1`$ and define

```math
b=\frac{1-q}{q},\qquad \mu=q-\frac12.
```

For either conservation model, define the optimum failure probability

```math
\delta_n=\min_U\Pr_U(\downarrow\mid\downarrow).
```

The minimization is over deterministic joint unitaries on the target and precisely these bath spins, followed by discarding the bath. In the Abelian model $`U`$ commutes with total $`J_z`$; in the non-Abelian model it commutes with all three collective spin generators $`J_x,J_y,J_z`$. There is no auxiliary system, measurement, postselection, external directional reference, or bath replenishment. Unrestricted collective invariant unitaries are allowed; no assumption of efficient synthesis or geometric locality is made.

**Theorem.** For fixed $`1/2\lt q\lt 1`$, the optimum under full rotational conservation satisfies

```math
\boxed{\lim_{n\to\infty}n\,\delta_n^{SU(2)}
=\frac{2(1-q)}{(2q-1)^2}.}
```

For conservation of $`J_z`$ alone the exact finite-size optimum and its fixed-temperature asymptotic order are

```math
\begin{aligned}
\delta_n^{U(1)}
&=\mathbb E_{K\sim\mathrm{Bin}(n,q)}
\left[\max\left(0,1-\frac{K}{n-K+1}\right)\right],\\
\delta_n^{U(1)}
&=\Theta_q\!\left(n^{-3/2}
e^{-nD(1/2\Vert q)}\right),\\
D(1/2\Vert q)&=-\frac12\log\!\left(4q(1-q)\right)>0 .
\end{aligned}
```

Here $`D`$ uses natural logarithms and constants may depend on the fixed value of $`q`$. This matches the target, reservoir, charged number of spins, and collective control allowance across the two models; only the conserved generators differ.

The theorem proved on this page is for **population-transfer failure**. It is also a universal lower bound on complete-channel half-diamond error. The independent [adjusted construction](diamond-prefactor.md) cancels the residual coherence while preserving the leading population coefficient, proving the same sharp constant for the optimal complete-channel error under full rotational conservation. Under commuting-charge conservation the [channel construction](channel-and-construction.md) chooses disjoint residual bath labels in the two target-value sectors, attaining the exact finite-population optimum also as a complete-channel half-diamond error.

## Why this is a cooling statement

Both classes of joint unitaries preserve $`\tau^{\otimes(n+1)}`$, which is proportional to the exponential of total $`J_z`$. The induced target channel therefore preserves $`\tau`$. If $`t=\Pr(\uparrow\mid\downarrow)=1-\delta`$, stationarity implies $`\Pr(\downarrow\mid\uparrow)=bt`$. A diagonal input of up population $`p`$ is mapped to

```math
p'=p+t(1-p/q).
```

For $`p\lt q`$, the extreme Gibbs-preserving transfer is attained at $`t=1`$ (the beta-swap population map). Its deficit in achievable up population is exactly $`(1-p/q)\delta`$. In particular, for a maximally mixed target the endpoint is $`1-b/2`$, not one. The theorem does not claim purification of an arbitrary input to a pure up state.

## Abelian proof: a binomial dimension imbalance

Fix the total up-spin count $`k`$ of the target and bath. With the target initially down, the bath conditional on this count is uniform on a space of dimension $`d_k=\binom n k`$. The target-up subspace at the same total count has dimension $`a_k=\binom n{k-1}`$, with $`a_0=0`$. Any unitary restricted to this sector can transfer at most $`\min(d_k,a_k)`$ orthonormal directions from the down subspace into the up subspace: the summed transition probability cannot exceed either subspace dimension. Exchanging that many bath/target basis vectors attains this cap. Different total-count sectors are independent, giving

```math
\delta_n^{U(1)}
=\sum_{k=0}^n \binom n k q^k(1-q)^{n-k}
\max\left(0,1-\frac{\binom n{k-1}}{\binom n k}\right).
```

This is the exact formula in the theorem. To obtain its prefactor order, let $`k_* = \lfloor n/2\rfloor`$. Only $`k\leq k_*`$ contributes, and the conditional failure there is

```math
f(k)=\frac{n-2k+1}{n-k+1}.
```

At the boundary $`f(k_*)=\Theta(1/n)`$. For $`h\geq0`$ with $`k_*-h\geq0`$, $`f(k_*-h)\leq C(h+1)/n`$ with an absolute constant. The binomial probabilities decay geometrically below that boundary, since

```math
\frac{\Pr(K=k-1)}{\Pr(K=k)}
=\frac{k}{n-k+1}b\leq b<1.
```

Thus the lower bound from $`k_*`$ alone and the upper bound summing $`(h+1)b^h`$ show

```math
\delta_n^{U(1)}=\Theta_q\!\left(\frac{\Pr(K=k_*)}{n}\right).
```

Stirling's formula gives $`\Pr(K=k_*)=\Theta_q(n^{-1/2}e^{-nD(1/2\Vert q)})`$ for both parities of $`n`$. Together these prove the displayed prefactor order. This error is exponentially small because the bath's atypically low total up count is the only sector-level obstruction.

## Rotational proof: the exact three-sector leakage identity

### Spin weights and multiplicities

Use the spin decomposition of the bath,

```math
\mathcal H_B=\bigoplus_j V_j\otimes\mathbb C^{g_j},\qquad
g_j=\binom n{n/2-j}-\binom n{n/2-j-1},
```

where $`j=n/2,n/2-1,\ldots`$ ends at zero or one half, and missing multiplicities are zero. Total spin $`J`$ of target plus bath contains the two bath-spin branches $`j=J\pm1/2`$ when present. By Schur's lemma, every allowed SU(2) unitary has the form $`\bigoplus_J I_{V_J}\otimes U_J`$. Thus it may arbitrarily mix multiplicity labels within a total-spin block, but it must act identically at each magnetic weight of that block.

Let $`m`$ denote bath magnetic weight and $`r=j-m`$ its distance from the highest weight. The bath is uniform on the multiplicity labels. Writing $`p_j`$ for the probability of spin $`j`$, its weight distribution is

```math
\begin{aligned}
Z_j&=\sum_{r=0}^{2j}b^r, &
\Pr(r\mid j)&=b^r/Z_j,\\
p_j&=C_n g_j b^{-j}Z_j ,
\end{aligned}
```

where $`C_n`$ is the normalization. Thus the conditional moments of $`r`$ are bounded uniformly in $`j`$ (for fixed $`b\lt 1`$). Also $`m=K-n/2`$ in distribution with $`K\sim\mathrm{Bin}(n,q)`$. From binomial concentration, the geometric tail for $`r`$, and $`j=m+r`$, it follows that $`j/n\to\mu`$ in probability, with exponentially small tails for any fixed nonzero deviation. In particular, the typical set

```math
T_n=\{j:j\geq \mu n/2\}
```

has probability $`1-e^{-\Omega_q(n)}`$. This set is used only for estimates, not physical postselection.

### Three orthogonal down-output branches

For a down-target input and a bath weight $`m=j-r`$, define the squared Clebsch-Gordan amplitudes in total-spin branches $`J_+=j+1/2`$ and $`J_-=j-1/2`$:

```math
u=\frac{r+1}{2j+1},\qquad
v=\frac{2j-r}{2j+1}.
```

Use a consistent real Clebsch-Gordan convention with positive down components in both branches. In $`U_{j-1/2}`$, let $`C_j`$ be the block mapping bath spin $`j`$ to bath spin $`j-1`$, and $`D_j`$ its same-$`j`$ block. Define $`s_j=\lVert C_j\rVert_F^2`$, with the Frobenius norm. Column unitarity gives

```math
\lVert D_j\rVert_F^2=g_j-s_j,\qquad
0\leq s_j\leq\min(g_j,g_{j-1}).
```

In $`U_{j+1/2}`$, denote the same-$`j`$ block by $`A_j`$. The map from bath $`j`$ to $`j+1`$ has squared Frobenius norm $`s_{j+1}`$: opposite rectangular off-diagonal blocks of a unitary have equal squared Frobenius norm, by comparing the row and column norm identities for a diagonal block. Consequently $`\lVert A_j\rVert_F^2=g_j-s_{j+1}`$. At the upper endpoint set $`g_{n/2+1}=s_{n/2+1}=0`$.

A down output conserves the input bath magnetic weight $`m`$. Its bath spin may be $`j-1,j,j+1`$; those output spaces are orthogonal. The first comes only from $`J_-`$, and has squared output down amplitude $`r/(2j-1)`$ after the multiplicity exchange. The third comes only from $`J_+`$, and has squared output down amplitude $`(2j+1-r)/(2j+3)`$. In the middle bath-spin sector, the two paths interfere coherently. For $`j\geq 1`$ the exact conditional failure probability, averaged over initial multiplicity labels, is therefore

```math
\boxed{
\delta(j,r)=
v\frac{r}{2j-1}\frac{s_j}{g_j}
+\frac{\lVert u A_j+vD_j\rVert_F^2}{g_j}
+u\frac{2j+1-r}{2j+3}\frac{s_{j+1}}{g_j}.
}
```

At the extremal magnetic weights, a forbidden down amplitude is zero. At small spin $`j\lt 1`$ an absent branch is omitted; these sectors fall outside $`T_n`$ once $`n`$ is sufficiently large, so no singular denominator is used there. The full probability is the average over $`p_j`$ and $`\Pr(r\mid j)`$. The identity is valid for arbitrary multiplicity unitaries, not just swap constructions.

## Achievability: exchange multiplicity branches

Within each total-spin block, exchange matched orthonormal basis vectors between its two bath-spin branches up to the smaller multiplicity; leave unmatched vectors fixed. Use the same exchange at every magnetic weight in that block. This is a deterministic SU(2)-invariant unitary and has

```math
s_j=\min(g_j,g_{j-1}).
```

The multiplicity comparison,

```math
\frac{g_{j-1}}{g_j}
=\frac{(2j-1)(n/2+j+1)}{(2j+1)(n/2-j+1)},
```

shows $`g_{j-1}\geq g_j`$ as soon as $`4j^2\geq n+2`$, for the existing neighboring sectors. Thus for all sufficiently large $`n`$ and every $`j\in T_n`$, the exchange has $`s_j=g_j`$, $`D_j=0`$, and $`s_{j+1}=g_{j+1}`$ (including the zero upper-endpoint convention). The central same-spin error in the leakage identity is at most $`u^2`$. Averaged over the truncated geometric distribution of $`r`$, this is $`O_q(n^{-2})`$ on $`T_n`$.

For compactness define the two conditional leakage factors on this set,

```math
L_-(j)=\mathbb E\left[v\frac{r}{2j-1}\biggm|j\right],\qquad
L_+(j)=\mathbb E\left[u\frac{2j+1-r}{2j+3}\biggm|j\right].
```

Both are $`O_q(n^{-1})`$ uniformly over $`T_n`$. Define the scalar sum

```math
S_n=\sum_{j\in T_n}p_j
\left[L_-(j)+L_+(j)\frac{g_{j+1}}{g_j}\right].
```

The exchange yields

```math
\delta_{n,\mathrm{exchange}}^{SU(2)}
\leq S_n+O_q(n^{-2})+e^{-\Omega_q(n)}.
```

In particular $`S_n=O_q(n^{-1})`$. To evaluate its limit, the conditional distribution of $`r`$ approaches the untruncated geometric distribution whenever $`j\to\infty`$, with

```math
\mathbb E[r]=\frac{b}{1-b},\qquad
\mathbb E[r+1]=\frac{1}{1-b}.
```

Also

```math
\frac{g_{j+1}}{g_j}
=\frac{n/2-j}{n/2+j+2}\frac{2j+3}{2j+1}
\longrightarrow \frac{1/2-\mu}{1/2+\mu}=b
```

in probability under $`p_j`$. Since $`j/n\to\mu`$, on the typical set $`nL_-(j)`$ and $`nL_+(j)`$ converge in probability to $`\mathbb E[r]/(2\mu)`$ and $`\mathbb E[r+1]/(2\mu)`$ respectively. Their uniform bounds on that set, and the bounded multiplicity ratio, justify convergence of the average. Hence

```math
\lim_{n\to\infty} nS_n
=\frac{\mathbb E[r]+b\mathbb E[r+1]}{2\mu}
=\frac{2(1-q)}{(2q-1)^2}.
```

The existence of the exchange proves the desired upper limit.

## Converse: near-optimal population transfer forces both leaks

Consider an optimal invariant unitary, which exists by compactness, or one with error within $`O(n^{-2})`$ of the optimum. The exchange already implies its failure is $`O_q(n^{-1})`$. We show that this forces nearly complete transfer out of the same-$`j`$ block of $`J_-`$, and thereby fixes the two orthogonal leakage terms to leading order.

Condition on $`r=0`$. Its conditional probability given any $`j`$ is $`1/Z_j\geq1-b`$. Here $`u=1/(2j+1)`$ and $`v=2j/(2j+1)`$. The norm inequality $`\lVert X+Y\rVert_F^2\geq\lVert X\rVert_F^2/2-\lVert Y\rVert_F^2`$ and the unitarity identities give

```math
\frac{\lVert uA_j+vD_j\rVert_F^2}{g_j}
\geq \frac{v^2}{2}\left(1-\frac{s_j}{g_j}\right)-u^2.
```

On $`T_n`$, $`v`$ is bounded below by a positive absolute constant and $`u^2=O_q(n^{-2})`$. Averaging this bound over $`j\in T_n,r=0`$, using the positive probability of that event and the nonnegative remaining error contributions, shows

```math
\sum_{j\in T_n}p_j\left(1-\frac{s_j}{g_j}\right)
=O_q(n^{-1}).
```

The first leakage in the exact identity thus loses only $`O_q(n^{-2})`$ relative to replacing $`s_j/g_j`$ by one: its coefficient averaged over $`r`$ is uniformly $`O_q(n^{-1})`$ on $`T_n`$.

For the upper bath-spin leakage, replacing $`s_{j+1}/g_j`$ by $`g_{j+1}/g_j`$ likewise costs only $`O_q(n^{-2})`$. In detail, the weight formula gives the exact shift inequality

```math
p_j\frac{g_{j+1}}{g_j}
=b\frac{Z_j}{Z_{j+1}}p_{j+1}\leq b p_{j+1}
```

whenever the neighboring sector exists. Since $`j+1\in T_n`$ whenever $`j\in T_n`$ and the sector exists,

```math
\sum_{j\in T_n}p_j\frac{g_{j+1}-s_{j+1}}{g_j}
\leq b\sum_{\ell\in T_n}p_\ell\left(1-\frac{s_\ell}{g_\ell}\right)
=O_q(n^{-1}).
```

The endpoint without a neighboring sector contributes zero. The coefficient $`L_+(j)`$ is again uniformly $`O_q(n^{-1})`$ on $`T_n`$.

Now discard the nonnegative middle-sector error and the nontypical contributions. The two remaining leakage terms prove the converse

```math
\delta_n^{SU(2)}\geq S_n-O_q(n^{-2}).
```

Together with the matching exchange upper bound and the evaluated limit of $`nS_n`$, this establishes the sharp coefficient.

The mechanism is the shared total-spin multiplet: an almost perfect transfer requires moving nearly all of the dominant $`J_-`$ multiplicity branch to bath $`j-1`$. The residual Clebsch-Gordan down amplitude in that destination produces one unavoidable term. Unitarity forces the reciprocal exchange, and creates a second unavoidable down amplitude on bath $`j+1`$. Those terms cannot cancel because their bath-spin sectors are orthogonal. This is not a limitation that more collective control can remove within the stated model.

## Boundary polarizations

The fixed-$`q`$ coefficient is not uniform as $`q\to1/2`$. The maximally mixed bath at exactly $`q=1/2`$ has a different behavior:

- For $`U(1)`$, the exact dimension formula telescopes. The optimal failure is $`2^{-n}\binom n{\lfloor n/2\rfloor}=\Theta(n^{-1/2})`$.
- For $`SU(2)`$, an invariant bath and an invariant joint unitary induce an SU(2)-covariant target channel. On a single spin-1/2 this is a depolarizing channel with Bloch scaling $`\eta`$. Complete positivity requires $`\eta\geq-1/3`$ (the eigenvalue conditions of its normalized Choi matrix, equivalently $`1+3\eta\geq0`$ and $`1-\eta\geq0`$). Thus $`\Pr(\uparrow\mid\downarrow)=(1-\eta)/2\leq2/3`$ for all bath sizes.

The latter ceiling is attained asymptotically. Within each bath spin $`j`$, choose opposite scalar phases on its two total-spin branches $`J_+,J_-`$, where present, without exchanging multiplicities. The down-to-up probability is then $`4uv`$. At $`q=1/2`$ the weight $`r`$ given $`j`$ is uniform, and the average is

```math
\frac{1}{2j+1}\sum_{r=0}^{2j}
\frac{4(r+1)(2j-r)}{(2j+1)^2}
=\frac23\left(1-\frac{1}{(2j+1)^2}\right).
```

Here $`j\to\infty`$ in probability, since $`\Pr(j\leq L)\leq\Pr(|m|\leq L)=O_L(n^{-1/2})`$ for each fixed $`L`$ by the central binomial bound. Averaging over bath spin proves $`\delta_n^{SU(2)}\to1/3`$. At the opposite endpoint $`q=1`$, any ordinary SWAP between the target and a supplied bath spin achieves zero failure for $`n\geq1`$ even under SU(2).

These boundaries do not assert a uniform limit in the joint regime of growing $`n`$ and decreasing polarization. In particular the critical window $`q-1/2=\Theta(n^{-1/2})`$ is not settled here. The sharp coefficient is a fixed-interior-polarization result; its divergence as $`q\downarrow1/2`$ is consistent with the nonzero zero-polarization obstruction.
