# Sharp complete-channel prefactor

The [population law](population-law.md) gives the sharp asymptotic down-input failure. A small deterministic adjustment to the invariant multiplicity exchanges also cancels the target coherence. This establishes the same leading constant for the complete channel, not just its population action.

## Theorem

In the model with all three total spin components conserved, let

```math
e_n^{SU(2)}=\min_U\frac12\|\Lambda_U-\mathcal B_b\|_\diamond,
\qquad
b=\frac{1-q}{q},\quad \mu=q-\frac12.
```

For each fixed $`1/2\lt q\lt 1`$,

```math
\boxed{\lim_{n\to\infty} n e_n^{SU(2)}
=\frac{2(1-q)}{(2q-1)^2}.}
```

The lower bound is the down-input population test. The construction below attains the coefficient with exactly vanishing coherence for all sufficiently large $`n`$. The limiting argument does not give bounds uniform in $`q`$.

## 1. Adjustable multiplicity exchanges

For a real parameter $`t`$ in $`[-1,1]`$, define one joint conserving unitary as follows. In each total-spin block, pair the basis vectors of the smaller bath-spin multiplicity branch with the first equally many vectors of the larger branch. In each matched pair, with the lower-spin label first, replace its exchange by the real rotation

```math
R_t=\begin{pmatrix}t&-\sqrt{1-t^2}\\\sqrt{1-t^2}&t\end{pmatrix}.
```

Unmatched labels are unchanged; make the same rotation at every magnetic weight of this total-spin block. This is an invariant unitary for every $`t`$, with no new resource or measurement. The orientation of the exchanged off-diagonal vectors differs from the simple swap, but the Gram products below are unaffected.

Reuse the population proof notation $`T_n=\{j:j\geq \mu n/2\}`$ and $`g_j`$. For all sufficiently large $`n`$, every $`j`$ in $`T_n`$ satisfies $`g_{j-1}\geq g_j\geq g_{j+1}`$, including the convention of zero multiplicity beyond the highest bath-spin sector. Put $`R_j=g_{j+1}/g_j`$. The two same-$`j`$ blocks in total spin $`j+1/2`$ and $`j-1/2`$, respectively, are

```math
A_j=tP_j+I-P_j,\qquad D_j=tI,
```

where $`P_j`$ is the multiplicity-space projector of rank $`g_{j+1}`$ onto the first matched labels. Thus the three normalized Gram products are

```math
\begin{aligned}
a_2&=\|A_j\|_F^2/g_j=1-R_j+t^2R_j,\\
d_2&=\|D_j\|_F^2/g_j=t^2,\\
a_d&=\mathrm{Tr}(A_jD_j)/g_j=t(1-R_j)+t^2R_j.
\end{aligned}
```

Both exchanged branch probabilities are multiplied by $`1-t^2`$ relative to full exchange.

## 2. Signed coherence identity

For the input weight $`m=j-r`$, denote the squared input Clebsch-Gordan coefficients for down and up target values by

```math
\begin{aligned}
u&=\frac{r+1}{2j+1},&v&=\frac{2j-r}{2j+1},\\
x&=\frac{2j-r+1}{2j+1},&y&=\frac{r}{2j+1}.
\end{aligned}
```

Here $`u,x`$ correspond to total spin $`j+1/2`$, and $`v,y`$ to total spin $`j-1/2`$. Define the unadjusted two orthogonal leakage probabilities on $`T_n`$ by

```math
L(j,r)=v\frac{r}{2j-1}+u\frac{2j+1-r}{2j+3}R_j.
```

For both population and coherence, conditional on bath spin and weight we average over bath multiplicity. Using the same-bath-spin amplitudes $`uA_j+vD_j`$ for a down target remaining down and $`xA_j+yD_j`$ for an up target remaining up, the exact conditional expressions are

```math
\begin{aligned}
\delta(j,r;t)&=(1-t^2)L(j,r)
+u^2a_2+v^2d_2+2uv a_d,\\
c(j,r;t)&=-(1-t^2)L(j,r)
+xu a_2+yv d_2+(xv+yu)a_d.
\end{aligned}
```

The minus sign in the coherence identity matters. Choose real Clebsch-Gordan coefficients with both input spin components positive on the higher total-spin branch; on the lower branch choose the up component negative and the down component positive. If the bath spin goes from $`j`$ to $`j-1`$, the two retained-target amplitudes are opposite in sign because the input is in the lower branch and the output is in the higher branch. Their squared magnitude factors are both $`vr/(2j-1)`$. The same multiplicity off-diagonal block occurs for either retained target value, so their overlap contributes the negative of the down leakage from this bath-spin sector. If the bath spin instead goes from $`j`$ to $`j+1`$, the output is in the lower branch and its up component supplies the minus sign. Again the retained-target magnitudes are equal and the coherence contribution is the negative of that sector's population leakage. The unchanged bath-spin paths have positive squared input/output Clebsch-Gordan factors. Multiplying their two amplitudes gives the displayed same-sector Gram terms. All three final bath-spin sectors are mutually orthogonal.

The formulas also have vanishing coefficients for forbidden weights at branch endpoints. For small nontypical spins no singular denominator is required: use the original unitary and bound the population failure by one and the coherence magnitude by one, by Cauchy-Schwarz on the retained-target bath vectors. The same bounds hold for every $`t`$.

## 3. Weak rotations cancel the leading coherence

Fix a bounded real $`k`$ and choose $`t=k/n`$ for sufficiently large $`n`$. On $`T_n`$, both $`u`$ and $`y`$ are bounded by $`C_q(r+1)/n`$ and the conditional moments of $`r`$ are uniformly bounded by the geometric tails. The terms in the same-spin population error have averaged size $`O_{q,k}(n^{-2})`$, uniformly on this set, since $`a_2\leq1`$, $`d_2=t^2`$ and $`|a_d|\leq |t|`$. The factor $`t^2L`$ is smaller still. Atypical contributions are exponentially small uniformly in $`t`$, since their total probability is exponentially small. It follows from the leakage calculation in the population law that

```math
\lim_{n\to\infty}n\delta(k/n)=
C_q:=\frac{2(1-q)}{(2q-1)^2}.
```

This limit holds uniformly for $`k`$ in any fixed compact interval.

For the coherence, the leading same-spin terms are $`xu(1-R_j)`$ and $`t(xv+yu)(1-R_j)`$. All omitted terms have averaged absolute size $`O_{q,k}(n^{-2})`$ on $`T_n`$ by the same bounds. Under the bath law, $`j/n\to\mu`$ and $`R_j\to b`$ in probability. The truncated geometric mean of $`r+1`$ approaches $`1/(1-b)`$. Uniform moment bounds on the typical set justify convergence in the weighted averages, in particular

```math
\begin{aligned}
\lim_n n\,\mathbb E[\mathbf1_{T_n}xu(1-R_j)]
&=\frac1{2\mu},\\
\lim_n\mathbb E[\mathbf1_{T_n}(xv+yu)(1-R_j)]&=1-b.
\end{aligned}
```

The two leakage terms have limit $`n\mathbb E[\mathbf1_{T_n}L]=C_q`$. Thus

```math
\lim_{n\to\infty} n c(k/n)=\frac1{2\mu}-C_q+k(1-b).
```

The limiting constant is real; indeed every matrix of the construction is real in the fixed computational basis and therefore $`c(t)`$ is real at each finite size. Define $`k_*=(C_q-1/(2\mu))/(1-b)`$. Taking $`t=(k_*-1)/n`$ and $`t=(k_*+1)/n`$ produces opposite strict signs for $`c`$ for all sufficiently large $`n`$. As the constructed channel is continuous in $`t`$, there is a deterministic choice $`t_n`$ between these values with $`c(t_n)=0`$ exactly. The compact-interval uniform population limit applies to this choice: its loss in the leading population coefficient is zero. No observed flag or postselection is involved; the scalar is chosen as a function of the known $`n,q`$.

## 4. Exact error when the coherence vanishes

Every candidate channel preserves the target bath state and is phase covariant. For a target-reference density operator with blocks $`\rho_{st}`$, the difference from beta-swap has population part

```math
Z\otimes(b\delta\rho_{\uparrow\uparrow}-\delta\rho_{\downarrow\downarrow}),
```

with $`Z=|\uparrow\rangle\langle\uparrow|-|\downarrow\rangle\langle\downarrow|`$. Its trace norm is at most $`2\delta`$, since $`b\lt 1`$ and the traces of the diagonal blocks sum to one. The off-diagonal part has trace norm at most $`2|c|\|\rho_{\uparrow\downarrow}\|_1`$, itself bounded by $`|c|`$ using positivity of the input blocks. Consequently for every permissible channel

```math
\delta\leq\tfrac12\|\Lambda_U-\mathcal B_b\|_\diamond
\leq\delta+\frac{|c|}{2}.
```

For the chosen zero-coherence channel the bounds coincide at every sufficiently large finite size. Its sharp population prefactor is the universal lower bound on complete-channel error, proving the theorem.

The [weak-polarization proof](weak-polarization.md) treats $`q\to1/2`$ separately. In that regime, a full exchange can leave appreciable coherence and still attain the optimal leading channel error. For Abelian conservation, the [exchange construction](channel-and-construction.md) instead attains the exact finite-size population formula as the diamond error.
