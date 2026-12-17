# A deficit for every full slot

## First, a normalized compression

Fix a density matrix $\sigma$ on the $n$-dimensional input. Put
$$
 T=\sigma-I/n,\quad R=A\sigma A^\dagger,\quad
 Z=\operatorname{tr}R,\quad X=\operatorname{tr}(R-ZI/d)^2 .
$$
All averages in this step concern just the fresh $A$. We claim
$$
 \mathbb E\|R/Z-I/d\|_F^2=\mathbb E[X/Z^2]\ \ge\
 C_d\operatorname{tr}T^2,\qquad
 C_d=\frac{(n+2)^2}{(n+1)(d+2)^2}.
$$
The scalar part of $\sigma$ cancels out of $R-ZI/d$, so $X$ is quadratic in $T$. Project $R$ on an orthonormal basis of traceless Hermitian matrices with the trace inner product. Each component has mean square $\operatorname{tr}T^2/(n^2-1)$: pad the basis element with zeros to size $n$ and use the [two-copy average](local.md) of the conjugated tensor square of $T$, namely $(\mathrm{Swap}-I/n)\operatorname{tr}T^2/(n^2-1)$ by tracing against identity and swap. Hence
$$
 \mathbb E X=\frac{d^2-1}{n^2-1}\operatorname{tr}T^2
 =\frac{\operatorname{tr}T^2}{n+1}.
$$
Moreover $\mathbb E[X(Z-d/n)]$ is a constant times $\operatorname{tr}T^3$: it is a conjugation-invariant homogeneous cubic in $T$. On eigenvalues it is a symmetric cubic, a combination of the third power sum, the product of the first two power sums and the cube of the first; the first power sum vanishes.

If $T\ne0$, this makes $\mathbb E[XZ]/\mathbb E X$ affine in $\operatorname{tr}T^3/\operatorname{tr}T^2$ with intercept $d/n$. For pure $\sigma$, the argument is $(n-2)/n$ and the value is $(d+2)/(n+2)$ by $X=(1-1/d)Z^2$ and the beta moments. Thus the slope is positive. For eigenvalues $\lambda_i$ of any $\sigma$ we have
$$
 \frac{n-2}{n}\operatorname{tr}T^2-\operatorname{tr}T^3
 =\sum_i(\lambda_i-1/n)\lambda_i(1-\lambda_i)
 =\frac1n\sum_{i<j}(\lambda_i-\lambda_j)^2(1-\lambda_i-\lambda_j)\ge0.
$$
Consequently the $X$-weighted mean of $Z$ is at most its value for a pure input. Apply Jensen to $z^{-2}$ under the probability measure with density $X/\mathbb E X$. This proves the claim, with the $T=0$ case automatic.

## How much bias reaches the input?

Fix a full left slot $j$ of the last layer. Its two incoming wires come from different isometries of the previous odd layer, on pairs $j$ and $j+1$ numbered from one. Delay these two isometries and all last-layer gates touching any of their four output wires. There is the target gate and there are $k\le2$ neighbors. All other operations can be made first, including the two preceding coisometries. Normalize. The state is independent of all delayed draws; only disjoint operations were interchanged on the unnormalized vector.

Reveal the two isometries. The marginal $\sigma_0$ of the incoming target wires now satisfies $\mathbb E\|\sigma_0-I/n\|_F^2\ge\delta_d$ by [the output-wire calculation](local.md). Next apply the neighbors, leaving a normalized marginal $\sigma$ on those same wires and a joint squared norm $Z'$. Conditional on the state just before those neighbors,
$$
 \mathbb E[Z'(\sigma-I/n)]=d^{-k}(\sigma_0-I/n).
$$
Indeed, tracing out the other wires inserts the neighbors' effects, each with average $I/d$; the scalar term uses $\mathbb E Z'=d^{-k}$. Cauchy–Schwarz and the joint second-moment bound give
$$
 \mathbb E\|\sigma-I/n\|_F^2\ge
 \frac{d^{-2k}}{\mathbb E (Z')^2}\|\sigma_0-I/n\|_F^2
 \ge\left(\frac{n+1}{d(d+1)}\right)^k\|\sigma_0-I/n\|_F^2 .
$$
This accounts even for a neighbor straddling the cut. Finally reveal the target compression; its output isometry preserves the slot spectrum. For the normalized final marginal $\tau_j$ on this slot the result is
$$
 \mathbb E\|\tau_j-I/d\|_F^2\ge
 C_d\left(\frac{n+1}{d(d+1)}\right)^2\delta_d=c_d .
$$

## Summing deficits without slot independence

For any $d$-dimensional state $\tau$, $\log d-H_1(\tau)\ge\|\tau-I/d\|_F^2$. In its eigenbasis this is a relative entropy against uniform. If nonuniform, group positive deviations together and the rest together. The log-sum inequality bounds the relative entropy below by the binary one, which is at least twice the squared mass shift by its second derivative $1/[x(1-x)]\ge4$ in the first probability and continuity. The sum of squared deviations is at most twice that squared shift.

The joint $H_1$ is at most the sum of slot entropies: take the product of marginal eigenbases, pass to the diagonal (entropy cannot decrease by concavity since squared overlaps form a doubly stochastic matrix), and use classical subadditivity by nonnegativity of relative entropy to the product of the marginals. The other $b-r$ slots cost at most $\log d$ each. Finally $H_2\le H_1$ by Jensen for $-\log$ on eigenvalues sampled with their own weights. Adding and taking expectations proves the [upper estimate](results.md), also when there are no full slots.

