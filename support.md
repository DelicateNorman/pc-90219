# A tail bound for the Schmidt spectrum

## Cost of a filter on a ratio

For any density matrices $\sigma,\tau$ in dimension $n$, the same fresh projection in numerator and denominator satisfies
$$
 \mathbb E\frac{\operatorname{tr}(Q\tau)}{\operatorname{tr}(Q\sigma)}
 \le K_d:=1+\frac{d}{n-1}.
$$
By convexity of the reciprocal it suffices to consider a pure denominator $|v\rangle\langle v|$. By rotations fixing $v$, $\mathbb E[Q/\langle v,Qv\rangle]$ is one on $v$ and scalar on its orthogonal complement. Its trace is $d(d+1)$ by the [inverse beta moment](local.md), so that scalar is $K_d$. In fact orthogonal pure states attain this cost.

Consequently for fixed vectors $x,y$ with $y\ne0$ and a tensor product $D$ of $g$ fresh independent coisometries on disjoint pairs, acting by identity elsewhere,
$$
 \mathbb E\frac{\|Dx\|^2}{\|Dy\|^2}
 \le K_d^g\,\frac{\|x\|^2}{\|y\|^2}.
$$
Normalize each surviving vector separately to apply the single-step inequality to their pair marginals, conditionally at each step. Zero numerators are trivial.

## Selecting isometries

In the last layer consider the $h=\lceil r/2\rceil$ full left slots with odd index $j$. Each is fed by two preceding isometries, with no repetitions across these targets. For each such isometry single out the wire going to the target and let $B$ consist of the $s=n-d$ rows of $W$ for which that wire is not zero in the computational basis. Use the test
$$
 B^\dagger B\le \varepsilon I,\qquad \varepsilon=1/12\ (d=2)\ \text{or}\ 1/6\ (d=3)
$$
according to the dimension. A target is selected if **both** isometries pass.

Here $B$ is uniform in Lebesgue measure on the complex $s$ by $d$ operator norm unit ball. To verify this, write $B_l$ for the first $l$ columns and $R_l=I_s-B_lB_l^\dagger$. Given $l<d$ complete columns of $W$, the next column is uniform on the unit sphere in their $(n-l)$-dimensional orthogonal complement. Projection of that complement to the $s$ tested rows, as a matrix times its adjoint, gives $R_l$. Starting from $R_0=I_s$, the tested part $z$ of the next column therefore has the law of $R_l^{1/2}$ times the first $s$ coordinates of a uniform complex unit vector in dimension $n-l$. The squared length before this transformation is beta with parameters $s,d-l$, and direction uniform. By polar coordinates and the real Jacobian $\det R_l$, its conditional density up to a dimension-only constant is
$$
 \frac{(1-z^\dagger R_l^{-1}z)^{d-l-1}}{\det R_l}
 =\frac{(\det R_{l+1})^{d-l-1}}{(\det R_l)^{d-l}},
 \qquad R_{l+1}=R_l-zz^\dagger>0.
$$
The support follows by the rank-one update and the boundary has probability zero at every step. The factors telescope to a constant, proving uniformity.

Scaling this ball by $\sqrt{\varepsilon}$ gives pass probability $\varepsilon^{sd}$. Given passage, $B$ has the law of $\sqrt{\varepsilon}$ times the unconditioned block. Thus $\mathbb E[B^\dagger B\mid\text{pass}]=\lambda I$ with $\lambda=\varepsilon s/n$ by the unconditioned first moment. The number $k$ of selected targets is binomial with parameters $h,p=\varepsilon^{2sd}$, since the pairs are disjoint. Write $t=ph/2$. Then
$$
 \mathbb P(k<t)\le \exp(-ph/8)
$$
by applying Markov to $2^{-k}$ and using $(1-\log 2)/2\ge1/8$.


## Joint bad outcomes

Condition only on the list of selected targets. On the logical output of each selected target define its good line by the span of $A|00\rangle$ (use an arbitrary line if zero), and the bad projector $D_j^\perp$ by its orthogonal complement. In physical coordinates apply the final isometries to the slots. These binary tests are on distinct slots; consider their joint measurement under the normalized output. Its probabilities are used only as a mathematical device.

Take any subset of $u$ selected targets. As in the [mean estimate](mean.md), hold back their $2u$ preceding isometries and all final gates touching the outputs of those isometries. There are $g\le3u$ such final gates, including the targets. After applying the other operations and normalizing, the held isometries are still independent with their individual pass laws: selection in each such pair is an intersection of separate events, and the other pairs used for selection are disjoint. The held final gates have not been conditioned on at all.

Apply the held isometries to obtain a unit vector $y$. Let $x$ be $y$ projected off $|00\rangle$ on **each** of the $u$ target inputs (product of the complementary projections). Averaging over the held isometries,
$$
 \mathbb E\|x\|^2=\big[1-(1-\lambda)^2\big]^u .
$$
Indeed each tested zero-wire effect pulls back to $I-B^\dagger B$; use the independent scalar averages on all $2u$ factors before tracing in the arbitrary joint input state.

Write $D$ for the product of the $g$ final compressions, omitting their output isometries. The event that all $u$ specified tests give bad has probability
$$
 \frac{\|(\prod_jD_j^\perp)Dy\|^2}{\|Dy\|^2}
 =\frac{\|(\prod_jD_j^\perp)Dx\|^2}{\|Dy\|^2}
 \le\frac{\|Dx\|^2}{\|Dy\|^2},
$$
where both products are over this subset. The equality holds even with filter-dependent output lines since $D_j^\perp A|00\rangle=0$. Using the ratio bound and then averaging over the isometries gives an upper bound $q^u$, where
$$
 q=K_d^3[1-(1-\lambda)^2]
 =\begin{cases}5875/15552&d=2,\\22627/41472&d=3.\end{cases}
$$
The estimate is conditional on the selection list, averaged over the remaining circuit randomness and the indicated tests. Different subsets may use different reorderings of operations to bound probabilities in this same distribution.


## Converting tests into a dimension bound

Let $C$ count bad outcomes. For $z\ge1$, expand $z^C=\prod_j [1+(z-1)\mathbf 1_{\{j\ \mathrm{bad}\}}]$ over the selected targets. The subset estimate gives $\mathbb E z^C\le(1-q+qz)^k$. Put $f_2=7/16$, $f_3=3/5$. Both satisfy
$$
 q+1/20\le f_d\le (d-1)/d-1/20 .
$$
Thus the probability of $C> f_d k$ is at most $\exp(-k/200)$. The subspace with $C\le f_d k$ has dimension at most $M\exp(-k/200)$: its dimension divided by $M$ is the binomial lower tail with success probability $(d-1)/d$, because a bad slot has dimension $d-1$. Both estimates follow by Markov at $z=f_d(1-w)/(w(1-f_d))$ with $w=q$ for the upper tail and $w=(d-1)/d$ for the binomial lower tail. This gives exponent minus $k$ times the binary relative entropy, at most $-2k(f_d-w)^2$ as in the mean estimate.


With the selection list still fixed, the omitted mass is a nonnegative random variable of mean at most $\exp(-k/200)$. By Markov it is at most $\exp(-k/400)$ except on a fraction at most $\exp(-k/400)$ of circuits. For $k\ge t$ we may weaken all these bounds by replacing $k$ by $t$. Any subspace of rank $j$ captures no more than the sum of the largest $j$ eigenvalues: the diagonal of its projection in the eigenbasis is in $[0,1]$ and sums to $j$. Taking the integer part of the dimension bound and adding the selection failure probability gives [claim B](results.md).

For $0<\alpha<1$, let $p_i$ denote the Schmidt probabilities. Apply concavity on the leading group and on the rest, respectively:
$$
 \sum_i p_i^\alpha\le M^{1-\alpha}
 \left[\exp(-(1-\alpha)t/200)+\exp(-\alpha t/400)\right].
$$
Taking log and dividing by $1-\alpha$ gives an extensive deficit for each fixed such order, since $h/L\to1/8$. Higher orders follow from monotonicity by using order $1/2$: the log power sum is convex by Hölder, vanishes at one, and the entropy is the negative secant slope from one, with the limiting slope at one. The bound does not extend to order zero because of the earlier almost-sure rank result.

