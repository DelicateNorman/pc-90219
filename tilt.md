# Norm weighting selects rare circuits

Write $G=L(L-1)$ for the number of gates. Normalize after each compression and let $Z$ be the current squared norm increment (success probability). The intervening isometries do not change norms. Thus $N$ is the product of all $Z$'s. At every step given the input, $\mathbb E(dZ)=1$ by [local integration](local.md). In particular $\mathbb E N=d^{-G}$ and $N/\mathbb E N$ is the product of the $dZ$'s.

## A positive density of fluctuating steps

In each odd-even pair of layers do all odd compressions first, withholding their output isometries. Process first the even gates $(2j,2j+1)$ with $1\le j\le m-1$ odd, revealing their two input isometries just in time. These pairs of isometries are disjoint. Once all such steps are done, reveal the remaining odd isometries and finish the even layer. This orders disjoint factors on the unnormalized vector; intermediate renormalizations just telescope. There are $\lfloor m/2\rfloor$ special steps per pair of layers and $J=L\lfloor L/4\rfloor$ in all.

Condition on the past just **before** the two fresh isometries at a special step. Their input slots may already have been affected by earlier compressions on an entangled state. Nonetheless, by the two-wire estimate the resulting marginal $\sigma$ at the even gate satisfies $\mathbb E\operatorname{tr}\sigma^2\ge1/n+\delta_d$. The conditional mean of $dZ$ given this marginal is one. By the variance formula,
$$
 \mathbb E[(dZ-1)^2\mid\mathrm{past}]
 \ge \frac{d^3(n-d)}{n(n^2-1)}\delta_d
 =\begin{cases}11/375&d=2,\\11/1000&d=3.\end{cases}
$$

For $0\le x\le d$,
$$
 1+(x-1)/2-\sqrt x=\frac{(x-1)^2}{2(1+\sqrt x)^2}
 \ge \frac{(x-1)^2}{2(1+\sqrt d)^2}.
$$
Hence $\mathbb E[\sqrt{dZ}\mid\mathrm{past}]\le1-\eta_d$ at a special step and at most one otherwise. Iterating conditionally gives
$$
 Y=N/\mathbb E N,\qquad
 \mathbb E\sqrt Y\le(1-\eta_d)^J\le\exp(-\eta_d J).
$$

## A separating event

Set $E=\{Y\ge\exp(-\eta_d J)\}$. Markov applied to $\sqrt Y$ proves the first estimate of [claim C](results.md). On $E^c$ the density $Y^s/\mathbb E Y^s$ is at most $\exp(-s\eta_d J)$ by Jensen for $s\ge1$, proving the second.

For example in the [two-copy ratio of #2221](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/987f2f6069024a62f703193bdccd3ca607b2d0d9/intragate/haar.md), the contribution of $E^c$ to the norm-squared-weighted average purity (weight $N^2$) is at most $\exp(-2\eta_d J)$. Even as a fraction of that average it is at most $d^b\exp(-2\eta_d J)$, since purity is at least $d^{-b}$. In contrast, the contribution of $E$ to the requested mean entropy is at most $b(\log d)\exp(-\eta_d J/2)$. This quantifies the obstacle to a direct change of measure without additional information on entropy conditional on norm.

