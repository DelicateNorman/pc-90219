# Entropy loss at a fixed-outcome boundary

Partial results for [PC-90219](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90219). Write $d=2$ or $3$ for the local dimension, $n=d^2$. All logarithms are natural. Sample every gate independently, with its **original** probability. No large-dimension or replica assumption is made.

On $L=2m$ sites initially in $|0\rangle^{\otimes L}$ take $2L$ layers of disjoint gates, on odd bonds first and even bonds second, alternating with open ends. Each gate is
$$
 V(I_d\otimes|0\rangle\langle0|)U=WA,
$$
where $A$ retains $d$ rows of a Haar unitary of size $n$ and $W$ retains $d$ columns of another independent one. Thus $A$ is a coisometry and $W$ an isometry. Let $\Psi$ be the unnormalized output and $N=\|\Psi\|^2$. Normalize separately for each circuit. Let $\rho$ be the reduced state of sites $1,\ldots,m$, $H_2=-\log\operatorname{tr}\rho^2$ and $S_d(L)=\mathbb E H_2$. Write $H_1$ for von Neumann entropy.

Put
$$
 r=\lfloor(m-1)/2\rfloor,\qquad b=1+\lfloor m/2\rfloor .
$$
On the left, the final even layer has $r$ full gates on $(2j,2j+1)$, $1\le j\le r$, plus idle site 1 and, if $m$ is even, one site from the central crossing. Each full gate has its output in the image of $W$ and is one $d$-dimensional slot after a local change of basis. The resulting $b$ slots give the earlier bound $H_2\le b\log d$; the [rank argument in #2221](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/987f2f6069024a62f703193bdccd3ca607b2d0d9/intragate/ordinary.md) gives equality of rank with $d^b$ almost surely, not equality of entropies. Only the elementary upper bound on rank is needed here.

## A. Explicit bounds on the requested mean

For both dimensions and every allowed length,
$$
 -\log(1-\ell_{d,L})\ \le\ S_d(L)\ \le\ \mathbb E H_1
 \ \le\ b\log d-c_d r ,
 \qquad c_2=\frac{11}{320},\quad c_3=\frac{1331}{81000}.
$$
For $m$ even or $L=2$, $\ell_{d,L}=1-2d/(n+1)$ as in the earlier lower estimate. For $m$ odd and $L>2$, take
$$
 \ell_{2,L}=125/2916,\qquad \ell_{3,L}=125/1152.
$$
In particular the upper limits of $S_d(L)/L$ are at most $(\log d-c_d)/4$. The deficit from the full log rank is extensive, even at dimension three. See [upper bound](mean.md) and [lower bound](retention.md).

## B. Most of the Schmidt mass fits in exponentially fewer dimensions

Write $M=d^b$ and $h=\lceil r/2\rceil$. Set
$$
 p=12^{-8}\ (d=2)\ \text{or}\ 6^{-36}\ (d=3),\qquad t=ph/2.
$$
For $h\ge1$, except with probability at most $\exp(-ph/8)+\exp(-t/400)$, the largest $\lfloor M \exp(-t/200)\rfloor$ Schmidt probabilities carry total mass at least $1-\exp(-t/400)$. Here a Schmidt probability is a **squared** normalized Schmidt coefficient. In particular for every fixed positive Rényi order, the entropy is below $\log M$ by at least a positive multiple of $L$ with exponentially high probability for sufficiently large $L$. This does not hold for order zero. The constants $p$ are tiny; the probability bound can be vacuous at practical sizes. See [support proof](support.md).


## C. Changing the sampling law is a bulk change

Let $\mathbb P$ be the original circuit law, $\mathbb P_s$ the law with density $N^s/\mathbb E N^s$ for $s\ge1$. Define $J=L\lfloor L/4\rfloor$ and
$$
 \delta_d=\left(\frac{d+1}{n+1}\right)^2-\frac1n,\qquad
 \eta_d=\frac{d^3(n-d)\delta_d}{2n(n^2-1)(\sqrt d+1)^2}.
$$
There is an event $E$ depending only on $N$ with
$$
 \mathbb P(E)\le e^{-\eta_d J/2},\qquad
 \mathbb P_s(E^c)\le e^{-s\eta_d J}.
$$
In particular this applies to $s=2$, the law behind the earlier two-copy ratio. It is a statement about **circuit measures**, not a claim that the induced entropy distributions have different limits. See [sampling proof](tilt.md).

## Open part

The conjecture asks for bounded $S_2(L)$ and positive lower density for $S_3(L)$. These estimates prove neither, nor do they disprove either. The earlier tilted separation cannot simply be transferred by assuming that the normalized weight is near one.

