# Local integration tools

Use the [circuit notation](results.md) and put $Q=A^\dagger A$, a uniformly rotated rank-$d$ projection in dimension $n=d^2$. The following formulas concern a fresh Haar draw independent of the input, which may be mixed and may have an arbitrary reference system. They are **not** rules for updating a normalized averaged state.

## One projection

For a unit vector $v$, $\langle v,Qv\rangle$ has the beta distribution with parameters $d,n-d$: represent a uniform complex vector by normalized independent complex Gaussians and sum the first $d$ squared moduli. Thus the $k$-th moments for $k=1,2,3$ are $(d)_k/(n)_k$ in rising factorials, and the inverse moment is $(n-1)/(d-1)=d+1$. For a density matrix $\sigma$, put $Z=\operatorname{tr}Q\sigma$. By its spectral decomposition and convexity,
$$
 \mathbb E Z=1/d,\quad
 \mathbb E Z^2\le\frac{d(d+1)}{n(n+1)},\quad
 \mathbb E Z^{-1}\le d+1 .
$$
The inverse bound in particular ensures positivity almost surely. For $g$ fresh filters on disjoint pairs the joint squared norm on any unit state has mean $d^{-g}$, second moment at most $[d(d+1)/(n(n+1))]^g$ and inverse moment at most $(d+1)^g$. Reveal one at a time and normalize, then multiply the conditional bounds. This does not require independent success probabilities. The same estimates apply in causal order. A normalization at an intermediate stage used below can be done off a null set: the full output is nonzero almost surely and any intermediate zero in a legal reordering would force a final zero.

## Two and three copies

Let $T_k=\mathbb E Q^{\otimes k}$. For $k=2$, on the symmetric and antisymmetric sectors the eigenvalues are
$$
 b_\pm=\frac{d(d\pm1)}{n(n\pm1)} .
$$
For $k=3$, on the totally symmetric, totally antisymmetric and remaining sectors they are respectively
$$
 u=\frac{d(d+1)(d+2)}{n(n+1)(n+2)},\qquad
 v=\frac{d(d-1)(d-2)}{n(n-1)(n-2)},\qquad
 h=\frac{d(d^2-1)}{n(n^2-1)} .
$$
Indeed a Haar conjugation average on $k$ copies is the Hilbert–Schmidt projection onto the permutation span (compare [Jian et al., (10)–(11)](https://arxiv.org/pdf/1908.08051)). To see the commutant assertion for the small orders here, commuting with every unitary tensor power implies commuting with all invertible complex tensor powers: differentiate one-parameter subgroups, take complex linear combinations and exponentiate; use polar decomposition. The diagonal unitaries force the image of $e_1\otimes\cdots\otimes e_k$ to be a combination of permutations of those factors. Transport to arbitrary independent $k$-tuples by an invertible map and then to all tuples by density ($n\ge k$). The averaging statement follows by invariance and self-adjointness. For $T_k$ the coefficients can be taken constant on permutation conjugacy classes. In the three-copy case the three class sums are spanned by identity and the full symmetrizer and antisymmetrizer. Taking traces on each sector gives ratios of dimensions at $d$ and $n$ (the remaining dimension at $x$ is $2x(x^2-1)/3$), proving the formulas.

Writing $T_2$ as a linear combination of identity and swap gives
$$
 \operatorname{Var}(Z)
 =\frac{d(n-d)}{n(n^2-1)}
 \left(\operatorname{tr}\sigma^2-\frac1n\right).
$$


## Two fresh output isometries

Let two independent $W$'s act on registers $1,2$ with joint normalized state $\omega$ on $\mathbb C^d\otimes\mathbb C^d$. Take one wire from each output and denote their joint state by $\sigma$. Twirling the swap on one output wire under the full unitary gives $d(I+\mathrm{Swap})/(n+1)$ on the two copies of the input pair before restriction: its traces with identity and swap are both $d^3$. Restricting the two inputs to the isometry domain leaves the same expression with the $d$-dimensional swap. Thus
$$
 \mathbb E\operatorname{tr}\sigma^2=
 \frac{d^2}{(n+1)^2}\big(1+\operatorname{tr}\omega_1^2+
 \operatorname{tr}\omega_2^2+\operatorname{tr}\omega^2\big)
 \ge\left(\frac{d+1}{n+1}\right)^2.
$$
Here $\omega_i$ are the two reduced inputs. We used the purity identity obtained by putting a swap on the tested registers in a two-copy trace; summing the two matched matrix indices gives that identity directly. This bound holds even if $\omega$ is entangled with exterior registers, meaning it is the reduced state of a larger system.

