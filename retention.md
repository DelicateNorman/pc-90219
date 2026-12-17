# A lower bound after two final filters

This refines the [last-crossing argument of #2221](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/987f2f6069024a62f703193bdccd3ca607b2d0d9/intragate/ordinary.md). Keep the output isometry of the last crossing until all remaining operations disjoint from it are done. Only if $m$ is odd and $L>2$ must we save two gates until after that isometry, one in each half of the chain. If $L=2$ the final layer is empty. Since these reorderings are independent of gate values, the held draws are fresh.

Just before the crossing isometry normalize the state. Just after it the average left purity is at most $2d/(n+1)$: twirl the swap on the left output wire as in [local integration](local.md), tensoring the swap on the rest of the left bank. This gives $d/(n+1)$ times the sum of the purities of the remaining left bank alone and of that bank together with the input slot to the crossing isometry. Both are at most one.

## A single saved gate

Take any normalized pure state $\psi$ before such a gate. Let $F$ be the swap of the left bank on two copies, $P_\pm$ the symmetric and antisymmetric projections for the two copies of the **filtered pair as a whole**, and $Q$ the effect of this gate. All three operators $F,P_\pm,Q^{\otimes2}$ commute (the pair is entirely in one bank), with identities on unused factors understood. Set
$$
 x_\pm=\langle\psi^{\otimes2},(I-F)P_\pm\psi^{\otimes2}\rangle,\qquad
 X_\pm=\langle\psi^{\otimes2},(I-F)P_\pm Q^{\otimes2}\psi^{\otimes2}\rangle .
$$
All are nonnegative. The sum of $x_\pm$ is one minus the initial left purity. With $Z$ the success probability, the sum of $X_\pm$ is $Z^2$ times one minus the final normalized left purity, by moving the gate through the swap. Its output isometry is immaterial.

By the [copy eigenvalues](local.md), $\mathbb E X_\pm=b_\pm x_\pm$. Also
$$
 \mathbb E[X_+ Z]\le u x_+,\qquad \mathbb E[X_- Z]\le h x_- ,
$$
where $h$ here is the mixed-sector eigenvalue in the three-copy formula. Indeed the extra $Z$ inserts $Q$ on a third copy. The averaged operator $T_3$ commutes with $P_\pm$ and $F$ on the first two copies (the latter acts as a pair transposition or identity on the affected factors). Restricted to the plus sector it has norm at most $u$; in the minus sector the totally symmetric component vanishes so the norm is at most $h$, since $v\le h\le u$. Multiplication by $(I-F)P_\pm$ preserves the corresponding order and the unused third copy has unit norm.

Applying Jensen to $z^{-2}$ separately with weights $X_\pm$ as in the [upper estimate](mean.md), ignoring zero terms, gives
$$
 \mathbb E\frac{X_++X_-}{Z^2}\ge\gamma_d(x_++x_-),\qquad
 \gamma_d=\min\{b_+(b_+/u)^2,\ b_-(b_-/h)^2\}.
$$
The ratios are $(n+2)/(d+2)$ and $(n+1)/(d+1)$ respectively, giving $\gamma_2=25/54$ and $\gamma_3=25/48$.

## Finish

When two gates are saved, condition at each step with the newly normalized state. The expected final purity deficit is at least $(1-2d/(n+1))\gamma_d^2$; without saved gates drop the factor $\gamma_d^2$. Jensen for minus log proves the [lower estimate](results.md). This controls a mean; individual draws can reduce the deficit much further.

