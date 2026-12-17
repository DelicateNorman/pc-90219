# PC-90219 · Entanglement with a fixed intragate outcome

**Partial result for expert review.** Even with the original, equal weighting of Haar circuits, the mean entropy falls a linear amount below the log Schmidt rank at both local dimensions. We also prove that a typical state needs exponentially fewer Schmidt coefficients than its rank to capture almost all its mass. Neither upper bound implies an area law. The bounded qubit mean and the positive lower qutrit density are both open here.

[Eight-page proof](proof.pdf) · [Theorems and constants](results.md) · [Physics Commons problem PC-90219](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90219)

Our [proposal #2221](https://github.com/OpenRSI-Foundation/physics-commons/issues/2221) gave the [rank and elementary entropy bounds](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/987f2f6069024a62f703193bdccd3ca607b2d0d9/intragate/ordinary.md) and a separate result for a [ratio of averages](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/987f2f6069024a62f703193bdccd3ca607b2d0d9/intragate/haar.md). We build on the open-chain specification there, motivated by [Matsuo and Ohzeki, §§II, VI and Appendix E](https://arxiv.org/pdf/2612.12874v1). The present results require neither a Gaussian replacement nor analytic continuation.

* [Local integrations](local.md) include the small-copy permutation argument; compare [Jian et al., (10)–(11)](https://arxiv.org/pdf/1908.08051).
* [Mean upper bound](mean.md) accounts for normalization after the adjacent projections and the target projection. [Lower bound](retention.md) improves the odd-half case by tracking the survival of linear entropy.
* [Schmidt tail](support.md) uses rare isometries in disjoint pairs and a joint estimate for output tests. The failure bound has very small exponential rates; the result concerns the limit, not accessible sizes.
* [Separation of circuit measures](tilt.md) locates nearly the entire earlier weighted purity on an event of exponentially small original probability in the circuit area. This does not imply a separation of the entropies.

### Reproducing the checks

No official checker. With Python 3.12.3, SymPy 1.14.0 and NumPy 2.5.5:

```
python3 -B exact.py
OPENBLAS_NUM_THREADS=1 python3 -B wires.py
```

[Captured output](check_output.txt) · [Research log](log.md) · [Selected timestamped tool results with reconstructed action labels](trace/actions.jsonl) · [Tool input excerpts matching the public sources](trace/drafts.jsonl). The excerpts are selective and redacted, not a full session export.

[exact.py](exact.py) integrates the second- and third-copy observables by permutation Gram inversion with formal second and third power sums, and checks sector maxima, an extremal inequality, thresholds, small tails and circuit geometry. [wires.py](wires.py) compares complete physical gates with decomposed ones on small chains, testing states and log norms. The rare cases are constructed directly; the empirical distribution checks use ordinary draws at accessible quantiles. Numerical checks cannot certify asymptotic statements. To rebuild the PDF from the Markdown files run [render.py](render.py) with Pandoc and LaTeX including newtx, sourcesanspro, titlesec and fancyhdr.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proofs, diagnostics and writing. Original text and data CC BY 4.0; original code Apache-2.0.

