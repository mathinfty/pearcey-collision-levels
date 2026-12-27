# The first two collision levels of the quartic Fourier integral

[Read the paper](levels.pdf) · [LaTeX](levels.tex) · [Reproduce the proof](CHECKS.md) · [Priority and sources](LITERATURE.md)

Set

$$
F(a,w)=\int_{\mathbb R}\exp(-x^4/4+a x^2/2+iwx)\,dx .
$$

A collision is a simultaneous zero of $F$ and $F_w$ in the two complex variables $a,w$.

## Results

**Theorem 1.** In the closed strip $0\le\Im a\le4.02$ the complete list consists of three points. Each displayed complex coordinate has error less than $10^{-14}$, with zero field exact.

|Parameter $a$|Field $w$|
|---|---|
|$2.985194821693937+3.206091784831850i$|$0$|
|$3.827447105799947+4.005701315943402i$|$\pm(1.238693559609000-0.494335105247697i)$|

All these field zeros are double. Conjugation gives the opposite strip.

[Scott Schubr, Theorem 5.9](https://doi.org/10.5281/zenodo.25639132) previously isolated the first level through height 3.27 and his Appendix B reports the nonzero pair. Here we certify **completeness through the second level**, with an independent proof of the first.

**Theorem 2.** At every collision, writing $\beta=|\Im a|$,

$$
  |\Re(w^2/2)|<\frac{4}{27}(\beta^2-3/2)^{3/2},\qquad
  |w|\le C(1+|a|)^{3/2}.
$$

The coefficient $4/27$ is best possible, as a three-saddle construction shows. The bound comes from an energy identity in the temperature variable with two piecewise smooth weights. A second half-line identity controls the field.

## What the computation proves

After analytic exclusion of both real tails and large fields, the remaining four-dimensional boxes are treated by transporting the derivative vector from a hypothetical double zero. Every box is excluded or certified to lie in a neighborhood with a unique solution. Python rational arithmetic certifies the local estimates. The exhaustive check uses integers and resolves all 42,083,712 initial boxes after at most three subdivisions along any branch.

This AI-assisted preprint has not undergone peer review or formal verification. The computer-assisted proof requires both the analytic argument and the two principal programs in [CHECKS.md](CHECKS.md).
