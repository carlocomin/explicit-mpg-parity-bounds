# Explicit Strongly Polynomial Bounds for Mean-Payoff and Parity Games

This repository accompanies Carlo Comin's paper on deterministic strongly polynomial algorithms for computing exact values and optimal positional strategies in integer-reward mean-payoff games, and winning regions and positional winning strategies in parity games. [arXiv record](https://arxiv.org/abs/2612.09645)

## Version 2

- [Manuscript PDF](paper/ExplicitMPGPGBounds.pdf)
- [LaTeX source](paper/main.tex)
- [arXiv source archive](paper/arxiv_pub_v2.tar.gz)

Let $n$ be the number of vertices, $m$ the number of edges, and $d$ the number of distinct priorities.

| Result | Mean-payoff games | Parity games |
| --- | --- | --- |
| Theorem 2, sampled market | $O(m+n^{175})$ | $O(m+n^{159}(d+1)^4)$ |
| Corollary 3, using Hajiaghayi and Mittal's searches | $O(m+n^{58.70})$ | $O(m+n^{40}(d+1))$ |

These bounds count arithmetic operations, comparisons, and operations on stored indices. Theorems 1 and 2 give self-contained proofs up to classical results on positional determinacy, lattice reduction, and the ellipsoid method. Corollary 3 applies the search algorithms and parameter bounds of Hajiaghayi and Mittal. [Hajiaghayi and Mittal, version 1](https://hexagonmath.org/2612.00833v1)

The first version remains available on [arXiv](https://arxiv.org/abs/2612.09645v1). The corresponding earlier repository artifacts are available at [the preceding commit](https://github.com/carlocomin/explicit-mpg-parity-bounds/tree/f4fc497b9c7bede09b0752639814a3617cf9ee96).

## Verification

The [v2 verification guide](verification/v2/README.md) gives commands for checking the schedule exponents, the game reduction, reward compression, half-integral price rounding, and cumulative counts. It also links to the pinned upstream certificates for Corollary 3.

### Version 1 checks

The v1 verification scripts use only the standard library. Run these commands from the repository root with Python 3.9 or later.

```sh
python verification/verify_pivots.py
python verification/verify_audit.py
python verification/verify_dynamic_market.py
python verification/verify_sampled_markets.py
python verification/independent_market_check.py 1 1
```

| Script | Checks |
| --- | --- |
| `verify_pivots.py` | Exact parameter inequalities, exponent comparisons, and heavy-pivot profiles with ties and split mass |
| `verify_audit.py` | Bid multiplicities, half-integral price rounding, gain identities, market queries, and strategy recovery on small games |
| `verify_dynamic_market.py` | Regional queries and updates, pending linear maps, and binary-counter bucket rebuilds |
| `verify_sampled_markets.py` | Gain-error budget, quantile interpolation, and sampling with tied utilities |
| `independent_market_check.py` | A separate market-index implementation checked against explicit enumeration under nested updates |

These are component implementations and verification scripts. The paper describes the full game-solving algorithms and proves their operation bounds.

## Building the paper

Use a TeX installation with pdfLaTeX, BibTeX, and the packages listed in `paper/main.tex`. Run the following from the `paper/` directory.

```sh
pdflatex -halt-on-error main.tex
bibtex main
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

On Windows, `paper/build.ps1` runs the same build and writes to `paper/build/`.
