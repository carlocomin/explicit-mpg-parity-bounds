# Explicit Strongly Polynomial Bounds for Mean-Payoff and Parity Games

This repository accompanies Carlo Comin's paper [Explicit Strongly Polynomial Bounds for Mean-Payoff and Parity Games](https://arxiv.org/abs/2612.09645v1). The paper gives deterministic strongly polynomial algorithms for computing exact values and optimal positional strategies in mean-payoff games and winning regions and positional winning strategies in parity games.

The [manuscript PDF](paper/ExplicitMPGPGBounds.pdf) and [LaTeX source](paper/main.tex) include a clarification after arXiv v1 about the proofs' use of classical results and their independence from the linear programming theorem.

## Verification

The Python scripts use only the standard library. Run these commands from the repository root with Python 3.9 or later.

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
