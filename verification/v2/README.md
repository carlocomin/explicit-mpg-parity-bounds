# Checking the v2 bounds

Theorem 2 gives the self-contained MPG bound of $O(m+n^{175})$. Appendix A proves that the compressed reward length is $O(n^4)$. Substituting this in the sampled-market cost gives exponent $21+4p_*$, where $p_*=\log(23401)/\log(100/77)$. The strict comparison $100^{77}>23401^2\cdot 77^{77}$ implies $21+4p_*<175$. The corresponding exact-market exponent is $27+4p_*<181$.

Corollary 3 uses the correctness and implementation results of Hajiaghayi and Mittal. Section 6.2 establishes the game-specific hypotheses and derives the arithmetic-operation costs. For an MPG the hidden demand stays fixed throughout the search. There is one recovery attempt, containing all prescribed root trials. The per-visit history, threshold, and optimizer costs are the ones in their Section 11.4. The number of visits loses the factor charged there for repeated LP recovery attempts. The original-game label and reward-compression costs are added separately. [Hajiaghayi–Mittal, version 1](https://hexagonmath.org/2612.00833v1)

## Reproducing the numerical bounds

Use Python 3.10 or later. Both programs below read three data files from the pinned revision. Set `CERTIFICATES` to the directory containing `adaptive_rows`, `envelopes/rows`, and `lp_schedule`. To verify the authors' local parameters, schedules, and grouped bound as well, run their `check.py`, `envelopes/check.py`, and `suffix.py` as documented in the upstream checkout. The ten upstream code and data files used in the audit matched the Git blob hashes at that revision. [Pinned upstream certificates](https://github.com/TlatoaniHJ/linear-programming-bounds/tree/b6f6c24dd3f952138e9f69201a2da9f3c676c293/certificates/transport)

```text
python check_mpg_schedule.py CERTIFICATES
python check_mpg_intervals.py CERTIFICATES
```

The first program checks the breakpoints and crossings of the two history estimates with rational arithmetic. It bounds each logarithm by a rational partial sum and a geometric bound on the tail. The table shows its largest exponents for one MPG search, rounded to six decimal places for display.

| Cost | Exponent |
|---|---:|
| Reward compression | 40 |
| Bellman labels | 50.515126 |
| Thresholds | 55.515126 |
| Price optimization | 56.515126 |
| History updates | 58.699493 |

The second program reads only the parameter data. It encloses logarithms with directed bounds and checks the whole run by interval subdivision. Within a run write $X(s)$ for cumulative branching. Each history has the form $X(s)$ minus a nondecreasing past-branch term plus a nonincreasing unused-budget term. Its increase from $a$ to $s$ is at most $X(s)-X(a)$. The same holds for the minimum of the two histories. Thus on $[a,b]$ the history-update exponent is at most its value at $a$ plus $(v+10^{-4})(X(b)-X(a))$, where $v$ is the arity. This covers crossings without locating them. In 475 intervals covering all 83 runs the largest interval upper bound, rounded upward, was 58.699862209. This implies the strict inequality needed to absorb the logarithmic factors at 58.70.

For parity games the shared-root fixed-point bound charges external work of order $L'(n+L')^{39.967}$. The evaluation count carries exponent 34.29 and the internal cost per evaluation is $O((n+L')^2)$, so evaluations fit within that bound. With $L'=O((d+1)\log(n+1))$ this gives $O(m+n^{40}(d+1))$.

### Why the two history bounds can be used together

Fix one hidden Bellman demand throughout the search. For a fixed birth level and pivot slot, its true relative guesses are uniquely determined. An ordered tuple of $v$ signed slots with a specified pivot identity therefore ranges over at most $(2n)^{v+1}$ atoms at that level. In Hajiaghayi and Mittal's absolute bound (D), this factor counts atoms once at the destination. It does not recur at each edge. In the relative bound (C), the ancestor and descendant slot masses are compared on the same tuple. At a state transition $i\to j$ the boost is $\beta G^{j-i}$. Within one run the state factors telescope along each path. The endpoint factor is bounded uniformly because the number of states is fixed. A pivot birth can split a run into two such stretches. This argument also covers repeated slots. Appendix C of their preprint provides the pointwise domination needed for the five additional parameter rows. Choosing the smaller cap on each atom is valid because both dominate the same nonnegative transfer.

The epoch argument needs one reference across repetitions. For a row whose reference depends on the probes already seen, Appendix C uses the capped nominal reference at run entry. If its mass is at most $U_0$ and each log return is at least $-\bar L$, replacing the smaller reference on a failed trial loses at most $U_0\bar L$. On any trial the common reference scores at least $-U_0\bar L$. Their inequality (C.2), $c_i>2U_0\bar L+\kappa$, leaves a positive gap even when only half the trials fail.

The root clock still charges all root trials. If their number is $T$, the depth is $D$, and a class has public mass bound $U$, Lemma 11.2 sets its epoch length to $\min(T,\max(1,\lceil TDU\rceil))$. When the epoch length is below $T$, the number of extra epochs is at most $T/\lceil TDU\rceil$ for $U>0$. Multiplying by the class's true reference mass $w\le U$ gives at most $1/D$. The first epoch is charged to $w$, and a zero-mass class contributes nothing. Summing over the $O(D)$ classes leaves the stated $O(B_0)$ score charge. The first ancestor that discards a class is included when counting its surviving local events. One extra ordinary level multiplies their number by at most a fixed branching factor. These are costs within the game's single search. The distinct factor for repeated LP recovery attempts is absent.

The breakpoint checker reports where the two bounds are both needed. In **run 39** (arity four), at cumulative share approximately $0.519476010385$, both history exponents equal $10.996648635423$ to the shown precision. Their equality at the crossing is checked exactly. The accumulated branching exponent is $16.708447651854$. Thus $X+9+(3+10^{-4})H$ gives $58.699493222986$ at an interior point of the run. Recomputing the same cost estimate with only (C) gives a maximum above $66.81$, and using only (D) gives one above $85.78$. These are upper-bound calculations for the fixed schedule.

The optimizer choice provides a separate check. Use the integral flow implementation from Section 11.4 at every level. With $K=\widetilde O(n^{v+1})$ finite experts, there are $O(nK)$ augmentations and $O(n(K+n))$ work per augmentation up to logarithmic factors. A simple augmenting path has $O(n)$ arcs because deleting the slot vertices, outside vertex and terminals leaves isolated expert copies. The per-visit exponent is at most $2v+4$. The largest $X+4+(2v+4)$ over the entire schedule is below $56.51513$. Thus the $58.70$ conclusion can also be obtained using this one optimizer throughout. The shared-root correctness and retained-history implementation results remain necessary for the stated derivation. [Hajiaghayi–Mittal, §§7.2, 11.3–11.5 and Appendix C](https://hexagonmath.org/pdf/2612.00833v1)

## Exact finite checks of the game reduction and compression

```text
python check_bellman_transfer.py
python check_compression.py
```

The Bellman check enumerates all 900 two-vertex arenas with nonempty outgoing sets, rewards in $\{-1,0,1\}$, and both possible owners at each vertex. It checks all four patterns of maximizing ties, including zero surplus and queries outside the cube, for 10,800 queries in total. It checks the accuracy of all 3,600 successful-price corners and greedy strategies at all 3,600 corners of the allowed error boxes against all unilateral positional deviations.

The compression check uses SymPy 1.14 for exact LLL and rational linear algebra. It constructs 31 compressed vectors and exhausts their integer test balls, checking 77,479 signs, including 2,382 exact ties on nonzero tests. The examples exercise nonintegral dual digits, rank drops greater than one, and projection onto the complement of a nonempty terminal space. A separate local test forces the zero-denominator branch. Appendix A gives the general rank and construction-cost proofs.

### Half-integral prices and ties

Run `python check_price_rounding.py` to check the common-shift rounding of Appendix B on a finite market. The check visits the floor breakpoints and the intervening intervals, verifies that every initial maximizer survives, and integrates the objective using the exact interval lengths. A separate check on half-integral proposals evaluates each expert again after the quarter-step in every feedback direction. This tests the use of the smallest gain at ties, including ties with abstention. The proofs in Section 4 and Appendix B cover arbitrary dimension and market weights.

### A cumulative count attaining degree five

The sampled-market bound uses six integer evaluations on each polynomial interval of Appendix C. A pivot group has five original bids in $[-R,R]$. Take the cell $b_2\le b_{\rm pivot}\le b_4\le b_1\le b_3$ and the projection $t=b_3-b_2$. With $K=2R+1$, fixing $t$ leaves $K-t$ choices for $b_2$ and $\binom{t+3}{3}$ weakly ordered triples between the endpoints. For $0\le h\le2R$ the exact cumulative count is

$$
\sum_{t=0}^{h}(K-t)\binom{t+3}{3}
=K\binom{h+4}{4}-4\binom{h+4}{5}.
$$

The identity follows from $t\binom{t+3}{3}=4\binom{t+3}{4}$ and summation of binomial coefficients. Its fifth forward difference is $-4$, so degree five is attained. Below the support the count is zero, and above it the count is constant. [The pivot-cell check](check_pivot_cell.py) enumerates the original bids for four radii and compares all cutoffs around the support, their reflected weak inequalities, and all 3,612 positive integer quantile targets with the formula. The general upper degree bound still comes from eliminating four coordinates in Appendix C.

The numerical checks certify the exponent arithmetic for the displayed cost formulas. The finite examples test the game and lattice interfaces. The correctness of the 83-run search, history truncation, and its sequential data structure remains an external mathematical dependency of Corollary 3.
