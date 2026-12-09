"""Exhaustive two-vertex test of the game interfaces in Sections 3 and 6.2."""

from fractions import Fraction as Q
from itertools import product


def dyadic_below(x):
    p = Q(1)
    while p > x:
        p /= 2
    return p


def outcomes(policy, rows, t):
    """Exact normalized discount and cycle mean for each starting vertex."""
    beta = 1 - t
    values, means = [], []
    for start in range(2):
        order, rewards = [], []
        i = start
        while i not in order:
            order.append(i)
            j = policy[i]
            rewards.append(rows[i][j])
            i = j
        lead = order.index(i)
        cycle = rewards[lead:]
        value = t * sum(beta**j * w for j, w in enumerate(cycle)) / (1 - beta**len(cycle))
        for w in reversed(rewards[:lead]):
            value = t*w + beta*value
        values.append(value)
        means.append(Q(sum(cycle), len(cycle)))
    return tuple(values), tuple(means)


def check_arena(rows, owners):
    U = max(1, *(abs(w) for row in rows for w in row.values()))
    t = dyadic_below(Q(1, 64*8*U))
    e = dyadic_below(t/(16*4*U))
    delta = t*e/16
    R = 2/delta
    def edge_scores(i, x):
        return {j: t*Q(w, U) + (1-t)*x[j] for j, w in rows[i].items()}

    policies = list(product(*rows))
    pairs = {p: outcomes(p, rows, t) for p in policies}
    for discounted, _ in pairs.values():
        v = tuple(value/U for value in discounted)
        if all(owners[i](edge_scores(i, v).values()) == v[i] for i in range(2)):
            break
    else:
        raise AssertionError("no discounted fixed point")

    # Check every corner of the entire box of successful prices.
    demand = {(i, h): (h*v[i]-e/2)//delta for i in range(2) for h in (-1, 1)}
    assert all(-R <= a <= R for a in demand.values())
    corners = product(*[(demand[i, 1], -demand[i, -1]) for i in range(2)])
    for corner in corners:
        x = tuple(p*delta for p in corner)
        assert max(abs(x[i] - v[i]) for i in range(2)) < e

    # All four sign patterns are exact ties at maximum surplus, including
    # zero surplus and trial vectors outside the cube.
    for hs in product((-1, 1), repeat=2):
        for level in (Q(0), Q(1, 2), R):
            z = tuple(delta*h*(demand[i, h]-level) for i, h in enumerate(hs))
            clipped = tuple(min(1, max(-1, v_i)) for v_i in z)
            for i, h in enumerate(hs):
                assert demand[i, h] - h*z[i]/delta == level
                assert demand[i, -h] + h*z[i]/delta <= level
                residual = owners[i](edge_scores(i, clipped).values()) - z[i]
                assert h*residual >= 7*delta

    # At each error-box corner, every tied greedy pair must be an equilibrium
    # for the original cycle means, from both vertices and against every
    # unilateral positional deviation.
    for perturbation in product((-e, e), repeat=2):
        x = tuple(min(1, max(-1, v[i]+perturbation[i])) for i in range(2))
        greedy = []
        for i in range(2):
            scores = edge_scores(i, x)
            best = owners[i](scores.values())
            greedy.append([j for j, score in scores.items() if score == best])
        for p in product(*greedy):
            payoff = pairs[p][1]
            for deviator in (min, max):
                for other in policies:
                    if all(p[i] == other[i] or owners[i] is deviator for i in range(2)):
                        alt = pairs[other][1]
                        assert all(deviator(payoff[i], alt[i]) == payoff[i] for i in range(2))


if __name__ == "__main__":
    choices = [{j: x for j, x in enumerate(entries) if x is not None}
               for entries in product((None, -1, 0, 1), repeat=2) if entries != (None, None)]
    count = 0
    for rows in product(choices, repeat=2):
        for owners in product((min, max), repeat=2):
            check_arena(rows, owners)
            count += 1
    assert count == 900
    print(f"{count} arenas, {12*count} tied-sign queries, {4*count} successful-price corners, "
          f"{4*count} strategy-recovery corners.")
