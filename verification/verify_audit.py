"""Reproduce the exact arithmetic checks for the OA26 operation audit."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, floor
from random import Random


def check_parameters():
    boost, cutoff, pivot = F(31, 8), F(91, 500), F(173, 1000)
    learning, share = F(21, 1000), F(1, 2**18)
    epsilon, sigma, reserve, branch = F(9, 8000), F(11, 25000), 32, 239001
    normalization = 1+(boost-1)*cutoff
    tilt = boost/normalization
    mass = 1+F(reserve, reserve-1)
    compare = tilt**4/(cutoff-pivot)
    mean_gain = 1-2*(1-pivot)**4
    margins = (
        learning*mean_gain-learning**2/(2*(1-learning))-epsilon,
        1/(cutoff-pivot)-reserve*tilt,
        sigma*branch/compare-learning/(1-learning)-epsilon,
        branch*(epsilon/2-mass*share/(1-share)-sigma)-mass*19*F(7, 10),
    )
    assert all(x > 0 for x in margins)
    assert boost/normalization**2 > 1
    assert (boost/normalization**2)**483 > branch**20
    p = F(483, 10)
    assert (7+5*p+6*6, 7+5*p+6) == (F(569, 2), F(509, 2))
    assert (5+5*p+5*6, 5+5*p+5) == (F(553, 2), F(503, 2))
    assert (7+4*p+6*6, 7+4*p+6) == (F(1181, 5), F(1031, 5))
    assert (7+4*p+5*6, 7+4*p+5) == (F(1151, 5), F(1026, 5))
    print("retuned search parameters and explicit exponent calculations checked exactly")


def multiplicities(radius):
    domain = range(-radius, radius+1)
    result = Counter()
    for pivot in domain:
        for bids in product(domain, repeat=4):
            result[tuple(bid-pivot for bid in bids)] += 1
    return result


def check_multiplicity():
    checked = 0
    for radius in range(1, 5):
        explicit = multiplicities(radius)
        grid = range(-2*radius, 2*radius+1)
        for point in product(grid, repeat=4):
            spread = max((0, *point))-min((0, *point))
            assert explicit[point] == max(0, 2*radius+1-spread)
            checked += 1
        assert sum(explicit.values()) == (2*radius+1)**5
    print(f"{checked:,} relative bid vectors checked by counting pivot guesses")


def _round_positions(point, u):
    return [F(floor(x+u)-floor(-x+u), 2) for x in point]


def check_half_rounding():
    rng = Random(7004)
    for _ in range(600):
        point = [F(rng.randrange(-40, 41), rng.randrange(1, 13)) for _ in range(7)]
        cuts = sorted({F(0), F(1), *(x % 1 for x in point), *(-x % 1 for x in point)})
        average = [F(0)]*len(point)
        for lo, hi in zip(cuts, cuts[1:]):
            rounded = _round_positions(point, (lo+hi)/2)
            for i, x in enumerate(point):
                assert F(floor(2*x), 2) <= rounded[i] <= F(ceil(2*x), 2)
                average[i] += (hi-lo)*rounded[i]
                for j, y in enumerate(point):
                    for h, s in product((-1, 1), repeat=2):
                        difference = h*x-s*y
                        assert floor(difference) <= h*rounded[i]-s*rounded[j] <= ceil(difference)
        assert average == point
    print("600 rational price vectors checked for half-lattice rounding")


def check_step_gain():
    rng = Random(90178)
    for _ in range(2000):
        utility = [F(0)]+[F(rng.randrange(-12, 13), 2) for _ in range(4)]
        payoff = [0]+[rng.choice((-1, 1)) for _ in range(4)]
        peak = max(utility)
        gain = min(g for g, u in zip(payoff, utility) if u == peak)
        assert max(u-F(g, 4) for u, g in zip(utility, payoff)) == peak-F(gain, 4)
    print("2,000 half-integral finite-step gain identities, including tied options")


directions = tuple(combinations(range(5), 2))


def winning_option(point, shift):
    return max(range(5), key=lambda i: (point[i]+shift[i], -i))


def difference(point, direction):
    i, j = direction
    return point[i]-point[j]


def signature(point, history):
    return tuple((value > 0)-(value < 0)
                 for shift in history for direction in directions
                 for value in (difference(point, direction)+difference(shift, direction),))


def exact_query(points, shift):
    moments, counts = [F(0)]*5, [F(0)]*5
    for point, mass in points:
        chosen = winning_option(point, shift)
        moments[chosen] += mass*point[chosen]
        counts[chosen] += mass
    return sum(moments)+sum(c*y for c, y in zip(counts, shift)), counts


def corrected_query(cells, shift):
    """Direct-scan model of the static index query, with exact touch correction."""
    moments, counts = F(0), [F(0)]*5
    touched = 0
    for points in cells:
        representative = points[0][0]
        chosen = winning_option(representative, shift)
        mass = sum(w for _, w in points)
        moment = sum(w*point[chosen] for point, w in points)
        counts[chosen] += mass
        moments += moment
        if any(min(difference(x, d) for x, _ in points) <= -difference(shift, d)
               <= max(difference(x, d) for x, _ in points) for d in directions):
            counts[chosen] -= mass
            moments -= moment
            objective, exact_counts = exact_query(points, shift)
            moments += objective-sum(c*y for c, y in zip(exact_counts, shift))
            counts = [a+b for a, b in zip(counts, exact_counts)]
            touched += 1
    return moments+sum(c*y for c, y in zip(counts, shift)), counts, touched


def check_range_correction():
    rng = Random(4398)
    queried, corrected, total_cells = 0, 0, 0
    relative = multiplicities(2)
    zero = {point: 1 for point in product(range(-2, 3), repeat=4)}
    for group in range(48):
        source = relative if group % 2 else zero
        history = [[F(0)]+[F(rng.randrange(-20, 21), 2) for _ in range(4)]
                   for _ in range(rng.randrange(2, 9))]
        partition = defaultdict(list)
        for point, multiplicity in source.items():
            point = (0, *point)
            partition[signature(point, history)].append((point, multiplicity))
        cells = []
        for points in partition.values():
            wealth = F(rng.randrange(1, 40), rng.randrange(1, 10))
            cells.append([(x, wealth*count) for x, count in points])
        weighted = [entry for cell in cells for entry in cell]
        for trial in range(4):
            shift = rng.choice(history) if trial == 0 else [
                F(0), *[F(rng.randrange(-18, 19), rng.randrange(1, 6)) for _ in range(4)]]
            got, slope, touches = corrected_query(cells, shift)
            assert (got, slope) == exact_query(weighted, shift)
            other = [F(0)]+[F(rng.randrange(-8, 9), 3) for _ in range(4)]
            cut_value = got+sum(c*(b-a) for c, a, b in zip(slope, shift, other))
            assert cut_value <= exact_query(weighted, other)[0]
            queried += 1
            corrected += touches
            total_cells += len(cells)

    tied = [[((0, 0, 0, 0, 0), F(1)), ((0, 1, 0, 0, 0), F(1))]]
    shift = [F(0), F(0), F(-7), F(-7), F(-7)]
    assert corrected_query(tied, shift) == (F(1), [1, 1, 0, 0, 0], 1)
    assert 0 < corrected < total_cells
    print(f"{queried} exact market corrections and subgradients, "
          f"{corrected:,} touched cells among {total_cells:,} cell-query pairs")


def policy_table(actions, choices, discount):
    successors = [actions[i][action][0] for i, action in enumerate(choices)]
    rewards = [actions[i][action][1] for i, action in enumerate(choices)]
    means, discounted = [], []
    for start in range(len(actions)):
        seen, path = {}, []
        vertex = start
        while vertex not in seen:
            seen[vertex] = len(path)
            path.append(rewards[vertex])
            vertex = successors[vertex]
        split = seen[vertex]
        cycle = path[split:]
        means.append(sum(cycle) / len(cycle))
        prefix = sum(reward * discount**j for j, reward in enumerate(path[:split]))
        period = sum(reward * discount**j for j, reward in enumerate(cycle))
        discounted.append((1 - discount) *
                          (prefix + discount**split * period / (1 - discount**len(cycle))))
    return means, discounted


def check_game_reduction():
    rng = Random(87)
    for _ in range(120):
        size = rng.randrange(1, 6)
        owner = [rng.randrange(2) for _ in range(size)]
        raw = [[(rng.randrange(size), rng.randrange(-8, 9))
                for _ in range(rng.randrange(1, 3))] for _ in range(size)]
        bound = max(1, *(abs(reward) for row in raw for _, reward in row))
        actions = [[(target, F(reward, bound)) for target, reward in row] for row in raw]
        time = F(1, 64 * size**3 * bound)
        error = time / (16 * size**2 * bound)
        discount = 1 - time
        policies = [list(product(*(range(len(row)) if owner[i] == player else (None,)
                                   for i, row in enumerate(actions)))) for player in range(2)]
        table = [[policy_table(actions, [a if a is not None else b for a, b in zip(left, right)],
                               discount) for right in policies[1]] for left in policies[0]]
        exact = [max(min(pair[0][i] for pair in row) for row in table) for i in range(size)]
        fixed = [max(min(pair[1][i] for pair in row) for row in table) for i in range(size)]
        approximate = [x + rng.choice((-error, error)) for x in fixed]
        candidates = [[time * reward + discount * approximate[target] for target, reward in row]
                      for row in actions]
        for i, row in enumerate(actions):
            scores = [time * reward + discount * fixed[target] for target, reward in row]
            assert fixed[i] == (max(scores) if owner[i] == 0 else min(scores))
        selected = [(max if owner[i] == 0 else min)(range(len(row)), key=row.__getitem__)
                    for i, row in enumerate(candidates)]
        left, right = [policies[player].index(tuple(selected[i] if owner[i] == player else None
                                                    for i in range(size))) for player in range(2)]
        assert [min(pair[0][i] for pair in table[left]) for i in range(size)] == exact
        assert [max(row[right][0][i] for row in table) for i in range(size)] == exact
    print("120 small games checked for exact policy recovery from approximate discounted values")


if __name__ == "__main__":
    check_parameters()
    check_multiplicity()
    check_half_rounding()
    check_step_gain()
    check_range_correction()
    check_game_reduction()
