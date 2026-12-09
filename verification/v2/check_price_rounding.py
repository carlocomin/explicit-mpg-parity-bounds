"""Verify the common shift and quarter-step gain rule on a finite market."""

from fractions import Fraction as Q
from itertools import product
from math import floor


# Each bid specifies (coordinate, sign, integer amount). Experts have a
# weight and a common threshold. The last expert repeats a signed slot.
MARKET = [
    (3, Q(0), [(0, 1, 1), (1, -1, 0), (0, -1, -1), (1, 1, -1)]),
    (2, Q(1, 2), [(0, 1, 0), (0, -1, 0), (1, 1, 0), (1, -1, 0)]),
    (5, Q(-1, 2), [(1, 1, 0), (0, -1, 0), (1, 1, -1), (0, 1, 0)]),
]


def utilities(price, threshold, bids):
    return [Q(0)] + [amount - threshold - sign * price[i] for i, sign, amount in bids]


def winners(values):
    best = max(values)
    return {i for i, value in enumerate(values) if value == best}


def shifted(price, shift):
    return tuple(Q(floor(x + shift) - floor(-x + shift), 2) for x in price)


def check_common_shift():
    coordinates = sorted({Q(j, 4) for j in range(-4, 5)} | {Q(j, 3) for j in (-2, -1, 1, 2)})
    new_ties = 0
    prices = list(product(coordinates, repeat=2))
    for price in prices:
        # A floor changes when either x + shift or -x + shift is integral.
        cuts = sorted({Q(0), Q(1)} | {sign * x % 1 for x in price for sign in (-1, 1)})
        original = [utilities(price, threshold, bids) for _, threshold, bids in MARKET]
        objective = sum(weight * max(v) for (weight, _, _), v in zip(MARKET, original))
        mean_objective = 0
        interval_values = []
        for left, right in zip(cuts, cuts[1:]):
            for shift in (left, (left + right) / 2):
                rounded = shifted(price, shift)
                assert all((2 * y).denominator == 1 and abs(x - y) <= Q(1, 2)
                           for x, y in zip(price, rounded))
                value = 0
                for (weight, threshold, bids), before in zip(MARKET, original):
                    after = utilities(rounded, threshold, bids)
                    initial_winners = winners(before)
                    final_winners = winners(after)
                    assert initial_winners <= final_winners
                    new_ties += int(initial_winners != final_winners)
                    value += weight * max(after)
                if shift > left:
                    interval_values.append(value)
                    mean_objective += (right - left) * value
        assert mean_objective == objective
        assert min(interval_values) <= objective
    assert new_ties > 0
    return len(prices)


def check_quarter_step():
    checks = 0
    saw_opposing_gains = saw_abstention_tie = False
    for price in product([Q(j, 2) for j in range(-3, 4)], repeat=2):
        for feedback in product((-1, 1), repeat=2):
            stepped = tuple(x + Q(v, 4) for x, v in zip(price, feedback))
            for _, threshold, bids in MARKET:
                before = utilities(price, threshold, bids)
                gains = [0] + [sign * feedback[i] for i, sign, _ in bids]
                best_options = winners(before)
                tied_gains = {gains[i] for i in best_options}
                after = utilities(stepped, threshold, bids)
                assert max(after) == max(before) - Q(min(tied_gains), 4)
                saw_opposing_gains |= {-1, 1} <= tied_gains
                saw_abstention_tie |= 0 in best_options and len(best_options) > 1
                checks += 1
    assert saw_opposing_gains and saw_abstention_tie
    return checks


if __name__ == "__main__":
    print(f"{check_common_shift()} trial prices and {check_quarter_step()} "
          "expert/feedback updates passed in exact arithmetic.")
