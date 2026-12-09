"""Verify the MPG schedule by enclosing whole share intervals (Section 6.2).

Usage: python check_mpg_intervals.py PATH/TO/certificates/transport
Inputs: the three data files from Hajiaghayi--Mittal, repository commit
b6f6c24dd3f952138e9f69201a2da9f3c676c293. No code from that checkout runs.
"""

import argparse
from bisect import bisect_right
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import accumulate, pairwise
from math import ceil, floor
from pathlib import Path


def ln_bounds(value):
    """Enclose the rational input and both correctly rounded logarithms."""
    with localcontext() as ctx:
        ctx.prec = 70
        x = Decimal(value.numerator) / Decimal(value.denominator)
        lo = x.next_minus().ln().next_minus()
        hi = x.next_plus().ln().next_plus()
        return Q(lo), Q(hi)


def read_schedule(folder):
    rows = {}
    grid = 10**6
    for filename in ("adaptive_rows", "envelopes/rows"):
        for line in (folder / filename).read_text().splitlines():
            fields = line.split()
            label = int(fields.pop(0)) if filename == "adaptive_rows" else 10000 + int(fields[0])
            v, r = int(fields[0]), Q(fields[2])
            B, d, rho = map(Q, fields[4:7])
            Z = 1 + (B - 1) * d
            B_lo, B_hi = ln_bounds(B)
            Z_lo, Z_hi = ln_bounds(Z)
            A_lo, A_hi = B_lo / 2 - Z_hi, B_hi / 2 - Z_lo
            assert 0 < A_lo <= A_hi and 0 < rho < 1 and B > Z > 1
            branch = Q(ceil(grid * ln_bounds(r)[1] / A_lo), grid)
            decay = Q(floor(grid * (-ln_bounds(rho)[1]) / A_hi), grid)
            boost = Q(floor(grid * (B_lo - Z_hi) / A_hi), grid)
            rows[label] = (v, branch, decay, boost)
    schedule = []
    for line in (folder / "lp_schedule").read_text().splitlines():
        label, share = map(int, line.split())
        schedule.append((*rows[label], Q(share, 10**11)))
    assert len(schedule) == 83 and all(row[-1] > 0 for row in schedule)
    assert all(7 >= x[0] >= y[0] >= 2 for x, y in pairwise(schedule))
    return schedule


def prefix(increments):
    return list(accumulate(increments, initial=Q(0)))


def certify(schedule):
    target = Q("58.6999")
    shares = prefix(row[-1] for row in schedule)
    branch = prefix(row[1] * row[-1] for row in schedule)
    assert shares[-1] > 1 and branch[-1] + 6 < target and 40 < target
    intervals = 0
    largest_upper = Q(0)
    for j, (v, rate, _, _, _) in enumerate(schedule):
        x_max = branch[j + 1]
        assert x_max + v + 9 < target
        assert x_max + 4 + min(2*v + 4, max(v + 7, 13)) < target
        budgets = []
        for absolute in (False, True):
            densities = [a + g * (q + 1 if absolute else q - v)
                         for q, _, a, g, _ in schedule[:j + 1]]
            assert min(densities) > 0
            totals = prefix(slope * row[-1] for slope, row in zip(densities, schedule))
            budgets.append((4 + (v + 1 if absolute else 0), densities, totals))

        def left_cost(s):
            X = branch[j] + rate * (s - shares[j])
            bounds = []
            for budget, densities, totals in budgets:
                used = totals[j] + densities[j] * (s - shares[j])
                if used <= budget:
                    bounds.append(X + budget - used)
                else:
                    boundary = used - budget
                    i = bisect_right(totals, boundary) - 1
                    past = branch[i] + schedule[i][1] * (boundary - totals[i]) / densities[i]
                    bounds.append(X - past)
            return X + v + 5 + (v - 1 + Q(1, 10000)) * min(bounds)

        pending = [(shares[j], shares[j + 1])]
        while pending:
            left, right = pending.pop()
            cost = left_cost(left)
            assert cost < target and left_cost(right) < target
            # In either history, both the subtracted past branch and the
            # consumed decay are nondecreasing. H(s) <= H(left) + X(s)-X(left).
            upper = cost + (v + Q(1, 10000)) * rate * (right - left)
            if upper < target:
                largest_upper = max(largest_upper, upper)
                intervals += 1
            else:
                middle = (left + right) / 2
                pending.extend(((left, middle), (middle, right)))
    print(f"{intervals} intervals cover all 83 runs. Every history exponent is < {target}.")
    print(f"Largest interval upper bound, rounded up to 9 places: "
          f"{ceil(largest_upper * 10**9) / 10**9:.9f}")
    assert 100**77 > 23401**2 * 77**77
    assert Q("29.67") + 4 * Q("27.88") == Q("141.19")
    assert Q("34.29") + 2 < Q("39.967") < 40


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificates", type=Path)
    certify(read_schedule(parser.parse_args().certificates))
