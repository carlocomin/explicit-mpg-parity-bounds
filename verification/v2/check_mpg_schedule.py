"""Recompute the one-search MPG costs in Section 6 from the HM certificates.

Run python check_mpg_schedule.py PATH/TO/certificates/transport in a checkout
of https://github.com/TlatoaniHJ/linear-programming-bounds at commit
b6f6c24dd3f952138e9f69201a2da9f3c676c293. This check reads only
adaptive_rows, envelopes/rows and lp_schedule.
"""

import argparse
from bisect import bisect_right
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import accumulate, pairwise
from math import ceil, floor
from pathlib import Path


@dataclass(frozen=True)
class Run:
    arity: int
    branch: F
    decay: F
    boost: F


def unit_log_bounds(x):
    """Enclose ln(x) for 1 <= x <= 2 by summing the odd-power series."""
    assert 1 <= x <= 2
    t = F(x - 1, x + 1)
    square = t * t
    power = t
    lower = F(0)
    terms = 24
    for j in range(terms):
        lower += 2 * power / (2 * j + 1)
        power *= square
    # Bound the remaining positive terms by a geometric series.
    tail = 2 * power / ((2 * terms + 1) * (1 - square))
    return lower, lower + tail


LOG_TWO = unit_log_bounds(F(2))


@cache
def log_bounds(x):
    """Write a positive rational as 2**k times a number in [1, 2)."""
    assert x > 0
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if x < F(2) ** k:
        k -= 1
    lower, upper = unit_log_bounds(x / (F(2) ** k))
    shifts = (k * LOG_TWO[0], k * LOG_TWO[1])
    return lower + min(shifts), upper + max(shifts)


def load_runs(folder, log=log_bounds):
    rows = {}
    for name in ("adaptive_rows", "envelopes/rows"):
        for line in (folder / name).read_text().splitlines():
            fields = line.split()
            if name == "adaptive_rows":
                index = int(fields.pop(0))
            else:
                index = 10000 + int(fields[0])
            q, probes = int(fields[0]), F(fields[2])
            B, cutoff, rho = map(F, fields[4:7])
            Z = 1 + (B - 1) * cutoff
            lower = log(B)[0] / 2 - log(Z)[1]
            upper = log(B)[1] / 2 - log(Z)[0]
            assert 0 < lower <= upper
            grid = 10**6
            rows[index] = Run(q, F(ceil(grid * log(probes)[1] / lower), grid),
                              F(floor(grid * log(1 / rho)[0] / upper), grid),
                              F(floor(grid * log(B / Z)[0] / upper), grid))
    schedule = [line.split() for line in (folder / "lp_schedule").read_text().splitlines()]
    return [(rows[int(index)], F(int(length), 10**11)) for index, length in schedule]


def interpolate(x, knots, values):
    if x == knots[-1]:
        return values[-1]
    i = bisect_right(knots, x) - 1
    ratio = (x - knots[i]) / (knots[i + 1] - knots[i])
    return values[i] + ratio * (values[i + 1] - values[i])


def check(schedule):
    assert len(schedule) == 83 and all(length > 0 for _, length in schedule)
    assert all(a.arity >= b.arity for (a, _), (b, _) in pairwise(schedule))
    shares = list(accumulate((length for _, length in schedule), initial=F(0)))
    branches = list(accumulate((row.branch * length for row, length in schedule), initial=F(0)))
    assert shares[-1] > 1
    maxima = {"compression": F(40), "labels": branches[-1] + 6}
    relative_only = absolute_only = flow_only = F(0)
    peak = None
    for j, (current, _) in enumerate(schedule):
        v = current.arity
        left, right = shares[j:j + 2]
        ends = {left, right}
        histories = []
        for absolute in (False, True):
            budget = 4 + (v + 1 if absolute else 0)
            slopes = [row.decay + row.boost * (row.arity + (1 if absolute else -v))
                      for row, _ in schedule[:j + 1]]
            assert all(slope > 0 for slope in slopes)
            decay = list(accumulate((slope * length for slope, (_, length)
                                     in zip(slopes, schedule)), initial=F(0)))
            for boundary in decay[:-1]:
                target = boundary + budget
                if decay[-2] < target < decay[-1]:
                    ends.add(left + (target - decay[-2]) / slopes[-1])
            histories.append((decay, budget))

        def costs_at(x):
            X = interpolate(x, shares, branches)
            history = []
            for decay, budget in histories:
                y = decay[-2] + (decay[-1] - decay[-2]) * (x - left) / (right - left)
                past_branch = interpolate(max(F(0), y - budget), decay, branches[:j + 2])
                history.append(X - past_branch + max(F(0), budget - y))
            return X, history[0], history[1]

        # Between these endpoints the two histories are affine. Their minimum
        # can attain its maximum at an interior crossing.
        for a, b in pairwise(sorted(ends)):
            _, h, k = costs_at(a)
            _, u, w = costs_at(b)
            if (h - k) * (u - w) < 0:
                ends.add(a + (b - a) * (h - k) / ((h - k) - (u - w)))
        for x in ends:
            X, relative, absolute = costs_at(x)
            base, slope = X + v + 5, v - 1 + F(1, 10000)
            history = base + slope * min(relative, absolute)
            if history > maxima.get("history", F(0)):
                peak = (j + 1, v, x, X, relative, absolute, left, right)
            relative_only = max(relative_only, base + slope * relative)
            absolute_only = max(absolute_only, base + slope * absolute)
            flow_only = max(flow_only, X + 4 + 2*v + 4)
            costs = {"history": history,
                     "thresholds": X + v + 9,
                     "optimizer": X + 4 + min(2 * v + 4, max(v + 7, 13))}
            for name, value in costs.items():
                maxima[name] = max(maxima.get(name, F(0)), value)
    for name, value in maxima.items():
        print(f"{name:12s} {float(value):.12f}")
    assert max(maxima.values()) < F("58.70")
    run, arity, share, X, relative, absolute, left, right = peak
    assert (run, arity) == (39, 4) and left < share < right and relative == absolute
    assert F("58.69949322") < maxima["history"] < F("58.69949323")
    assert F("66.81798") < relative_only < F("66.81799")
    assert F("85.78615") < absolute_only < F("85.78616")
    assert flow_only < F("56.51513")
    print(f"Peak in run {run}, arity {arity}, share {float(share):.12f}, "
          f"X={float(X):.12f}, common history exponent {float(relative):.12f}")
    print(f"Relative bound alone: {float(relative_only):.12f}; "
          f"atom bound alone: {float(absolute_only):.12f}")
    print(f"Flow optimizer throughout: {float(flow_only):.12f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificates", type=Path)
    check(load_runs(parser.parse_args().certificates))
