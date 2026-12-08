"""Independent finite checks for constant feedback error and projected quantiles."""

from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import prod
from random import Random

from verify_pivots import BRANCH, ETA, MASS, SHARE, SIGMA, check_certificate


def verify_error_budget():
    rho, xi, levels = F(1, 2**20), F(1, 2**24), 2**26
    increment = (1-SHARE)*ETA*rho + SHARE/10
    assert 4*xi + F(20, levels) < rho
    assert BRANCH*increment < F(1, 11)
    assert MASS*increment < SIGMA/2
    base = 5 + 4*F(77, 2)
    assert (base + 4*6, base + 4, base - 2) == (183, 163, 157)
    check_certificate()


def integer_quantile(count, buckets, target):
    below, above = [], []
    for marks in buckets:
        j = bisect_left(marks, target, key=count)
        if j:
            below.append(marks[j-1])
        if j < len(marks):
            above.append(marks[j])
    lo, hi = max(below), min(above)
    knots = list(range(lo, min(lo+6, hi)))
    values = [count(x) for x in knots]

    def interpolated(x):
        return sum(y*prod(F(x-b, a-b) for b in knots if b != a)
                   for a, y in zip(knots, values))

    return lo + bisect_left(range(lo, hi), target, key=interpolated)


def verify_quantiles():
    # Ordered four-tuples, with a different reference slot and an affine pivot
    # multiplicity. On each record's interior the cumulative has degree five.
    histogram = defaultdict(int)
    marks = []
    for shift, width, wealth in [(-18, 19, 3), (-3, 21, 7), (15, 13, 2)]:
        for a, b, c, d in combinations_with_replacement(range(width+1), 4):
            coordinates = (b, a, 0, c, d+shift)
            actual = tuple(v-coordinates[0] for v in coordinates)
            h = actual[4]-actual[2]
            histogram[h] += wealth*(width+1-d)
        marks.append([shift, shift+width+1])
    # A zone with competing bounds max(0,z-a) <= y <= min(u,z).
    # The binding constraints switch inside the support. Enumerate the actual
    # lattice points rather than using the implied polynomial to build counts.
    caps, offsets, span = (12, 14, 16), (13, 15, 11), 30
    for z in range(span+1):
        ranges = [range(max(0, z-a), min(u, z)+1) for u, a in zip(caps, offsets)]
        for _ in product(*ranges):
            histogram[z] += 2*(2*span+1-z)
    switches = {0, span+1}
    for upper, offset in zip(caps, offsets):
        switches.update((upper+1, offset+1, upper+offset+1))
    marks.append(sorted(switches))
    left, right = min(histogram)-1, max(histogram)
    buckets = [[left, right], *marks, [-9, 0, 7, 23]]
    count = lambda x: sum(w for h, w in histogram.items() if h <= x)
    for h in range(left+1, right+1):
        for target in (count(h), count(h-1)+1, count(h)-F(1, 2)):
            assert integer_quantile(count, buckets, target) == h


def winner_gain(point, shifts, feedback):
    utilities = [a+b for a, b in zip(point, shifts)]
    top = max(utilities)
    return min(g for g, value in zip(feedback, utilities) if value == top)


def verify_gain_grids():
    rng = Random(863778)
    points = [(0, *p) for p in product(range(-2, 3), repeat=4)]
    weights = {p: rng.randint(1, 8)*(5-(max(p)-min(p))) for p in points}
    total = sum(weights.values())
    directions = [(i, j) for i in range(5) for j in range(i)]
    differences_seen = False
    for levels in (2, 4):
        marks = []
        for i, j in directions:
            histogram = defaultdict(int)
            for p, w in weights.items():
                histogram[p[i]-p[j]] += w
            cuts = [min(h for h in histogram if
                        levels*sum(w for x, w in histogram.items() if x <= h) >= k*total)
                    for k in range(1, levels)]
            marks.append(sorted(set(cuts)))
        faces = defaultdict(list)
        for p in points:
            key = tuple((p[i]-p[j] > h)-(p[i]-p[j] < h)
                        for (i, j), cuts in zip(directions, marks) for h in cuts)
            faces[key].append(p)
        for _ in range(18):
            shifts = [F(0)] + [F(rng.randrange(-6, 7), 2) for _ in range(4)]
            feedback = [0] + [rng.choice((-1, 1)) for _ in range(4)]
            error = 0
            for (i, j), cuts in zip(directions, marks):
                threshold = shifts[j]-shifts[i]
                if threshold not in cuts:
                    low = max((x for x in cuts if x < threshold), default=-100)
                    high = min((x for x in cuts if x > threshold), default=100)
                    slab = sum(w for p, w in weights.items() if low < p[i]-p[j] < high)
                    assert levels*slab <= total
            for face in faces.values():
                selected = winner_gain(face[0], shifts, feedback)
                error += sum(weights[p]*(winner_gain(p, shifts, feedback)-selected) for p in face)
            differences_seen |= error != 0
            assert levels*abs(error) <= 20*total
    assert differences_seen


if __name__ == "__main__":
    verify_error_budget()
    verify_quantiles()
    verify_gain_grids()
    print("Exact feedback budgets, projected quantile interpolation, and tied gain grids passed.")
