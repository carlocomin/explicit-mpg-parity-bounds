"""Verify the degree-five boundary case in Appendix C, using original bids."""

from bisect import bisect_left
from itertools import accumulate, product
from math import comb


def cumulative(radius, h):
    if h < 0:
        return 0
    h = min(h, 2 * radius)
    return (2*radius + 1)*comb(h + 4, 4) - 4*comb(h + 4, 5)


def direct(radius):
    levels = [0] * (2*radius + 1)
    # Anchor at bid 2 and measure the difference bid 3 minus bid 2.
    # Neither is the pivot. This also exercises a change of reference.
    for bids in product(range(-radius, radius + 1), repeat=5):
        pivot, b1, b2, b3, b4 = bids
        if b2 <= pivot <= b4 <= b1 <= b3:
            levels[b3 - b2] += 1
    return list(accumulate(levels))


def difference(values):
    return [b-a for a, b in zip(values, values[1:])]


def check():
    checked_targets = 0
    for radius in (1, 2, 3, 5):
        counts = direct(radius)
        assert counts[-1] == comb(2*radius + 5, 5)
        for h in range(-2*radius-1, 2*radius+3):
            brute = 0 if h < 0 else counts[min(h, 2*radius)]
            assert cumulative(radius, h) == brute
            # For the reflected cell the weak inequality includes the atom at -h.
            reflected = counts[-1] - cumulative(radius, -h-1)
            lo = max(0, -h)
            expected = counts[-1] - (counts[min(lo-1, 2*radius)] if lo else 0)
            assert reflected == expected
        for target in range(1, counts[-1]+1):
            direct_quantile = bisect_left(counts, target)
            derived_quantile = bisect_left(range(2*radius+1), target,
                                            key=lambda h: cumulative(radius, h))
            assert direct_quantile == derived_quantile
            checked_targets += 1
        if 2*radius >= 5:
            diff = counts
            for _ in range(5):
                diff = difference(diff)
            assert set(diff) == {-4}
            assert all(x == 0 for x in difference(diff))
    print(f"Four radii, all weak cutoffs and {checked_targets} inverse-count targets passed.")


if __name__ == "__main__":
    check()
