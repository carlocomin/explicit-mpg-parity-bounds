"""Compare the quantile tree and recursive wealth updates with explicit experts."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random

from verify_audit import difference, directions


IDENTITY = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
ZERO = ((0, 0, 0, 0, 0),) * 3


def multiply(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, col))
                       for col in zip(*right)) for row in left)


def moments(points):
    return len(points), *(sum(p[i] for p in points) for i in range(1, 5))


def add(*matrices):
    return tuple(tuple(sum(values) for values in zip(*rows)) for rows in zip(*matrices))


def gains(shift, payoff, i):
    preferred = lambda j: (payoff[j], j)
    bounds = []
    for j in range(5):
        if i == j:
            continue
        # A half-integer boundary represents the test on integer projections.
        threshold = shift[j] - shift[i]
        cutoff = -(-threshold // 1) if preferred(i) < preferred(j) else threshold // 1 + 1
        bounds.append((i, j, cutoff - F(1, 2)))
    return bounds


class Node:
    def __init__(self, records, parent=None):
        self.pending = IDENTITY
        self.parent = parent
        self.children = []
        self.record = None
        self.extrema = []
        for i in range(5):
            self.extrema.append([])
            for j in range(5):
                values = [point[i] - point[j] for _, point, _, _ in records]
                self.extrema[i].append((min(values), max(values)))
        if len(records) == 1:
            self.record, _, self.base, self.wealth = records[0]
            self.aggregate = self.wealth_moments()
            return
        # Use more quantiles at small sizes to exercise internal nodes in this check.
        q = min(len(records), 5)
        stride = (len(records) + q - 1) // q
        cuts = []
        for direction in directions:
            projections = sorted(difference(point, direction) for _, point, _, _ in records)
            cuts.append(sorted(set(projections[stride - 1:len(records) - 1:stride])))
        groups = defaultdict(list)
        for record in records:
            point = record[1]
            key = tuple((value > cut) - (value < cut)
                        for direction, levels in zip(directions, cuts)
                        for cut in levels for value in (difference(point, direction),))
            groups[key].append(record)
        assert len(groups) > 1
        self.children = [Node(group, self) for group in groups.values()]
        self.pull()

    def wealth_moments(self):
        return tuple(tuple(w * x for x in self.base) for w in self.wealth)

    def apply(self, matrix):
        self.aggregate = multiply(matrix, self.aggregate)
        if self.children:
            self.pending = multiply(matrix, self.pending)
        else:
            self.wealth = tuple(row[0] for row in multiply(matrix, tuple((w,) for w in self.wealth)))

    def push(self):
        if self.pending != IDENTITY:
            for child in self.children:
                child.apply(self.pending)
            self.pending = IDENTITY

    def pull(self):
        self.aggregate = add(*(child.aggregate for child in self.children))

    def range_operation(self, bounds, matrix=None):
        if any(self.extrema[i][j][1] < t for i, j, t in bounds):
            return ZERO
        if all(self.extrema[i][j][0] > t for i, j, t in bounds):
            if matrix is not None:
                self.apply(matrix)
            return self.aggregate
        assert self.children
        self.push()
        answer = add(*(child.range_operation(bounds, matrix) for child in self.children))
        if matrix is not None:
            self.pull()
        return answer

    def leaves(self):
        self.push()
        if not self.children:
            yield self
        for child in self.children:
            yield from child.leaves()


class Forest:
    def __init__(self):
        self.buckets = {}
        self.handles = {}
        self.rebuilds = 0

    def insert(self, key, points, wealth):
        records = [(key, points[0], moments(points), wealth)]
        level = 0
        while level in self.buckets:
            self.rebuilds += 1
            for leaf in self.buckets.pop(level).leaves():
                if leaf.record in self.handles:
                    old_points = self.handles[leaf.record][1]
                    records.append((leaf.record, old_points[0], leaf.base, leaf.wealth))
            level += 1
        node = Node(records)
        self.buckets[level] = node
        for leaf in node.leaves():
            old_points = points if leaf.record == key else self.handles[leaf.record][1]
            self.handles[leaf.record] = (leaf, old_points)

    def take(self, key):
        leaf, points = self.handles.pop(key)
        path = [leaf]
        while path[-1].parent:
            path.append(path[-1].parent)
        for node in reversed(path):
            node.push()
        old_wealth = leaf.wealth
        leaf.wealth = (0, 0, 0)
        leaf.aggregate = ZERO
        for node in path[1:]:
            node.pull()
        return points, old_wealth

    def operate(self, bounds=(), matrix=None):
        return add(*(bucket.range_operation(bounds, matrix) for bucket in self.buckets.values()))


def linear_maps(depth, share, multiplier):
    split = [list(row) for row in IDENTITY]
    split[depth][depth] = 1 - share
    split[depth + 1][depth], split[depth + 1][depth + 1] = share, 0
    gain = [list(row) for row in IDENTITY]
    gain[depth][depth] = multiplier
    join = [list(row) for row in IDENTITY]
    join[depth][depth + 1], join[depth + 1][depth + 1] = 1, 0
    return split, gain, join


def check_market():
    rng = Random(10732)
    share, eta = F(1, 8), F(1, 17)
    points = [(0, *point) for point in product(range(-1, 2), repeat=4)]
    forest = Forest()
    forest.insert(0, points, (1, 0, 0))
    flat = {point: [1, 0, 0] for point in points}
    serial, regions = 1, 0

    def assert_moments():
        want = add(*(tuple(tuple(w * x for x in (1, *point[1:])) for w in wealth)
                     for point, wealth in flat.items()))
        assert forest.operate() == want

    def probe(depth):
        nonlocal serial, regions
        shift = (F(0), *(F(rng.randrange(-4, 5), 2) for _ in range(4)))
        for key, (_, cell) in list(forest.handles.items()):
            parts = defaultdict(list)
            for point in cell:
                comparisons = [difference(point, d) + difference(shift, d) for d in directions]
                parts[tuple((v > 0) - (v < 0) for v in comparisons)].append(point)
            if len(parts) > 1:
                _, wealth = forest.take(key)
                for part in parts.values():
                    forest.insert(serial, part, wealth)
                    serial += 1
        assert_moments()
        split, _, join = linear_maps(depth, share, 1)
        forest.operate(matrix=split)
        for wealth in flat.values():
            saved = wealth[depth]
            wealth[depth], wealth[depth + 1] = (1 - share) * saved, share * saved
        if depth == 0:
            for _ in range(3):
                probe(1)
        payoff = (0, *(rng.choice((-1, 1)) for _ in range(4)))
        for i in range(5):
            bounds = gains(shift, payoff, i)
            chosen = [p for p in points if all(p[a] - p[b] > t for a, b, t in bounds)]
            for point in points:
                expected = max(range(5), key=lambda j: (point[j] + shift[j], -payoff[j], -j))
                assert (point in chosen) == (expected == i)
            tally = add(ZERO, *(tuple(tuple(w * x for x in (1, *p[1:])) for w in flat[p])
                                for p in chosen))
            assert forest.operate(bounds) == tally
            _, change, _ = linear_maps(depth, share, 1 + eta * payoff[i])
            forest.operate(bounds, change)
            for point in chosen:
                flat[point][depth] *= 1 + eta * payoff[i]
            regions += 1
        forest.operate(matrix=join)
        for wealth in flat.values():
            wealth[depth] += wealth[depth + 1]
            wealth[depth + 1] = 0
        assert_moments()
        assert all(all(w == 0 for w in wealth[depth + 1:]) for wealth in flat.values())

    for _ in range(14):
        probe(0)
    assert forest.rebuilds > 10
    print(f"{regions} exact regional queries and updates checked with {forest.rebuilds} bucket merges")


if __name__ == "__main__":
    check_market()
