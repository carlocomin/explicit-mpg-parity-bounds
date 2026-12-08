"""Independent stress test of the dynamic market index (markets.tex Sec. 5.1-5.4).

Differences from verify_dynamic_market.py:
  * cells are stored ONLY as consolidated integer bounds in the ten directions;
    extrema and representatives come from shortest paths (Floyd-Warshall) on
    the difference constraints, cross-checked against enumeration;
  * zero-threshold and pivot groups, pivot multiplicity M(x), pivot offsets
    taken from the price history along the current path, inactivity above the
    pivot depth;
  * three nested recursion levels (D+1 = 4 wealth components);
  * the quantile-tree per-node lemma (straddling children lie in one open slab
    and hold at most b points) is asserted at every mixed node;
  * exact trial queries (value + subgradient) at half-integral and generic
    rational prices, with the "unreported => strict constant sign" lemma asserted;
  * binary-counter capacity accounting asserted.
"""

import sys
from bisect import bisect_left
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from random import Random

DIRS = tuple(combinations(range(5), 2))          # (a,b): projection x_a - x_b, x_0 = 0
DIDX = {d: k for k, d in enumerate(DIRS)}
INF = 10 ** 9
CHI, ETA = F(1, 8), F(13, 200)                   # any constant-denominator rationals
DMAX = 3                                         # leaves at depth 3; components 0..3
D1 = DMAX + 1
ZERO_ROW5 = (F(0),) * 5


def proj(x, k):
    a, b = DIRS[k]
    return x[a] - x[b]


# ---------------------------------------------------------------- linear algebra
def ident():
    return [[F(int(i == j)) for j in range(D1)] for i in range(D1)]


def mm(A, B):
    return [[sum((A[i][t] * B[t][j] for t in range(len(B))), F(0))
             for j in range(len(B[0]))] for i in range(len(A))]


def mv(A, v):
    return [sum((A[i][t] * v[t] for t in range(len(v))), F(0)) for i in range(len(A))]


def outer(w, base):
    return [[wi * bj for bj in base] for wi in w]


def madd(A, B):
    return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def zero_agg():
    return [list(ZERO_ROW5) for _ in range(D1)]


def split_map(l):
    M = ident()
    M[l][l] = 1 - CHI
    M[l + 1][l], M[l + 1][l + 1] = CHI, F(0)
    return M


def join_map(l):
    M = ident()
    M[l][l + 1], M[l + 1][l + 1] = F(1), F(0)
    return M


def gain_map(l, g):
    M = ident()
    M[l][l] = 1 + ETA * g
    return M


# ---------------------------------------------------------------- difference constraints
def tighten(lo, hi):
    """Exact integer extrema and an integer representative, or None if empty."""
    dist = [[0 if u == v else INF for v in range(5)] for u in range(5)]
    for k, (a, b) in enumerate(DIRS):
        dist[b][a] = min(dist[b][a], hi[k])       # x_a <= x_b + hi
        dist[a][b] = min(dist[a][b], -lo[k])      # x_b <= x_a - lo
    for m in range(5):
        for u in range(5):
            for v in range(5):
                if dist[u][m] + dist[m][v] < dist[u][v]:
                    dist[u][v] = dist[u][m] + dist[m][v]
    if any(dist[u][u] < 0 for u in range(5)):
        return None
    new_lo = [-dist[a][b] for (a, b) in DIRS]
    new_hi = [dist[b][a] for (a, b) in DIRS]
    rep = tuple(dist[0][v] for v in range(5))
    assert rep[0] == 0
    return new_lo, new_hi, rep


def inside(x, lo, hi):
    return all(lo[k] <= proj(x, k) <= hi[k] for k in range(10))


# ---------------------------------------------------------------- records and tree
class Rec:
    __slots__ = ("lo", "hi", "rep", "base", "wealth", "alive", "leaf", "pts", "uid")


class Node:
    __slots__ = ("children", "parent", "agg", "pend", "ext", "levels", "b", "q", "rec", "npts")


STATS = {"mixed_nodes": 0, "max_straddle_frac": F(0), "max_straddlers_over_q3": F(0),
         "builds": 0, "reports_max": 0, "trial_queries": 0, "regional_ops": 0,
         "max_depth": 0}


def part_id(v, L):
    pos = bisect_left(L, v)
    return 2 * pos + 1 if pos < len(L) and L[pos] == v else 2 * pos


def build(recs, parent=None, depth=0):
    node = Node()
    node.parent, node.pend, node.npts = parent, None, len(recs)
    node.ext = [(min(proj(r.rep, k) for r in recs), max(proj(r.rep, k) for r in recs))
                for k in range(10)]
    STATS["max_depth"] = max(STATS["max_depth"], depth)
    if len(recs) == 1:
        node.children, node.rec = None, recs[0]
        recs[0].leaf = node
        node.agg = outer(recs[0].wealth, recs[0].base)
        return node
    h = len(recs)
    q = max(2, isqrt(isqrt(h)))
    b = -(-h // q)
    levels = []
    for k in range(10):
        vals = sorted(proj(r.rep, k) for r in recs)
        levels.append(sorted({vals[m * b - 1] for m in range(1, (h - 1) // b + 1)}))
        # slab lemma at build time: every open slab has at most b points
        L = levels[-1]
        for s in range(len(L) + 1):
            lo_l = L[s - 1] if s > 0 else -INF
            hi_l = L[s] if s < len(L) else INF
            assert sum(1 for v in vals if lo_l < v < hi_l) <= b
    groups = {}
    for r in recs:
        groups.setdefault(tuple(part_id(proj(r.rep, k), L) for k, L in enumerate(levels)),
                          []).append(r)
    assert len(groups) > 1, "no progress"
    for key, g in groups.items():
        coord_eq = all(key[DIDX[(0, i)]] % 2 == 1 for i in range(1, 5))
        assert len(g) == 1 if coord_eq else len(g) <= b
    node.levels, node.b, node.q, node.rec = levels, b, q, None
    node.children = [build(g, node, depth + 1) for g in groups.values()]
    agg = zero_agg()
    for c in node.children:
        agg = madd(agg, c.agg)
    node.agg = agg
    return node


def apply(node, M):
    node.agg = mm(M, node.agg)
    if node.children is None:
        node.rec.wealth = mv(M, node.rec.wealth)
    else:
        node.pend = M if node.pend is None else mm(M, node.pend)


def push(node):
    if node.pend is not None:
        for c in node.children:
            apply(c, node.pend)
        node.pend = None


def pull(node):
    agg = zero_agg()
    for c in node.children:
        agg = madd(agg, c.agg)
    node.agg = agg


def path_to(rec):
    path = [rec.leaf]
    while path[-1].parent is not None:
        path.append(path[-1].parent)
    return path


def lookup(rec):
    for n in reversed(path_to(rec)[1:]):
        push(n)
    return list(rec.wealth)


def delete(rec):
    path = path_to(rec)
    for n in reversed(path[1:]):
        push(n)
    w = list(rec.wealth)
    rec.wealth = [F(0)] * D1
    rec.leaf.agg = zero_agg()
    for n in path[1:]:
        pull(n)
    rec.alive = False
    return w


def collect_live(node, out):
    if node.children is None:
        if node.rec.alive:
            out.append(node.rec)
        return
    push(node)
    for c in node.children:
        collect_live(c, out)


def excluded(ext, bounds):
    return any((s > 0 and ext[k][1] < t) or (s < 0 and ext[k][0] > t) for k, t, s in bounds)


def included(ext, bounds):
    return all((s > 0 and ext[k][0] > t) or (s < 0 and ext[k][1] < t) for k, t, s in bounds)


def traverse(node, bounds, M):
    """bounds: (k, t, s) with t half-integer; s=+1 means proj > t, s=-1 means proj < t."""
    if excluded(node.ext, bounds):
        return None
    if included(node.ext, bounds):
        if M is not None:
            apply(node, M)
        return node.agg
    assert node.children is not None, "a single integer point cannot straddle a half-integer"
    push(node)
    STATS["mixed_nodes"] += 1
    # per-node lemma: straddling children of one boundary lie in the open slab containing it
    for k, t, _ in bounds:
        L = node.levels[k]
        pos = bisect_left(L, t)
        assert pos == len(L) or L[pos] != t
        lo_l = L[pos - 1] if pos > 0 else -INF
        hi_l = L[pos] if pos < len(L) else INF
        stradd = [c for c in node.children if c.ext[k][0] < t < c.ext[k][1]]
        for c in stradd:
            assert lo_l < c.ext[k][0] and c.ext[k][1] < hi_l
        tot = sum(c.npts for c in stradd)
        assert tot <= node.b
        STATS["max_straddle_frac"] = max(STATS["max_straddle_frac"], F(tot, node.b))
        STATS["max_straddlers_over_q3"] = max(STATS["max_straddlers_over_q3"],
                                              F(len(stradd), node.q ** 3))
    res = zero_agg()
    for c in node.children:
        r = traverse(c, bounds, M)
        if r is not None:
            res = madd(res, r)
    if M is not None:
        pull(node)
    return res


class Forest:
    def __init__(self):
        self.buckets, self.built, self.inserted = {}, 0, 0

    def insert(self, rec):
        self.inserted += 1
        recs, level = [rec], 0
        while level in self.buckets:
            collect_live(self.buckets.pop(level), recs)
            level += 1
        self.built += 2 ** level
        STATS["builds"] += 1
        self.buckets[level] = build(recs)

    def uniform(self, M):
        for root in self.buckets.values():
            apply(root, M)

    def region(self, bounds, M=None):
        res = zero_agg()
        for root in self.buckets.values():
            r = traverse(root, bounds, M)
            if r is not None:
                res = madd(res, r)
        return res

    def total(self):
        res = zero_agg()
        for root in self.buckets.values():
            res = madd(res, root.agg)
        return res


# ---------------------------------------------------------------- groups
class Group:
    def __init__(self, kind, R, slots, pivot=None, pdepth=None):
        self.kind, self.R, self.slots, self.pivot, self.pdepth = kind, R, slots, pivot, pdepth
        grid = range(-2 * R, 2 * R + 1)
        self.mult = {}
        for t in product(grid, repeat=4):
            x = (0, *t)
            if kind == "zero":
                m = 1 if all(-R <= v <= R for v in t) else 0
            else:
                m = max(0, 2 * R + 1 - (max(x) - min(x)))
            if m:
                self.mult[x] = m
        self.brute = {x: [F(1)] + [F(0)] * DMAX for x in self.mult}
        lo, hi = [], []
        for (a, b) in DIRS:
            if kind == "zero" and a == 0:
                lo.append(-R); hi.append(R)
            else:
                lo.append(-2 * R); hi.append(2 * R)
        t = tighten(lo, hi)
        root = self.make_rec(*t, pts=[x for x in self.mult if inside(x, t[0], t[1])],
                             wealth=[F(1)] + [F(0)] * DMAX)
        assert set(root.pts) == set(self.mult), "support is not the difference polytope"
        self.cells = {root.uid: root}
        self.forest = Forest()
        self.forest.insert(root)
        self.planes = []

    uid = 0

    def make_rec(self, lo, hi, rep, pts, wealth):
        r = Rec()
        r.lo, r.hi, r.rep, r.pts, r.wealth, r.alive = lo, hi, rep, pts, list(wealth), True
        assert pts, "tighten() said nonempty but no integer points"
        assert rep in pts
        for k in range(10):
            vals = [proj(x, k) for x in pts]
            assert (min(vals), max(vals)) == (lo[k], hi[k]), "shortest-path extrema wrong"
        r.base = [F(sum(self.mult[x] for x in pts))] + \
                 [F(sum(self.mult[x] * x[i] for x in pts)) for i in range(1, 5)]
        Group.uid += 1
        r.uid = Group.uid
        return r

    def active(self, depth):
        return self.kind == "zero" or depth > self.pdepth

    def offsets(self, y, history):
        base = 0 if self.kind == "zero" else self.pivot[1] * history[self.pdepth][self.pivot[0]]
        return [F(0)] + [base - h * y[i] for (i, h) in self.slots]

    def gains(self, v):
        return [0] + [h * v[i] for (i, h) in self.slots]


def option_order(gains):
    return sorted(range(5), key=lambda i: (gains[i], i))


def choose(x, c, order):
    u = [x[i] + c[i] for i in range(5)]
    m = max(u)
    return next(i for i in order if u[i] == m)


def region_bounds(i, c, order):
    """Integerized half-integer tests for 'option i is the first maximizer in order'."""
    rank = {o: n for n, o in enumerate(order)}
    out = []
    for k in range(5):
        if k == i:
            continue
        weak = rank[i] < rank[k]          # i wins ties against k
        if i < k:                          # proj(i,k) = x_i - x_k vs c_k - c_i
            thr, d = c[k] - c[i], DIDX[(i, k)]
            cut = -((-thr) // 1) if weak else thr // 1 + 1      # proj >= cut
            out.append((d, F(cut) - F(1, 2), +1))
        else:                              # proj(k,i) = x_k - x_i vs c_i - c_k
            thr, d = c[i] - c[k], DIDX[(k, i)]
            cut = thr // 1 if weak else -((-thr) // 1) - 1      # proj <= cut
            out.append((d, F(cut) + F(1, 2), -1))
    return out


def planes_of(c):
    return [(DIDX[(a, b)], c[b] - c[a]) for (a, b) in DIRS]


def insert_plane(g, k, cval):
    reported = [r for r in g.cells.values() if r.lo[k] <= cval <= r.hi[k]]
    STATS["reports_max"] = max(STATS["reports_max"], len(reported))
    for r in g.cells.values():
        if r not in reported:
            vals = [proj(x, k) for x in r.pts]
            assert all(v < cval for v in vals) or all(v > cval for v in vals)
    for r in reported:
        parts = []
        below_hi = -((-cval) // 1) - 1
        above_lo = cval // 1 + 1
        cands = [(r.lo[:], [min(h, below_hi) if j == k else h for j, h in enumerate(r.hi)]),
                 ([max(l, above_lo) if j == k else l for j, l in enumerate(r.lo)], r.hi[:])]
        if cval.denominator == 1:
            cands.append(([int(cval) if j == k else l for j, l in enumerate(r.lo)],
                          [int(cval) if j == k else h for j, h in enumerate(r.hi)]))
        for lo, hi in cands:
            t = tighten(lo, hi)
            if t is not None:
                parts.append(t)
        assert 1 <= len(parts) <= 3
        if len(parts) == 1:
            continue
        w = delete(r)
        del g.cells[r.uid]
        covered = 0
        for lo, hi, rep in parts:
            pts = [x for x in r.pts if inside(x, lo, hi)]
            covered += len(pts)
            nr = g.make_rec(lo, hi, rep, pts, w)
            g.cells[nr.uid] = nr
            g.forest.insert(nr)
        assert covered == len(r.pts)
    g.planes.append((k, cval))


def check_group(g, deep=False):
    want = zero_agg()
    for x, w in g.brute.items():
        want = madd(want, outer(w, [F(g.mult[x])] + [F(g.mult[x] * x[i]) for i in range(1, 5)]))
    assert g.forest.total() == want, "forest aggregate differs from explicit experts"
    if deep:
        seen = 0
        for r in g.cells.values():
            seen += len(r.pts)
            w = lookup(r)
            for x in r.pts:
                assert g.brute[x] == w, "experts in one cell have different wealth vectors"
            for k, cv in g.planes:   # one sign face of all historical planes
                signs = {(proj(x, k) > cv) - (proj(x, k) < cv) for x in r.pts}
                assert len(signs) == 1
        assert seen == len(g.mult)


def check_query(groups, l, y, history):
    """Exact objective value and subgradient at an arbitrary trial price y."""
    STATS["trial_queries"] += 1
    N = len(y)
    val_idx, val_bf = F(0), F(0)
    slope_idx, slope_bf = [F(0)] * N, [F(0)] * N
    for g in groups:
        if not g.active(l):
            continue
        c = g.offsets(y, history)
        order = list(range(5))                      # fixed index tie order
        # brute force
        for x, w in g.brute.items():
            i = choose(x, c, order)
            val_bf += g.mult[x] * w[l] * (x[i] + c[i])
            if i:
                si, sh = g.slots[i - 1]
                slope_bf[si] += g.mult[x] * w[l] * (-sh)
        # index: classify representatives by region, then correct touched cells
        counts = []
        for i in range(5):
            agg = g.forest.region(region_bounds(i, c, order))
            cnt, mom = agg[l][0], agg[l][i] if i else F(0)
            counts.append(cnt)
            val_idx += mom + cnt * c[i]
            if i:
                si, sh = g.slots[i - 1]
                slope_idx[si] += cnt * (-sh)
        touched = {}
        for k, cv in planes_of(c):
            for r in g.cells.values():
                if r.lo[k] <= cv <= r.hi[k]:
                    touched[r.uid] = r
                else:
                    vals = [proj(x, k) for x in r.pts]
                    assert all(v < cv for v in vals) or all(v > cv for v in vals)
        for r in touched.values():
            w = lookup(r)[l]
            i0 = choose(r.rep, c, order)
            val_idx -= w * (r.base[i0] if i0 else F(0)) + w * r.base[0] * c[i0]
            if i0:
                si, sh = g.slots[i0 - 1]
                slope_idx[si] -= w * r.base[0] * (-sh)
            for x in r.pts:                          # stands in for temporary subdivision
                i = choose(x, c, order)
                val_idx += g.mult[x] * w * (x[i] + c[i])
                if i:
                    si, sh = g.slots[i - 1]
                    slope_idx[si] += g.mult[x] * w * (-sh)
    assert val_idx == val_bf, (val_idx, val_bf)
    assert slope_idx == slope_bf


def run(seed, R, N, branching):
    global STATS
    rng = Random(seed)
    slot = lambda: (rng.randrange(N), rng.choice((-1, 1)))
    groups = [Group("zero", R, [slot() for _ in range(4)]),
              Group("zero", R, [(0, 1), (0, 1), (1, -1), (0, -1)]),
              Group("pivot", R, [slot() for _ in range(4)], pivot=slot(), pdepth=0),
              Group("pivot", R, [slot() for _ in range(4)], pivot=slot(), pdepth=1)]
    span = 2 * R + 1
    half = lambda: F(rng.randrange(-2 * span, 2 * span + 1), 2)
    proposals = [0]

    def node(depth, history):
        if depth == DMAX:
            return
        for _ in range(branching[depth]):
            # trial queries at the current weights (component depth)
            for _ in range(2):
                y_half = [half() for _ in range(N)]
                y_gen = [F(rng.randrange(-30 * span, 30 * span + 1), 7) for _ in range(N)]
                check_query(groups, depth, y_half, history)
                check_query(groups, depth, y_gen, history)
            y = [half() for _ in range(N)]
            proposals[0] += 1
            for g in groups:
                if g.active(depth):
                    for k, cv in planes_of(g.offsets(y, history)):
                        insert_plane(g, k, cv)
            for g in groups:
                check_group(g, deep=True)
            for g in groups:
                g.forest.uniform(split_map(depth))
                for w in g.brute.values():
                    w[depth], w[depth + 1] = (1 - CHI) * w[depth], CHI * w[depth]
            node(depth + 1, history + [y])
            v = [rng.choice((-1, 1)) for _ in range(N)]
            for g in groups:
                if not g.active(depth):
                    continue
                c, gn = g.offsets(y, history), g.gains(v)
                order = option_order(gn)
                for i in range(5):
                    if gn[i]:
                        g.forest.region(region_bounds(i, c, order), gain_map(depth, gn[i]))
                        STATS["regional_ops"] += 1
                for x, w in g.brute.items():
                    w[depth] *= 1 + ETA * gn[choose(x, c, order)]
            for g in groups:
                g.forest.uniform(join_map(depth))
                for w in g.brute.values():
                    w[depth] += w[depth + 1]
                    w[depth + 1] = F(0)
                check_group(g)
                assert all(all(w[j] == 0 for j in range(depth + 1, D1)) for w in g.brute.values())

    node(0, [])
    for g in groups:
        check_group(g, deep=True)
        I, built = g.forest.inserted, g.forest.built
        assert built <= I * (I.bit_length() + 1), (built, I)
    cells = sum(len(g.cells) for g in groups)
    ins = sum(g.forest.inserted for g in groups)
    print(f"seed={seed} R={R}: {proposals[0]} proposals, {ins} records inserted, "
          f"{cells} live cells, {STATS['builds']} bucket builds, "
          f"{STATS['regional_ops']} regional maps, {STATS['trial_queries']} trial queries, "
          f"{STATS['mixed_nodes']} mixed nodes checked, "
          f"max straddler mass/b={float(STATS['max_straddle_frac']):.3f}, "
          f"max straddlers/q^3={float(STATS['max_straddlers_over_q3']):.3f}, "
          f"max reports/plane={STATS['reports_max']}, tree depth={STATS['max_depth']}")


if __name__ == "__main__":
    radius = int(sys.argv[1])
    seeds = [int(s) for s in sys.argv[2:]] or [1]
    for s in seeds:
        for key in STATS:
            STATS[key] = F(0) if isinstance(STATS[key], F) else 0
        run(s, R=radius, N=2, branching=(3, 2, 2))
    print("all checks passed")
