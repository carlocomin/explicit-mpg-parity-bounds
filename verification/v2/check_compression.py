"""Small exact regression checks for Appendix A. Requires SymPy (tested with 1.14).

The implementation uses row bases. It enumerates the entire Euclidean test
ball for each instance and checks the determinant charge at each rank drop.
"""

from itertools import product
from math import lcm
from random import Random

from sympy import GramSchmidt, Matrix, Rational, eye, floor, gcdex, zeros


def gram_det(basis):
    return (basis * basis.T).det() if basis.rows else 1


def short_prefix(basis, radius):
    if not basis.rows:
        return basis
    reduced = basis.lll()
    stars = GramSchmidt([reduced.row(i).T for i in range(reduced.rows)])
    end = max((i + 1 for i, star in enumerate(stars) if star.dot(star) <= radius**2), default=0)
    return reduced[:end, :]


def restrict(basis, digit, radius):
    rows = [basis.row(i) for i in range(basis.rows)]
    coeff = list(basis * digit)
    assert any(coeff) and all(x.is_Integer for x in coeff)
    for i in range(1, len(rows)):
        if coeff[i] == 0:
            continue
        left, right = coeff[0], coeff[i]
        a, b, g = gcdex(left, right)
        first, other = rows[0], rows[i]
        rows[0] = a * first + b * other
        rows[i] = -(right // g) * first + (left // g) * other
        coeff[0], coeff[i] = g, 0
    kernel = Matrix.vstack(*rows[1:]) if len(rows) > 1 else zeros(0, basis.cols)
    assert kernel * digit == zeros(kernel.rows, 1)
    return short_prefix(kernel, radius)


def nearest(x):
    return floor(x + Rational(1, 2))


def first_vector(dual, u0, scale):
    basis = dual.row_join(zeros(dual.rows, 1))
    basis = basis.col_join(u0.T.row_join(Matrix([[Rational(1, scale)]])))
    divisor = lcm(*(int(entry.q) for entry in basis))
    return (basis * divisor).lll().row(0).T / divisor


def compress(weights, radius, stats):
    w = Matrix(weights)
    s = len(weights)
    A = eye(s)
    eps = Rational(1, 8 * radius)
    H = 2**(2*s) * (s + 1) * (radius + 1)
    K = 2**(3*s + 2) / eps
    c = (s + 1) * (s + (8 * radius - 1).bit_length() + 2)
    mesh_den = 1 << (int(2*s*2**c / eps) - 1).bit_length()
    digits = []
    while A.rows:
        dual = (A * A.T).inv() * A
        projector = A.T * dual
        u = projector * w
        if u.is_zero_matrix:
            break
        u /= max(map(abs, u))
        u0 = projector * u.applyfunc(lambda x: nearest(x * mesh_den) / mesh_den)
        for power in range(c + 1):
            scale = 2**power
            vec = first_vector(dual, u0, scale)
            if vec.dot(vec) <= eps**2:
                break
        else:
            raise AssertionError("exhausted dyadic scales")
        if vec[-1] < 0:
            vec = -vec
        q = vec[-1] * scale
        assert q.is_Integer and 0 <= q <= scale
        z = q*u0 - vec[:s, :]
        new = restrict(A, z, radius)
        h = A.rows - new.rows
        assert h >= 1
        stats["multiple rank drop"] += h > 1
        if q:
            assert (q*u-z).dot(q*u-z) <= 4*eps**2
            assert q**2 * gram_det(A) <= gram_det(new) * K**(2*h)
            digits.append((z, q))
            stats["nonintegral digit"] += any(x.q > 1 for x in z)
            stats["largest q"] = max(stats["largest q"], int(q))
        else:
            assert gram_det(A) <= gram_det(new) * H**(2*h)
        A = new
    stats["multiple digits"] += len(digits) > 1
    stats["nonempty zero space"] += A.rows > 0
    f, U = zeros(s, 1), 1
    for z, q in reversed(digits):
        f = (2*radius*U + 1)*z + f
        U *= 4*(radius + 1)*(s + 1)*q
        assert f.dot(f) <= U**2
    G = 8 * radius * (s + 1)
    projection = eye(s) - A.T * (A*A.T).inv() * A if A.rows else eye(s)
    result = gram_det(A) * projection * f.applyfunc(lambda x: nearest(x * G))
    assert all(x.is_Integer for x in result)
    return tuple(map(int, result))


def sign(x):
    return (x > 0) - (x < 0)


def check():
    stats = dict.fromkeys(("multiple rank drop", "nonintegral digit", "largest q",
                           "multiple digits", "nonempty zero space"), 0)
    rng = Random(260209)
    large = 2**512
    cases = [((0, 0, 0), 8), ((large,), 2), ((-large,), 2),
             ((large, large, -2*large), 8), ((0, large, large + 1, -1), 8),
             ((large + 3, 2*large - 1, -large, 2), 8),
             ((large, large + 1, large + 2, large + 3), 8)]
    for s in (2, 3, 4):
        for _ in range(8):
            weights = tuple(rng.randint(-6, 6)*large + rng.randint(-80, 80) for _ in range(s))
            cases.append((weights, 4))
    comparisons = ties = 0
    for w, radius in cases:
        result = compress(w, radius, stats)
        for a in product(range(-radius, radius + 1), repeat=len(w)):
            if sum(x*x for x in a) > radius**2:
                continue
            before = sum(x*y for x, y in zip(a, w))
            after = sum(x*y for x, y in zip(a, result))
            assert sign(before) == sign(after), (w, a, result)
            comparisons += 1
            ties += before == 0 and any(a)
    assert all(stats.values()) and ties > 0

    # Local zero-denominator case with a nonzero short test in its kernel.
    A = Matrix([[101, 1, 0], [0, 0, 1]])
    dual = (A*A.T).inv() * A
    v = first_vector(dual, Matrix([0, 0, 1]), 1)
    assert v[-1] == 0 and 0 < v.dot(v) <= Rational(1, 8*4)**2
    retained = restrict(A, -v[:3, :], 4)
    assert retained.rows == 1 and abs(retained[0, 2]) == 1
    print(f"{len(cases)} compressions, {comparisons} sign tests, {ties} nonzero exact ties.")
    print(stats)
    print("The isolated zero-denominator test retained the full short direction.")


if __name__ == "__main__":
    check()
