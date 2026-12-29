"""Direct check of the matched-pair statistic for uniform entries, N=4, r=2.
Use simplex integration and two choices of centres in a two-step integral. No random sampling.
"""

import json
from fractions import Fraction as Q
from itertools import permutations

if not __debug__:
    raise SystemExit("Enable assertions")


def constant(c):
    return {(0, 0, 0, 0): Q(c)}


def mono(i):
    return {tuple(int(a == i) for a in range(4)): Q(1)}


def times(u, v):
    z = {}
    for a, c in u.items():
        for b, d in v.items():
            m = tuple(x + y for x, y in zip(a, b))
            z[m] = z.get(m, 0) + c * d
    return {i: p for i, p in z.items() if p}


def add(*terms):
    z = {}
    for c, t in terms:
        for a, b in t.items():
            z[a] = z.get(a, 0) + c * b
    return {i: p for i, p in z.items() if p}


def kernel(sign, marked, gap):
    # h(1 +/- d) is the triangular CDF, and d(1 +/- d) is the
    # conditional rank integral over two competitor cells (before dividing
    # by the success probability). The latter is even by reflection.
    sq = times(gap, gap)
    if marked:
        return add((1, constant(Q(1, 6))), (-Q(1, 2), sq), (Q(1, 3), times(sq, gap)))
    return add((1, constant(Q(1, 2))), (sign, gap), (-Q(sign, 2), sq))


def order_integral(pol, order):
    z = Q(0)
    for exponents, c in pol.items():
        n = 0
        for i in order:
            n += exponents[i] + 1
            c /= n
        z += c
    return z


def simplex(marks):
    # Reflect alternating centres. Every kink now lies on a diagonal.
    z = Q(0)
    for order in permutations(range(4)):
        pol = constant(1)
        for j in range(4):
            even, odd = (j, (j - 1) % 4) if j % 2 == 0 else (j - 1, j)
            a = 1 if order.index(even) > order.index(odd) else -1
            gap = add((a, mono(even)), (-a, mono(odd)))
            pol = times(pol, kernel(a, j in marks, gap))
        z += order_integral(pol, order)
    return z


def eval_at(pol, i, boundary):
    result = {}
    for ex, c in pol.items():
        n = ex[i] + 1
        y = list(ex)
        y[i] = 0
        t = {tuple(y): c / n}
        for _ in range(n):
            t = times(t, boundary)
        result = add((1, result), (1, t))
    return result


def two_step(left_rank, right_rank):
    # Original (unreflected) variables. x<=z are the two outside centres.
    # Integrate y analytically over intervals cut at 1-z and 1-x.
    one = constant(1)
    x, y, z = mono(0), mono(1), mono(2)
    cuts = [constant(0), add((1, one), (-1, z)), add((1, one), (-1, x)), one]
    result = {}
    for i, (a, b) in enumerate([(-1, -1), (-1, 1), (1, 1)]):

        def image(s, u, marked):
            t = add((1, u), (1, y))
            if s == 1:
                t = add((2, one), (-1, t))
            square = times(t, t)
            if marked:
                return add((Q(1, 2), square), (-Q(1, 3), times(t, square)))
            return (
                add((Q(1, 2), square)) if s == -1 else add((1, one), (-Q(1, 2), square))
            )

        w = times(image(a, x, left_rank), image(b, z, right_rank))
        result = add(
            (1, result), (1, eval_at(w, 1, cuts[i + 1])), (-1, eval_at(w, 1, cuts[i]))
        )
    return result


def control():
    base, rank = two_step(False, False), two_step(True, True)
    p = simplex(set())
    marked = simplex({0, 1})
    assert p == 2 * order_integral(times(base, base), [0, 2])
    assert marked == 2 * order_integral(times(base, rank), [0, 2])
    # Integrate out the complementary two centres. The mixed kernel
    # need not be symmetric, so use both triangular integrals.
    dh, hd = two_step(True, False), two_step(False, True)
    first = order_integral(times(dh, dh), [0, 2])
    second = order_integral(times(hd, hd), [0, 2])
    assert first != second and first + second == marked
    assert 2 * marked == Q(1070497, 129729600)
    # The two marked pairs (0,1) and (2,3) have equal contributions.
    assert marked == simplex({2, 3})
    assert p > 0 and marked > 0
    # Using marks in opposite positions would miss the common centre.
    assert marked != simplex({0, 2})
    # E[M] = 16 p by translation symmetry; the null mean of S vanishes.
    return dict(
        n=4,
        r=2,
        peak_probability=str(p),
        mean_count=str(16 * p),
        weighted_signal=str(2 * marked / p),
        null_signal="0",
    )


if __name__ == "__main__":
    print(json.dumps(control(), sort_keys=True))
