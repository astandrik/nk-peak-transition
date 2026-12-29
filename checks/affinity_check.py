"""Rational and integer checks for the uniform logarithmic moment bounds.
No use of measured moments or floating-point estimates in an inequality.
"""

import json
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

if not __debug__:
    raise SystemExit("Run without -O")


def exp_partial(x, k):
    return sum(x**j / factorial(j) for j in range(k + 1))


def algebra():
    # B>=32 and chi>=log B>3. Since log chi<=chi, L/chi<=4<e^2.
    assert Q(2) < exp_partial(Q(1), 2)
    assert Q(4) < exp_partial(Q(2), 2)
    assert exp_partial(Q(1), 6) + Q(1, factorial(7)) * Q(8, 7) < 3
    assert 3**3 < 32
    # delta exp(u) <= exp(-191/96) < 1/4.
    assert (3 - Q(1, 64)) * Q(2, 3) == Q(191, 96)
    assert exp_partial(Q(191, 96), 2) > 4
    # Sum_{t>=1} 4 t^3 2^-t via the falling factorial expansion.
    # sum choose(t,k)*2^-t = 2 for k>=1.
    assert 4 * 2 * (1 + 3 * 2 + 6) == 104
    for t in range(1, 501):
        assert t**3 == comb(t, 1) + 6 * comb(t, 2) + 6 * comb(t, 3)
        assert t + comb(t, 2) <= t**3
    checked = 0
    low = Q(100)
    high = Q(0)
    for r in range(2, 257):
        assert Q(1, 2 ** (r + 1) * r**3) <= Q(1, 64)
        for n in list(range(r, 4 * r + 3)) + [2**r, 2**r + 1, 2**r - 1, 10**90 + r]:
            m = n // 2
            b = (n + r - 1) // r if n >= 2 * r else 9
            assert 3 * m >= n and 2 * m >= Q(2, 3) * r
            assert 2 * m <= b * r <= 27 * m
            if n >= 2 * r:
                assert 0 <= b * r - 2 * m <= r
            elif n == r:
                assert n + 1 <= (4 * r**3) ** 9
            else:
                s = r // 2
                assert 2 * (r - s) <= n
                assert (n + s - 1) // s + (n + r - s - 1) // (r - s) <= 9
            low = min(low, Q(b * r, 2 * m))
            high = max(high, Q(b * r, 2 * m))
            checked += 1
    assert (low, high) == (Q(1), Q(27, 2))
    return dict(sizes=checked, chi_ratio=[str(low), str(high)], sum_costs=104)


def secants():
    # Convex polygonal g(s) through (0,0) and (1,0). Generate asymmetric
    # examples with widely varying derivatives, independent of the model.
    points = [Q(0), Q(1, 8), Q(1, 2), Q(5, 6), Q(1), Q(9, 8), Q(2), Q(5, 2), Q(3)]
    count = 0
    wrong = 0
    for increments in product((Q(0), Q(1, 13), Q(15)), repeat=7):
        slopes = [Q(0)]
        for a in increments:
            slopes.append(slopes[-1] + a)
        g = {points[0]: Q(0)}
        for a, b, t in zip(points, points[1:], slopes):
            g[b] = g[a] + t * (b - a)
        u = g[1]
        g = {x: v - u * x for x, v in g.items()}
        c = -g[Q(1, 2)]
        assert c >= 0 and 2 * c <= g[2]
        for x in points:
            if 0 < x < 1:
                assert 2 * min(x, 1 - x) * c <= -g[x] <= (1 - x) * g[2]
                wrong += int(2 * max(x, 1 - x) * c > -g[x])
            elif x > 1:
                k = -(-x // 1)
                assert 2 * (x - 1) * c <= g[x] <= (x - 1) * g[k] / (k - 1)
            else:
                continue
            count += 1
    assert wrong > 0
    return dict(chords=count, wrong_minimum=wrong)


if __name__ == "__main__":
    print(json.dumps({**algebra(), **secants()}, sort_keys=True))
