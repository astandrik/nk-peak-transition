"""Exact secondary checks on the disjoint-module comparison.
This is the control model BN, not a factorization assumption for AN.
"""

import json
from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise SystemExit("Assertions required")


def identity(k):
    # Multiply the geometric derivative by (z-1)^2 as a coefficient vector.
    lhs = [0] * (k + 1)
    lhs[0], lhs[1], lhs[k] = k - 1, -k, 1
    rhs = [0] * (k + 1)
    for j in range(k - 1):
        a = k - 1 - j
        rhs[j] += a
        rhs[j + 1] -= 2 * a
        rhs[j + 2] += a
    assert lhs == rhs
    assert sum(k - 1 - j for j in range(k - 1)) == comb(k, 2)


def house(r):
    # Ordered pairs of genotypes of one binary independent-fitness module.
    # Distance 0: both indicators coincide. Distance 1: incompatible.
    # Distance 2: exactly two competitors are common. Split at the
    # smaller central value and integrate the two triangles.
    cells = 2**r
    p = Q(1, r + 1)
    shared = Q(2, r - 1) * (Q(1, r + 1) - Q(1, 2 * r))
    assert shared == Q(1, r * (r + 1))
    pairs = p + comb(r, 2) * shared + (cells - 1 - r - comb(r, 2)) * p * p
    rel = cells * pairs / (cells * p) ** 2 - 1
    assert rel == Q(r - 1, 2 * cells)
    return rel


if __name__ == "__main__":
    for k in range(2, 257):
        identity(k)
        house(k)
    # Incorrectly assuming independence at distance two would cancel
    # the positive variance contribution from these pairs.
    r = 4
    variance_wrong = Q(1, r + 1) - (1 + r) * Q(1, r + 1) ** 2
    assert variance_wrong == 0 and house(r) == Q(3, 32)
    print(
        json.dumps(
            dict(
                orders=255,
                modules=255,
                r4=str(house(4)),
                wrong_independence=str(variance_wrong),
            ),
            sort_keys=True,
        )
    )
