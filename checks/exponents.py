"""Rational controls on the large-order criterion and the block limit.
These checks cover finite algebra, not the limiting arguments themselves.
"""

import json
from fractions import Fraction as Q
from math import floor

if not __debug__:
    raise SystemExit("Enable assertions")


def check_exponents():
    checked = 0
    failures = 0
    # Power of r in the standardized cumulant, given (upper, lower).
    for j in range(3, 130):
        xi_power = Q(j, 2) - 1
        sparse_power = 3 * (j - 1) + 16 * Q(j, 2)
        dense_power = 29 * (j - 1) + 166 * Q(j, 2)
        assert sparse_power == 11 * j - 3
        assert dense_power == 112 * j - 29
        assert sparse_power - 22 * xi_power == 19
        for eps in (Q(1, 10), Q(1, 2), Q(1), Q(3), Q(10)):
            revised = sparse_power - (22 + eps) * xi_power
            assert revised == 19 - eps * xi_power
            assert (revised < 0) == (j > 2 + 38 / eps)
            failures += sparse_power - 22 * xi_power >= 0
            checked += 1
    # Strictness matters: at equality the log factors may grow.
    assert failures == checked
    for eps in (Q(1, 100), Q(1, 5), Q(1), Q(7)):
        critical = 2 + 2 / eps
        j = 2 * (floor(critical / 2) + 1)
        assert j > critical and j % 2 == 0
        assert 1 / (1 + eps) - eps * (j - 2) / (2 * (1 + eps)) < 0
    return dict(regroupings=checked, insufficient_zero_slack=failures)


def block_check():
    # Verify (N/r)*v_r divided by N*2^(-r), and the normal limit
    # variance and drift coefficient at a fixed offset.
    for r in range(2, 257):
        v = Q(r - 1, 2 ** (r + 1))
        for b in (1, 2, 17, 2 ** (r - 1)):
            xi = Q(b * r, 2**r)
            assert b * v / xi == Q(r - 1, 2 * r)
        # The coefficients in [-s(s-1)] factor at one half.
        s = Q(1, 2)
        assert -s * (s - 1) / 4 == Q(1, 16)
    for j in range(1, 10):
        tau = Q(1, 2**j)
        w = tau / 2
        assert w / 4 == tau / 8 and w / 8 == tau / 16
    return dict(block_sizes=255, replications=4, normal_overlap_offsets=9)


if __name__ == "__main__":
    print(json.dumps({**check_exponents(), **block_check()}, sort_keys=True))
