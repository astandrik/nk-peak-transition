"""Exact controls for the connected-cumulant argument in the house-of-cards case.

At N=r every word fitness uses cells disjoint from those of every other
word. Its rank order is a uniform permutation. We compare a dynamic
program over these orders with joint cumulants evaluated on tuples.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, factorial

if not __debug__:
    raise SystemExit("Assertions required")


def partitions(n):
    """All set partitions of range(n), with blocks in order of first element."""
    if n == 0:
        yield ()
        return
    for part in partitions(n - 1):
        yield part + ((n - 1,),)
        for i, block in enumerate(part):
            yield part[:i] + (block + (n - 1,),) + part[i + 1 :]


def solve(case):
    r, last = case
    assert r in (2, 3, 4) and 3 <= last <= 7
    n = 1 << r
    nb = [sum(1 << (x ^ (1 << j)) for j in range(r)) for x in range(n)]
    balls = [a | 1 << x for x, a in enumerate(nb)]
    # Count orders from highest to lowest. A newly read vertex is a peak
    # precisely when none of its higher neighbours has been read yet.
    states = {0: {0: 1}}
    for _ in range(n):
        nxt = {}
        for seen, counts in states.items():
            rest = ((1 << n) - 1) ^ seen
            while rest:
                bit = rest & -rest
                gain = int(not (seen & nb[bit.bit_length() - 1]))
                dest = nxt.setdefault(seen | bit, {})
                for peaks, count in counts.items():
                    dest[peaks + gain] = dest.get(peaks + gain, 0) + count
                rest -= bit
        states = nxt
    law = states[(1 << n) - 1]
    assert sum(law.values()) == factorial(n)
    assert min(law) >= 1
    mu = Q(n, r + 1)
    moments = [
        sum(Q(a, factorial(n)) * (x / mu) ** k for x, a in law.items())
        for k in range(last + 1)
    ]
    assert moments[1] == 1 and moments[2] - 1 == Q(r - 1, 2 * n)
    scalar = [Q(0)]
    for k in range(1, last + 1):
        scalar.append(
            moments[k]
            - sum(comb(k - 1, j - 1) * scalar[j] * moments[k - j] for j in range(1, k))
        )

    @lru_cache(None)
    def common_peak(mask):
        if not mask:
            return Q(1)
        union = 0
        total = Q(0)
        for x in range(n):
            if mask >> x & 1:
                if nb[x] & mask:
                    return Q(0)
                union |= balls[x]
                # The highest vertex of this union must be a specified
                # peak. Its removal leaves a uniform order on the rest.
                total += common_peak(mask ^ (1 << x))
        return total / union.bit_count()

    def joint(words, parts):
        total = Q(0)
        for blocks in parts:
            coef = (-1) ** (len(blocks) - 1) * factorial(len(blocks) - 1)
            value = Q(coef)
            for block in blocks:
                mask = 0
                for t in block:
                    mask |= 1 << words[t]
                value *= common_peak(mask)
                if not value:
                    break
            total += value
        return total * (r + 1) ** len(words)

    rows = []
    for k in range(2, last + 1):
        parts = tuple(partitions(k))
        total = Q(0)
        tuples = disconnected = nonzero = 0
        for tail in combinations_with_replacement(range(n), k - 1):
            # Translation fixes the first word, symmetry sorts the rest.
            words = (0,) + tail
            mult = factorial(k - 1)
            for cnt in Counter(tail).values():
                mult //= factorial(cnt)
            tuples += mult
            c = joint(words, parts)
            reached = {0}
            while True:
                more = {
                    j
                    for i in reached
                    for j in range(k)
                    if balls[words[i]] & balls[words[j]]
                }
                if not more - reached:
                    break
                reached |= more
            if len(reached) < k:
                assert not c
                disconnected += mult
            if c:
                nonzero += mult
            total += c * mult
        assert tuples == n ** (k - 1)
        assert total / tuples == scalar[k]
        rows.append(
            dict(
                k=k,
                tuples=tuples,
                disconnected=disconnected,
                nonzero=nonzero,
                cumulant=str(scalar[k]),
            )
        )
    if r == 3:
        # A prescribed order can miss a connected tuple. The first two
        # stars are disjoint, the last star intersects both.
        assert not (balls[0] & balls[7]) and balls[0] & balls[1] and balls[7] & balls[1]
        assert joint((0, 7, 1), tuple(partitions(3))) == -Q(1, 3)
    return dict(
        r=r,
        orders=factorial(n),
        distribution=sorted([k, v] for k, v in law.items()),
        rows=rows,
        wrong_order=str(-Q(1, 3)) if r == 3 else None,
    )
