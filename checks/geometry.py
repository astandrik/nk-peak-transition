"""Finite support audit. No floating point, simulation, or user data."""

from math import comb

if not __debug__:
    raise SystemExit("Enabled assertions are required")


def solve(case):
    n, r = case
    assert 2 <= r <= n

    def window(i, length):
        return sum(1 << ((i + t) % n) for t in range(length))

    mask = [window(i, r) for i in range(n)]

    def address(x, i):
        return ((x | (x << n)) >> i) & ((1 << r) - 1)

    # Use actual cell sets, not the Hamming criterion under test.
    def star(a):
        return frozenset([a] + [a ^ (1 << b) for b in range(r)])

    stars = [star(a) for a in range(1 << r)]
    base = stars[0]
    assert sum(bool(base & a) for a in stars) == 1 + r + comb(r, 2)
    assert {a for a, v in enumerate(stars) if base & v} == {
        a for a in range(1 << r) if a.bit_count() <= 2
    }
    wrong_distance = sum(
        bool(base & z) and a.bit_count() > 1 for a, z in enumerate(stars)
    )
    assert wrong_distance == comb(r, 2)
    # Translation permutes the matching for every planted centre.
    match = {frozenset((a, a ^ 3)) for a in range(1 << r) if a % 2 == 0}
    assert len(match) == 1 << (r - 1)
    assert len(set().union(*match)) == 1 << r
    for a, v in enumerate(stars):
        assert {frozenset((u, u ^ 3)) for u in v if u ^ 3 in v} == {
            frozenset((a ^ 1, a ^ 2))
        }
        assert frozenset((a ^ 1, a ^ 2)) in match
        # A one-bit matching would pair the centre with one competitor.
        assert any((u ^ 1) in v and a in (u, u ^ 1) for u in v)
    assert len({(j + t) % n for j in range(0, n - 1, 2) for t in (0, 1)}) == 2 * (
        n // 2
    )
    B = 4 * r**3
    # The larger constant also exercises N<2r, including the r=N endpoint.
    weight = B ** (3 if 2 * r <= n else 9)
    md = ml = badpast = cases = kept = 0
    pairs = triples = 0
    totals = [0, 0]
    for x in range(1 << n):
        ax = [address(x, i) for i in range(n)]
        for many in (1, 2) if n <= 7 else (1,):
            for y in range((1 << n) if many == 2 else 1):
                cases += 1
                if many == 1:
                    pairs += 1
                    prev = [base] * n
                else:
                    triples += 1
                    prev = [base | stars[address(y, i)] for i in range(n)]
                conflict = [i for i in range(n) if stars[ax[i]] & prev[i]]
                analytic = [
                    i
                    for i in range(n)
                    if (x & mask[i]).bit_count() <= 2
                    or (many == 2 and ((x ^ y) & mask[i]).bit_count() <= 2)
                ]
                assert analytic == conflict
                # Greedy maximal packing. No independence of the selected
                # windows is assumed in the proof.
                bad = chosen = cover = 0
                count = 0
                for i in conflict:
                    bad |= mask[i]
                    if chosen & mask[i]:
                        continue
                    count += 1
                    chosen |= mask[i]
                    cover |= window(i - r + 1, r) | window(i, r) | window(i + r - 1, r)
                assert chosen.bit_count() == r * count and bad & ~cover == 0
                assert bad.bit_count() <= 3 * r * count
                totals[many - 1] += weight**count
                # All retained comparisons use cells disjoint from the old
                # stars. A discarded comparison need not be independent.
                for j in range(n):
                    if (bad >> j) & 1:
                        continue
                    kept += 1
                    for step in range(r):
                        i = (j - step) % n
                        assert (
                            ax[i] not in prev[i] and ax[i] ^ (1 << step) not in prev[i]
                        )
                if many == 2:
                    wrong = sum(
                        1 << j
                        for j in range(n)
                        if all(
                            (x & mask[(j - t) % n]).bit_count() >= 3 for t in range(r)
                        )
                    )
                    if wrong & bad:
                        for j in range(n):
                            if (wrong >> j) & 1 and any(
                                ax[(j - t) % n] in prev[(j - t) % n]
                                or ax[(j - t) % n] ^ (1 << t) in prev[(j - t) % n]
                                for t in range(r)
                            ):
                                badpast += 1
                                break
                md = max(md, count)
                ml = max(ml, bad.bit_count())
    for i, num in enumerate([pairs, triples]):
        if not num:
            continue
        d = 1 << r
        c = (1 + r + comb(r, 2)) * (i + 1)
        assert totals[i] * d**n <= num * (d + (weight - 1) * c) ** n
    t = r // 2
    if r < n < 2 * r:
        assert 2 * t <= n and 2 * (r - t) <= n
        assert (n + t - 1) // t + (n + r - t - 1) // (r - t) <= 9
    return dict(
        n=n,
        r=r,
        checks=cases,
        pairs=pairs,
        triples=triples,
        kept=kept,
        maxpack=md,
        maxdrop=ml,
        old_words_missed=badpast,
        distance_errors=wrong_distance,
        matching_checks=len(stars),
    )
