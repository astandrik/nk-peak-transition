"""Check matched pieces, partial conflicts and disjointness after two-sided deletion.
For each case we put the first word at 0 by XOR symmetry. All counts are exact.
"""

from itertools import product

if not __debug__:
    raise SystemExit("Enabled assertions are required")


def solve(case):
    n, r, mode = case
    assert 2 <= r and 2 * r <= n
    allbits = (1 << n) - 1

    def arc(i, t):
        return sum(1 << ((i + a) % n) for a in range(t))

    windows = [arc(i, r) for i in range(n)]

    # Set of actual cells used per comparison at a window. The global
    # bit names are one-to-one with local bit names inside that window.
    def cells(word, window, removed):
        core = word & window
        pending = window & ~removed
        used = {core} if pending else set()
        while pending:
            low = pending & -pending
            used.add(core ^ low)
            pending -= low
        return used

    def pack(starts):
        result = []
        occupied = 0
        for i in starts:
            if windows[i] & occupied:
                continue
            result.append(i)
            occupied |= windows[i]
        return result

    def strip(j, side, zero):
        # The maximal overhang of a zero window intersecting the core.
        if side == 1:
            return max([a for a in range(r) if (j + a) % n in zero])
        return max([a for a in range(r) if (j - a) % n in zero])

    def run(old, new):
        d = len(old)
        diffs = [v ^ new for v in old]
        zero = set()
        nonzero = set()
        positions = [0] * d
        U = 0
        for i, w in enumerate(windows):
            for a, diff in enumerate(diffs):
                y = w & diff
                if not y:
                    zero.add(i)
                    U |= w
                elif y.bit_count() <= 2:
                    nonzero.add(i)
                    positions[a] |= y
        seeds = pack(sorted(zero))
        pieces = [(j, r) for j in seeds]
        overlaps = 0
        for ix, j in enumerate(seeds):
            k = seeds[(ix + 1) % len(seeds)]
            gap = (k - j - r) % n
            A = strip(j, 1, zero)
            B = strip(k, -1, zero)
            if A + B > gap:
                overlaps += 1
            a = min(A, gap)
            b = min(B, gap - a)
            if a:
                pieces.append(((j + r) % n, a))
            if b:
                pieces.append(((k - b) % n, b))
        occ = 0
        for j, t in pieces:
            w = arc(j, t)
            assert not (w & occ)
            occ |= w
            assert any(not (w & diff) for diff in diffs)
        assert occ == U
        extra = pack(i for i in sorted(nonzero) if not (windows[i] & U))
        for j in extra:
            assert not (occ & windows[j])
            occ |= windows[j]
            pieces.append((j, r))
        # A length-r arc meeting a shorter one contains one of its ends.
        endmask = 0
        for j, t in pieces:
            endmask |= (1 << j) | (1 << ((j + t - 1) % n))
        assert all(windows[i] & endmask for i in nonzero)
        for diff, P in zip(diffs, positions):
            assert P.bit_count() <= 8 * len(pieces)
            x = endmask
            while x:
                bit = x & -x
                joined = 0
                for w in windows:
                    if bit & w and (w & diff).bit_count() <= 2:
                        joined |= w & diff
                assert joined.bit_count() <= 4
                x -= bit
        drop = U
        for y in positions:
            drop |= y
        negative = 0
        for w in windows:
            z = cells(new, w, drop)
            if not z:
                continue
            for v, y in zip(old, positions):
                assert z.isdisjoint(cells(v, w, y))
                negative += int(not z.isdisjoint(cells(v, w, 0)))
        return (
            int(bool(negative)),
            int(bool(overlaps)),
            int(bool(U and nonzero)),
            len(seeds),
            len(extra),
        )

    limit = 1 << n
    if mode == 0:
        priors = [(0,)]
    elif mode == 1 or mode == 2:
        priors = [(0,) + p for p in product(range(limit), repeat=mode)]
    else:
        priors = [
            (0, allbits),
            (0, allbits // 3),
            (0, allbits // 5, allbits // 3),
            (0, 1 << (n - 1), (1 << r) - 1, allbits // 7),
        ]
    totals = [0] * 5
    for history in priors:
        for new in range(limit):
            z = run(history, new)
            for j, v in enumerate(z):
                totals[j] += v
    return dict(
        n=n,
        r=r,
        mode=mode,
        count=len(priors) * limit,
        one_sided_failures=totals[0],
        meeting_tails=totals[1],
        both_types=totals[2],
        full=totals[3],
        partial=totals[4],
    )
