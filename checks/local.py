"""Exact controls for a leading-order transition in the binary adjacent NK model.
No simulations. Finite tests do not prove asymptotic assertions.
"""

import json
from fractions import Fraction as Q
from itertools import accumulate, product
from math import comb, factorial

if not __debug__:
    raise SystemExit("Enable assertions")


def cycles():
    # Pairs of windows: every cyclically rotated increment sequence must
    # have at least one rotation staying above the lower endpoint.
    n = negative = wrong = 0
    for r in range(1, 7):
        for x in product((-3, -1, 0, 2, 5), repeat=r):
            ps = list(accumulate(x, initial=0))
            cut = ps.index(min(ps[:-1]))
            lower = min(0, ps[-1])
            good = [
                min(accumulate(x[i:] + x[:i], initial=0)) >= lower for i in range(r)
            ]
            assert any(good) and good[cut]
            n += 1
            negative += ps[-1] < 0
            wrong += not good[0]
        if r >= 2:
            assert Q(r - 1, r) ** r >= Q(1, 4)
    assert wrong > 0
    return dict(words=n, negative_totals=negative, unrotated_failures=wrong)


def conditional_grid():
    # Uniform toy laws with discrete ranks. Use midranks exactly; the main
    # theorem assumes atomless entries. No probability integral transform
    # for atoms is asserted or needed by this finite control.
    checked = bad = 0
    for support in ((0, 1, 2), (-307, -41, 2, 85), (-12, -4, 2, 3, 11)):
        d = len(support)
        for r in range(2, 7):
            words = list(product(range(d), repeat=r))
            sums = [sum(support[y] for y in w) for w in words]
            for t in sorted(set(sums))[1:]:
                votes = [s < t for s in sums]
                h = Q(sum(votes), d**r)
                z = Q(
                    sum((d - 2 * w[0] - 1) * int(ok) for w, ok in zip(words, votes)),
                    d ** (r + 1),
                )
                counts = [sum(votes[k :: d ** (r - 1)]) for k in range(d ** (r - 1))]
                e = Q(sum(c * (d - c) for c in counts), d ** (r + 1))
                assert z == e and r * z >= h * (1 - h)
                # False replacement of the conditional-variance sum by a single term.
                bad += z < h * (1 - h)
                checked += 1
    assert bad > 0
    return dict(comparisons=checked, missing_r_factor=bad)


def volume_moment(r, x):
    # CDF of the sum of r uniforms and rank moment from its integral.
    def pos(z):
        return max(Q(0), z)

    def part(d):
        return sum(
            (-1) ** j * comb(r, j) * pos(x - j) ** d for j in range(r + 1)
        ) / factorial(d)

    h = part(r)
    return h, h - Q(2, r) * (x * h - part(r + 1))


def independent_defect(r, x):
    # Integrate the conditional variance a(1-a) against the density of
    # the sum of the OTHER r-1 uniforms. Only (x-1,x) contributes.
    v = Q(0)
    for j in range(r):
        b = x - j
        hi = max(b, 0)
        lo = max(b - 1, 0)

        def term(deg):
            return Q(hi**deg - lo**deg, deg)

        v += (
            (-1) ** j
            * comb(r - 1, j)
            * (b * (1 - b) * term(r - 1) + (2 * b - 1) * term(r) - term(r + 1))
        )
    return v / factorial(r - 2)


def continuous():
    count = 0
    for r in list(range(2, 13)) + [16, 20, 24]:
        for k in range(4 * r + 1):
            x = Q(k, 4)
            h, u = volume_moment(r, x)
            assert u == independent_defect(r, x) and r * u >= h * (1 - h) >= 0
            assert 0 <= h <= 1 and ((h in (0, 1)) == (k in (0, 4 * r)))
            count += 1
    # N=r=2. Conditioning a given word to win two comparisons has
    # probability 1/3. The mean contribution from the unique full pair
    # is integral_0^1 2s*(s^2/2 - s^3/3)^2 ds divided by 1/3.
    mu = 2 * (Q(1, 24) - Q(1, 21) + Q(1, 72)) * 3
    assert mu == Q(1, 21)
    return dict(continuous_points=count, conditional_N2=str(mu))


def nonsignal():
    # N=r=2, iid U[0,1]. A centre paired with an unused cell has
    # zero product mean before and after conditioning. Its second
    # moment changes because the centre has a different distribution.
    # Conditional on the central sum s, both tests pass with probability
    # h(s)^2. After reflection the combined weight on [0,1] is
    # (s^2/2)^2+(1-s^2/2)^2. Integrating the squared central rank over
    # the slice gives s - 2s^2 + (4/3)s^3. The unused cell has second
    # moment 1/3, which cancels the peak probability 1/3.
    weight = {0: Q(1), 2: Q(-1), 4: Q(1, 2)}
    rank_square = {1: Q(1), 2: Q(-2), 3: Q(4, 3)}
    conditioned = sum(
        v * w / (j + k + 1) for j, v in weight.items() for k, w in rank_square.items()
    )
    original = Q(1, 9)
    assert conditioned == Q(149, 1260) and conditioned - original == Q(1, 140)
    return dict(original=str(original), conditioned=str(conditioned))


def constants():
    ct = 0
    for r in range(2, 181):
        assert Q(r - 1, r) ** r >= Q(1, 4)
        for n in range(r, 9 * r + 1):
            m = n // 2
            if n >= 2 * r:
                assert ((n + r - 1) // r) * r - 2 * m <= r
            elif n > r:
                a = r // 2
                b = r - a
                assert 2 * max(a, b) <= n and (n + a - 1) // a + (n + b - 1) // b <= 9
            ct += 1
    return ct


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                nonsignal=nonsignal(),
                cycles=cycles(),
                grid=conditional_grid(),
                continuous=continuous(),
                sizes=constants(),
            ),
            sort_keys=True,
        )
    )
