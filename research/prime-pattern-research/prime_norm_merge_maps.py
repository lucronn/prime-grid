"""Independent finite-function and clipped-order checks for the shared inverses."""

from collections import Counter
from itertools import product
from random import Random

import numpy as np

from prime_norm_merge import compile_rows, evaluate, invariant, normalize


def polynomial_maps(q):
    for a, b in product(range(0, q//2, 4), range(1, q, 2)):
        yield a, b, 0


def certify(bijection, source, target):
    forward, backward = bijection
    assert forward.setdefault(source, target) == target
    assert backward.setdefault(target, source) == source


def classification():
    stats = Counter()
    for q in (8, 16, 32):
        sign_maps, odd_maps = ({}, {}), ({}, {})
        based = ({}, {})
        naive, lost = {}, {}
        constants = range(q) if q < 32 else (0, 1, 3, q-1)
        for poly in product(range(0, q, 4), range(1, q, 2), constants):
            a, b, c = poly
            values = tuple(evaluate(poly, i) % q for i in range(q))
            assert sorted(values) == list(range(q))
            zero = values.index(0)
            # Compare using values only. The least rotation begins at the unique zero.
            orders = [tuple(values[(zero + i*u) % q] for i in range(q)) for u in range(1, q, 2)]
            signed = min(orders[0], orders[-1])
            sign_id, odd_id = invariant(poly, q)
            certify(sign_maps, signed, sign_id)
            certify(odd_maps, min(orders), odd_id)
            normal, sign, offset = normalize(poly, q)
            certify(based, signed, normal)
            assert offset == zero
            assert all(evaluate(normal, sign*(t-zero)) % q == v for t, v in enumerate(values))
            for shift in range(q):
                moved = values[shift:] + values[:shift]
                for orientation in (1, -1):
                    dif = (moved[orientation] - moved[0]) % q
                    dd = (moved[2*orientation] - moved[0] - 2*dif) % q
                    lead = dd // 2
                    translated = lead, (dif - lead) % q, moved[0]
                    assert invariant(translated, q)[0] == sign_id
                    stats["translated functions"] += 1
            delta = b*b - 4*a*c
            weak = a % (q//2), delta % (2*q)
            stats["false merges"] += naive.setdefault(weak, signed) != signed
            stats["missed merges"] += lost.setdefault(signed, weak) != weak
            stats["tuples"] += 1
            stats["scalings"] += len(orders)
        assert len(sign_maps[0]) == q*q//32 and len(odd_maps[0]) == q//8
    assert stats["false merges"] and stats["missed merges"]
    print("classification", dict(stats))


def check_transport(q, pairs, stats):
    """All cyclic intervals at once using changes when the right endpoint grows."""
    t = np.arange(q)
    lengths = np.arange(1, q)
    shorter = np.minimum(lengths, q - lengths)
    start = t[:, None]
    last = (start + lengths - 1) % q
    for f, g in pairs:
        a, b, c = f
        A, B, C = g
        f_values = (a*t*t+b*t+c) % q
        g_values = (A*t*t+B*t+C) % q
        h = np.argsort(g_values)[f_values]
        back = np.argsort(h)
        adjacent = back[(h+1) % q]
        previous = back[(h-1) % q]
        # Adding one point creates a run and joins each adjacent point already present.
        left = (previous[last] - start) % q < lengths-1
        right = (adjacent[last] - start) % q < lengths-1
        runs = np.cumsum(1 - left - right, axis=1)
        affine = invariant(f, q)[1] == invariant(g, q)[1]
        if affine:
            stride = int((h[1] - h[0]) % q)
            assert np.all((h[0] + t*stride) % q == h)
            inverse = pow(stride, -1, q)
            assert np.all(runs == np.minimum(shorter, min(inverse, q-inverse)))
        else:
            assert np.all(4*runs >= shorter)
            stats["nonlinear pairs"] += 1
        diff = A*(b*b-4*a*c) - a*(B*B-4*A*C)
        # Check the exact truncated valuation by comparing gcds with q.
        for d in (1, 2, 3, q//4):
            delta = (back[(h+d) % q] - t) % q
            for shift in (1, 2, 4):
                wanted = np.gcd(2*diff*d*shift, q)
                assert np.all(np.gcd(np.roll(delta, -shift) - delta, q) == wanted)
                stats["step comparisons"] += q
        stats["pairs"] += 1
        stats["arcs"] += runs.size


def transport():
    stats = Counter()
    for q in (8, 16, 32):
        check_transport(q, product(polynomial_maps(q), repeat=2), stats)
    rng = Random(20261219)
    for q in (64, 128):
        pool = list(polynomial_maps(q))
        pairs = [(rng.choice(pool), rng.choice(pool)) for _ in range(32)]
        check_transport(q, pairs, stats)
    print("transport", dict(stats))


def circle_checks():
    """Exercise the baseline for full turns, cyclic complements and exact ties."""
    stats = Counter()
    for q in (8, 16, 32, 64):
        for poly in ((4, 3, 5), (8, 7, 0), (12, 1, 13)):
            lo = -2*q + 3
            for length in (1, q//2, q-1, q, 2*q+1, 3*q-1, 3*q):
                clips = [(poly, lo, lo + length - 1)]
                expected = Counter(evaluate(poly, i) % q for i in range(lo, lo+length))
                for p in [None, *range(2, q.bit_length()-1)]:
                    schedule = compile_rows(clips, q, p, stats)
                    assert schedule.unpack() == [expected[i] for i in range(q)]
                    assert all(schedule.query(i) == expected[i] for i in range(q))
                    stats["target checks"] += q
    print("full turns", stats["target checks"])


if __name__ == "__main__":
    classification()
    transport()
    circle_checks()

