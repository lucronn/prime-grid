"""Cancellations between the 633 signed rows before the square lookup."""

from collections import Counter
from itertools import combinations
from math import isqrt

import numpy as np
from flint import arb, ctx

from prime_norm_window_wheel_quarticdyad import V, stages
from prime_norm_window_wheel_quarticgaussian import rows, value
from prime_norm_window_wheel_quarticthreeforms import LOW, HIGH, prime_list


def panel(a):
    x = 1 << a
    return sorted(((-1)**a*s*x+v, (-1)**a*s, v) for v, s in rows())


def direct_pairs(a, gated):
    """Compare ordered integer differences to actual lower and upper square bounds."""
    x = 1 << a
    r = x*x
    c = np.array([c for c, _, _ in panel(a)])
    n = r*r+c*r+1
    lengths = [isqrt(int(m)-16) for m in n]
    if gated:
        initial = sum((h+7)//8+(h+1)//8 for h in lengths)
        assert initial == 633*r//4+(-1)**a*x//8-47
    else:
        initial = sum((h+1)//2 for h in lengths)
        assert initial == 633*r//2+(-1)**a*x//4-97
    left, right = np.triu_indices(len(c), 1)
    difference = c[right]-c[left]
    degrees = np.zeros(len(c), dtype=np.int64)
    hist = []
    edges = np.zeros(len(left), dtype=int)
    for k in range(1, 5):
        q, rem = np.divmod(difference, k)
        low, high = k*r//4-q, k*r//4+q
        radicand = n[left]-low*low
        valid = (rem == 0) & (low % 2 == 1) & (low > 0) & (radicand >= 16)
        if gated:
            valid &= radicand % 16 == 0
        assert np.array_equal(radicand[valid], (n[right]-high*high)[valid])
        if k == 4:
            assert np.all((c[left]+c[right])[valid] > 0)
        for labels in (left, right):
            degrees += np.bincount(labels[valid], minlength=len(c))
        edges += valid
        hist.append(int(valid.sum()))
    assert edges.max() <= (1 if gated else 2)
    print("Height, gate, k histogram, min/max degree", a, gated, hist,
          int(degrees.min()), int(degrees.max()))
    return hist


def groups(parity):
    a = 12+parity
    x = 1 << a
    masks = {t: sum(1 << (v+V) for _, sign, v in panel(a) if sign == t) for t in (-1, 1)}
    for lo, hi in ((-1, -1), (-1, 1), (1, 1)):
        for delta in range(1 if lo == hi else -2*V, 2*V+1):
            bits = masks[lo] & (masks[hi] >> delta if delta >= 0 else masks[hi] << -delta)
            gap = (hi-lo)*x+delta
            for k in range(1, 5):
                if gap % (8*k) not in (k, 7*k):
                    continue
                if k == 4:
                    if hi == -1:
                        continue
                    if lo != hi:
                        bits &= -1 << (V+(-delta)//2+1)
                if bits:
                    yield (lo, hi, delta, k), bits


def square_test(a, key, v):
    lo, hi, delta, k = key
    x = 1 << a
    q, rem = divmod((hi-lo)*x+delta, k)
    assert rem == 0
    left, right = k*x*x//4-q, k*x*x//4+q
    w = value(a, v, lo)-left*left
    assert w == value(a, v+delta, hi)-right*right
    return w


def active(bits):
    while bits:
        yield (bits & -bits).bit_length()-1-V
        bits &= bits-1


def controls():
    for a in (12, 13):
        direct_pairs(a, False)
        direct = direct_pairs(a, True)
        counts = Counter()
        for key, bits in groups(a % 2):
            counts[key[-1]] += bits.bit_count()
        assert [counts[k] for k in range(1, 5)] == direct
    for a in range(12, 17):
        hits = []
        for key, bits in groups(a % 2):
            anchor = square_test(a, key, 0)
            for v in active(bits):
                w = anchor+(v << (2*a))
                assert w >= 16 and w % 16 == 0
                if isqrt(w)**2 == w:
                    hits.append((*key, v, isqrt(w)))
        print("Repeated square controls", a, hits)
        assert len(hits) == [2, 1, 1, 2, 0][a-12]


def tables(key, levels):
    lo, hi, delta, k = key
    for period, tests in levels:
        prepared = []
        for p, powers, mask in tests:
            inv4 = pow(4, -1, p)
            if k % p:
                invk = pow(k, -1, p)
                quotient = None
            else:
                assert k == p == 3 and period % 6 == 0
                invk = 0
                quotient = tuple(((hi-lo)*pow(2, a, 9)+delta)//3 % 3 for a in range(6))
            prepared.append((p, powers, mask, inv4, invk, quotient))
        yield period, prepared


def shift(a, key, test):
    lo, hi, delta, k = key
    p, powers, _, inv4, invk, quotient = test
    x = powers[a]
    q = ((hi-lo)*x+delta)*invk if quotient is None else quotient[a % 6]
    h = k*inv4*x*x-q
    return (x*x+lo*x+(1-h*h)*powers[(-2*a) % len(powers)]-V) % p


def cleanup_steps(a, v, key, extra):
    lo, hi, delta, k = key
    for j, (p, powers, qr) in enumerate(extra, 1):
        x = powers[a % (p-1)]
        # Independent integer expression 16 k² times the common residual.
        w = (16-k*k)*k*k*x**4 + 8*k*k*x*x*((lo+hi)*x+2*v+delta)
        w += 16*(k*k-((hi-lo)*x+delta)**2)
        if not qr[w % p]:
            return j
    return 0


def certify():
    levels, cleanup = stages(prime_list(65535)[1:])
    print("Stages", [(n, len(primes)) for n, primes in levels])
    for parity in (0, 1):
        total = Counter()
        checked = 0
        for key, bits in groups(parity):
            total["initial"] += bits.bit_count()
            total["groups"] += 1
            cells = [(parity, bits)]
            old = 2
            for period, tests in tables(key, levels):
                if key[-1] == 3 and total["groups"] % 53 == 0:
                    a = 12+parity
                    anchor = square_test(a, key, 0)
                    for test in tests:
                        p, _, mask, *_ = test
                        start = shift(a, key, test)
                        for v in active(bits):
                            residue = (anchor+(v << (2*a))) % p
                            want = pow(residue, (p-1)//2, p) != p-1
                            assert (mask >> (start+v+V)) & 1 == want
                            checked += 1
                updated = []
                for residue, current in cells:
                    for a in range(residue, period, old):
                        keep = current
                        for test in tests:
                            keep &= test[2] >> shift(a, key, test)
                            if not keep:
                                break
                        if keep:
                            updated.append((a, keep))
                            total[period] += keep.bit_count()
                cells, old = updated, period
            for residue, keep in cells:
                first = LOW+(residue-LOW) % old
                for v in active(keep):
                    for a in range(first, HIGH+1, old):
                        steps = cleanup_steps(a, v, key, cleanup)
                        assert steps, ("unresolved", a, v, key)
                        total["max"] = max(total["max"], steps)
                        total["physical"] += 1
        assert checked and total["physical"]
        print("Parity, counts, Euler checks", parity, dict(total), checked)


def clipped_pairs(a):
    x = 1 << a
    r = x*x
    values = {c: v for c, _, v in panel(a)}
    m = r//16
    roots = [0]*m
    for h in range(m):
        roots[(h+4*h*h) % m] = h
    per_y = Counter()
    per_x = Counter()
    per_label = Counter()
    for w in range(1, (r+x-1)//4+1):
        h = roots[-w*w % m]
        y = 4*w
        for shift in range(-3, 3):
            odd = 1+8*(h+shift*m)
            quotient, rem = divmod(odd*odd+y*y-1, r)
            assert rem == 0
            if quotient-r in values:
                per_y[y] += 1
                per_x[abs(odd)] += 1
                per_label[quotient-r] += 1
    total = sum(per_label.values())
    marks = sum(n % 2 for n in per_label.values())
    assert (total, marks) == {8: (677, 105), 9: (657, 87)}[a]
    from_pairs = Counter()
    for (first, _, _), (last, _, _) in combinations(panel(a), 2):
        for k in range(1, 5):
            q, rem = divmod(last-first, k)
            if rem or q % 8 not in (1, 7):
                continue
            candidate = r*r+first*r+1-(k*r//4-q)**2
            if candidate > 0 and isqrt(candidate)**2 == candidate:
                from_pairs[isqrt(candidate)] += 1
    assert from_pairs == Counter({y: n*(n-1)//2 for y, n in per_y.items() if n > 1})
    print("Joint terminal, odd parity, common y and x", a, total, marks,
          dict(Counter(per_y.values())), dict(Counter(per_x.values())))


def miniature():
    a = 6
    x = 1 << a
    r = x*x
    labels = [value(a, v, t) for _, t, v in panel(a) if t == 1 and 1 <= v <= 63]
    for odd in (True, False):
        buckets = Counter()
        for n in labels:
            coords = range(1, isqrt(n-16)+1, 2) if odd else range(4, isqrt(n-1)+1, 4)
            for z in coords:
                remaining = n-z*z
                if not odd or remaining % 16 == 0:
                    buckets[remaining] += 1
        erase = sum(c-c % 2 for c in buckets.values())
        pairs = 0
        for low, high in combinations(labels, 2):
            if odd:
                for k in range(1, 5):
                    q, rem = divmod((high-low)//r, k)
                    pairs += rem == 0 and q % 8 in (1, 7) and low-(k*r//4-q)**2 >= 16
            else:
                gap = (high-low)//16
                for left in range(2, isqrt(gap)+1, 2):
                    right, rem = divmod(gap, left)
                    if rem == 0 and right > left and right % 2 == 0:
                        pairs += 4*(left+right)**2 < high
        assert pairs == sum(c*(c-1)//2 for c in buckets.values())
        assert (erase == 2*pairs) if odd else (erase < 2*pairs)
        print("Miniature odd leg, multiplicities, pairs, erased", odd,
              dict(sorted(Counter(buckets.values()).items())), pairs, erase)


def divisor_bound():
    ctx.prec = 100
    k = 23
    cost = sum((1+arb(1)/i)**k for i in range(1, 21))/(2*k*arb(2).log())
    assert (1+arb(1)/21)**k < 3 and cost < 263479
    assert 5*632*3*HIGH < 2**40
    for a in (LOW, HIGH):
        ceiling = (a+2+k-1)//k+263479
        print("Height, divisor bits, even relative saving below power", a,
              ceiling, ceiling+40-2*a)


if __name__ == "__main__":
    controls()
    certify()
    miniature()
    clipped_pairs(8)
    clipped_pairs(9)
    divisor_bound()
