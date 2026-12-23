"""Across-height separation and decoding of a supplied even Gaussian coordinate."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import isqrt, lcm
from random import Random
from time import process_time

import numpy as np

from prime_norm_window_wheel_quarticdyad import V, roots
from prime_norm_window_wheel_quarticgaussian import KNOWN, rows, value
from prime_norm_window_wheel_quarticthreeforms import LOW, HIGH, prime_list
from quadratic_section import solve_h


LABELS = frozenset(rows())
SIGNS = (-1, 1)
LADDER = (6, 12, 60, 180, 360, 2520)


def large_gaps():
    checked = 0
    for gap in (10, 11, 12, 16, 21, 40, 100, 1024):
        t = 1 << gap
        assert min(2*t-7, t*t//4-2*t) > 1434
        assert 7*t*t//4+2*t+1434 < 2*t*t-1
        assert 5+8*t+2868 < 2*t*t-1
        assert 8*t-3*t//8-2 > 2868
        assert 67*t*t//64+2*t+2868 < 2*t*t-1
        assert 35+16*t+91776 < 2*t*t-1
        assert t-1 > 478 and (t+1)*t//2+478 < t*t-1
        for r, ta, tb in product((-2, -1, 1, 2), SIGNS, SIGNS):
            k = 2*t*t+r
            mod = k if r % 2 else k//2
            period = 2*gap+(r % 2)
            assert pow(2, period, mod) == (-1 if r > 0 else 1) % mod
            # With arbitrary multiplier shifts bounded by V, the constant
            # term cannot bridge the circular distance to zero.
            residues = range(2*period) if gap <= 100 else (0, gap-1, gap, gap+1, period-1, period)
            for residue in residues:
                x = pow(2, residue, mod)
                diff = (t**4-1)*x*x+(tb*t**3-ta)*x
                if r % 2:
                    reduced = 3*x*x+(2*r*tb*t+4*ta)*x
                    assert (reduced+4*diff) % mod == 0
                    allowance = 6*V
                else:
                    reduced = (-(r//2)*tb*t-ta)*x
                    assert (reduced-diff) % mod == 0
                    allowance = 2*V
                assert min(reduced % mod, -reduced % mod) > allowance
                checked += 1
    assert 3*(HIGH-LOW)+12 <= LOW
    print("Large-gap modular comparisons", checked)


def initial(gap, k):
    t = 1 << gap
    odd = k//(k & -k)
    period = 2
    while pow(2, period, odd) != 1 % odd:
        period += 2
    bound = V*(t*t+1)
    data = []
    for a in range(period):
        x = pow(2, a+16*period, 8*k)
        for ta, tb in product(SIGNS, repeat=2):
            base = (t**4-1)*x*x+(tb*t**3-ta)*x
            for sign in SIGNS:
                first = (k*sign-base+bound) % (8*k)-bound
                for delta in range(first, bound+1, 8*k):
                    start = max(-V, -((V-delta)//(t*t)))
                    stop = min(V, (V+delta)//(t*t))
                    for vb in range(start, stop+1):
                        va = t*t*vb-delta
                        if (va, (-1)**a*ta) in LABELS and (vb, (-1)**(a+gap)*tb) in LABELS:
                            data.append((a, ta, tb, va, vb))
    return period, np.array(data, dtype=np.int64).reshape(-1, 5)


@cache
def tables(p):
    powers = np.array([pow(2, i, p) for i in range(p-1)], dtype=np.int64)
    qr = np.frombuffer(roots(p), dtype=np.uint8).astype(bool)
    return powers, qr


def filter_at(data, p, t, k):
    """Test the residual after dividing by R and using a modular coordinate."""
    powers, qr = tables(p)
    a, ta, tb, va, vb = data.T
    x = powers[a % (p-1)]
    r = x*x % p
    diff = (pow(t, 4, p)-1)*r+(pow(t, 3, p)*tb-ta)*x+(t*t % p)*vb-va
    odd = (k*pow(4, -1, p) % p)*r-pow(k, -1, p)*diff
    residue = (r+ta*x+va+(1-(odd % p)**2)*powers[(-2*a) % (p-1)]) % p
    return data[qr[residue]]


def lift(data, old, period, start=0):
    assert period % old == 0
    steps = np.arange(0, period, old, dtype=np.int64)
    out = np.repeat(data, len(steps), axis=0)
    out[:, 0] = start+(out[:, 0]-start) % old + np.tile(steps, len(data))
    return out


def check_small(data, gap, k):
    t = 1 << gap
    hits = []
    for a, ta, tb, va, vb in data.tolist():
        x = 1 << a
        diff = value(a+gap, vb, tb)-value(a, va, ta)
        q, rem = divmod(diff, k*x*x)
        assert rem == 0 and q % 8 in (1, 7)
        xa, xb = abs(k*x*x//4-q), k*x*x//4+q
        w = value(a, va, ta)-xa*xa
        assert w == value(a+gap, vb, tb)-xb*xb
        if w > 0 and isqrt(w)**2 == w:
            hits.append((a, gap, ta, tb, va, vb, xa, xb, isqrt(w)))
    return hits


def small_controls():
    """Join actual exponent residues, including before the periodic regime."""
    hits = []
    checks = 0
    for a in range(12, 22):
        for gap in range(1, 10):
            t = 1 << gap
            for k in range(2*t*t-2, 2*t*t+3):
                modulus = 8*k
                lower = defaultdict(list)
                for va, sa in LABELS:
                    ta = (-1)**a*sa
                    lower[((1 << (2*a))+(ta << a)+va) % modulus].append((ta, va))
                data = []
                for vb, sb in LABELS:
                    b = a+gap
                    tb = (-1)**b*sb
                    word = t*t*((1 << (2*b))+(tb << b)+vb)
                    for sign in SIGNS:
                        for ta, va in lower.get((word+sign*k) % modulus, ()):
                            data.append((a, ta, tb, va, vb))
                checks += len(data)
                hits.extend(check_small(np.array(data, dtype=np.int64), gap, k))
    print("Small direct lifts and joint ordinates", checks, hits)
    assert hits == [(13, 1, -1, -1, -238, 202, 67099481, 268426073, 832796)]


def short_gaps():
    primes = prime_list(1600)[1:]
    controls = []
    for gap in range(1, 10):
        t = 1 << gap
        counts = Counter()
        for k in range(2*t*t-2, 2*t*t+3):
            period, data = initial(gap, k)
            counts["initial"] += len(data)
            remaining = [p for p in primes if k % p]
            for step in LADDER:
                if not len(data):
                    break
                new = lcm(period, step)
                data = lift(data, period, new)
                period = new
                for p in remaining.copy():
                    if not len(data):
                        break
                    if pow(2, period, p) != 1:
                        continue
                    remaining.remove(p)
                    data = filter_at(data, p, t, k)
                counts[step] += len(data)
            if not len(data):
                continue
            if gap <= 4:
                small = lift(data, period, period, 12)
                controls.extend(check_small(small[small[:, 0] <= 21], gap, k))
            size = HIGH-gap-LOW+1
            data = lift(data, period, ((size+period-1)//period)*period, LOW)
            data = data[data[:, 0] <= HIGH-gap]
            counts["physical"] += len(data)
            for p in remaining:
                if not len(data):
                    break
                data = filter_at(data, p, t, k)
                counts["last"] = max(counts["last"], p)
            assert not len(data), (gap, k, data[:2])
        print("Short gap", gap, dict(counts))
        assert counts["initial"] == (301375, 126701, 44604, 14240, 5278, 3516, 1774, 560, 0)[gap-1]
    print("Small shared controls", controls)
    assert controls == [(13, 1, -1, -1, -238, 202, 67099481, 268426073, 832796)]


def common_root(square, high):
    """Lift h+4h²=−y²/16 and the inverse derivative, doubling precision."""
    target = -(square >> 4)
    h = target & 1
    inverse = 1
    precision = 1
    while precision < 2*high-4:
        precision = min(2*precision, 2*high-4)
        mask = (1 << precision)-1
        h = (h-inverse*((h+4*h*h-target) & mask)) & mask
        inverse = (inverse*(2-inverse*(1+8*h))) & mask
    return 1+8*h


def distance(root, a):
    half = 1 << (2*a-1)
    residue = root & (half-1)
    return min(residue, half-residue)


def search(low, high, predicate):
    """First passing exponent for an increasing predicate, high+1 if none."""
    right = high+1
    while low < right:
        middle = (low+right)//2
        if predicate(middle):
            right = middle
        else:
            low = middle+1
    return low


def near_heights(total, d, low, high, width):
    def upper(a):
        return ((1 << a)+2*d+width) << (2*a)

    def allowed(a):
        lower_bound = (abs((1 << a)-2*d)-width) << (2*a)
        return lower_bound <= total <= upper(a)

    middle = d.bit_length()
    candidates = []
    for start, end in ((low, min(middle-1, high)), (max(middle+1, low), high)):
        if start > end:
            continue
        a = search(start, end, lambda j: upper(j) >= total)
        if a <= end and allowed(a):
            candidates.append(a)
    if low <= middle <= high and allowed(middle):
        candidates.append(middle)
    return sorted(candidates)


def far_heights(square, root, low, high):
    def leading(a):
        return 2*a+distance(root, a).bit_length()-1

    minimum = (47*square).bit_length()-8
    a = search(low, high, lambda j: leading(j) >= minimum)
    out = []
    if a <= high and square <= 1 << (4*a-2) and 16 << leading(a) < 11*square:
        out.append(a)
    edge = ((square.bit_length()-1)//2+1)//2
    if low <= edge <= high and square > 1 << (4*edge-2):
        out.append(edge)
    return sorted(out)


def labels_at(a, d, total, width, edge):
    x = 1 << a
    r = x*x
    if total % r:
        return
    high_word = total >> (2*a)
    candidates = [(r-d, high_word-2*d), (r+d, high_word+2*d)]
    if edge:
        candidates.extend(((d, high_word-r), (r//2-d, high_word-3*r//4-d),
                           (r//2+d, high_word-3*r//4+d)))
    for odd, c in candidates:
        t = 1 if c > 0 else -1
        v = c-t*x
        if abs(v) <= width and (v, (-1)**a*t) in LABELS:
            yield a, v, t, odd


def decode(y, low, high, width=V):
    assert low >= 7 and low <= high and 3*high+4 <= 4*low
    assert 0 < width < 1 << (low-4)
    assert y > 0 and y % 4 == 0
    if y > (1 << (2*high))+(1 << high):
        return [], []
    square = y*y
    root = common_root(square, high)
    near = square <= (4 << (3*high))
    if near:
        d = distance(root, low)
        total = d*d+square-1
        heights = near_heights(total, d, low, high, width)
    else:
        heights = far_heights(square, root, low, high)
    assert len(heights) <= 2
    out = []
    for a in heights:
        if not near:
            d = distance(root, a)
            total = d*d+square-1
        edge = square > 1 << (4*a-2)
        out.extend(labels_at(a, d, total, width, edge))
    return sorted(out), heights


def dense(low, width):
    high = low+1
    bound = (1 << (2*high))+(1 << high)
    squares = {y*y: y for y in range(4, bound+1, 4)}
    expected = defaultdict(list)
    for a in (low, high):
        for v, s in rows():
            if abs(v) > width:
                continue
            t = (-1)**a*s
            n = value(a, v, t)
            for odd in range(1, isqrt(n)+1, 2):
                y = squares.get(n-odd*odd)
                if y:
                    expected[y].append((a, v, t, odd))
    counts = Counter()
    hits = Counter()
    for y in squares.values():
        result, heights = decode(y, low, high, width)
        assert result == sorted(expected.get(y, ())), (low, y, heights, result, expected.get(y))
        counts[len(heights)] += 1
        for a, v, t, odd in result:
            assert odd*odd+y*y == value(a, v, t)
            hits["total"] += 1
            hits["edge"] += y > 1 << (2*a-1)
            hits["positive"] += odd > 1 << (2*a)
            hits["second"] += heights[-1] == a and len(heights) == 2
    print("All supplied ordinates, strip, choices, hits", low, dict(counts), dict(hits))


def all_heights(y, low, high):
    """Independent root lift, then literal signed x enumeration at every height."""
    root = 1+8*solve_h(y//4, 4, 0, 1 << (2*high-4))
    square = y*y
    out = []
    for a in range(low, high+1):
        x = 1 << a
        r = x*x
        step = r//2
        for odd in range(-r-x+(root+r+x) % step, r+x+1, step):
            c, rem = divmod(square+odd*odd-1, r)
            assert rem == 0
            for t in SIGNS:
                v = c-r-t*x
                if (v, (-1)**a*t) in LABELS:
                    out.append((a, v, t, abs(odd)))
    return sorted(out)


def matched_scan(y, low, high):
    if y > (1 << (2*high))+(1 << high):
        return []
    square = y*y
    root = common_root(square, high)
    out = []
    for a in range(max(low, (y.bit_length()-1)//2), high+1):
        if y > (1 << (2*a))+(1 << a):
            continue
        d = distance(root, a)
        out.extend(labels_at(a, d, d*d+square-1, V, square > 1 << (4*a-2)))
    return sorted(out)


def matched_timing(cases, reference):
    def narrow(y, low, high):
        return decode(y, low, high)[0]

    for method in (matched_scan, narrow, narrow, matched_scan,
                   narrow, matched_scan, matched_scan, narrow):
        start = process_time()
        actual = [method(*case) for case in cases]
        elapsed = process_time()-start
        assert actual == reference
        print("Matched", len(cases), method.__name__, f"{elapsed:.8f}")


def long_controls():
    # A near-height interval can pass while the total is half a unit off.
    assert decode(528, 7, 8, 7) == ([], [8])
    assert (528**2+127**2-1) % 65536 == 32768
    supplied = [832796, 32704, 266240, 745472, 203156]
    cases = [(y, 12, 14) for y in supplied]
    cases.extend((y, 60, 75) for _, _, _, y in KNOWN)
    expected = [all_heights(*case) for case in cases]
    for y in supplied:
        found, heights = decode(y, 12, 14)
        assert found == all_heights(y, 12, 14)
        if y == 832796:
            assert len(found) == 2 and heights == [13, 14]
        print("Planted", y, heights, found)
    for v, t, odd, y in KNOWN:
        found, _ = decode(y, 60, 75)
        assert found == all_heights(y, 60, 75) and (70, v, t, odd) in found
    low, high = 410, 545
    inputs = set()
    for a in (low, low+1, (low+high)//2, high-1, high):
        for center in (1 << (2*a-1), 1 << (2*a), (1 << (2*a))+(1 << a),
                       isqrt(4 << (3*a))):
            for offset in (-8, -4, 0, 4, 8):
                inputs.add(center-center % 4+offset)
    rng = Random(433434)
    for _ in range(128):
        inputs.add(4*(1+rng.getrandbits(rng.randrange(low//2, 2*high-1))))
    order = sorted(inputs)
    start = process_time()
    reference = [all_heights(y, low, high) for y in order]
    elapsed = process_time()-start
    start = process_time()
    actual = [decode(y, low, high) for y in order]
    fast = process_time()-start
    assert reference == [hit for hit, _ in actual]
    print("Long strip, counts, scan and decode CPU", len(order),
          dict(Counter(len(h) for _, h in actual)), elapsed, fast)
    cases.extend((y, low, high) for y in order)
    matched_timing(cases, expected+reference)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--decoder", action="store_true", help="Run just the long and matched checks")
    if parser.parse_args().decoder:
        long_controls()
    else:
        dense(7, 7)
        dense(8, 15)
        long_controls()
        large_gaps()
        short_gaps()
        small_controls()
