"""Independent signed bounds, mask search and literal checks for the octet half fold."""

from pathlib import Path
from random import Random
import re


R = 1 << 32
K = R//4
LIMIT = R//2
N = 1 << 21
MASK = 0xf8
INDICES = (0, 1, 2, 3, 36, 69, 78, 100, 3027, 91843, 131070, 131071)


def fields():
    header = Path(__file__).with_name("gfn_oriented.cuh").read_text()
    primes = tuple(int(a)*N+1 for a in re.findall(r"(\d+)\*n\+1", header))
    assert len(set(primes)) == len(primes) == 11
    return primes


def terminal_bound(q):
    """Propagate the fixed alternating schedule from the signed input through the split."""
    # On each interval [d*K,(d+1)*K) the full fold subtracts d*q.
    pad = max(q-K, 2*(K-q))
    for d in range(-2, 2):
        assert -pad <= d*K-d*q < (d+1)*K-d*q <= q+pad
    magnitude = q
    for depth in range(18):
        # A negative lift on [-M,M] lies in [q-M,M] for M >= q.
        cheap = depth == 0 or (depth < 17 and depth % 2 == 1)
        plain = magnitude if cheap else q+pad
        # V(b) lies in [-error,q+error] since |R*w-q*t| <= floor(q/2).
        error = (magnitude*(q//2)+R-1)//R
        magnitude = plain+error
        assert q <= magnitude < LIMIT
    assert magnitude < 3*K//2
    return magnitude


def folded_bound(magnitude, q):
    """Both endpoints of every occupied bin, including the tie at -K/2."""
    assert magnitude < 3*K//2
    peak = 0
    for d in (-1, 0, 1):
        lo = max(-magnitude, d*K-K//2)
        hi = min(magnitude, d*K+K//2-1)
        if lo <= hi:
            peak = max(peak, abs(lo-d*q), abs(hi-d*q))
    assert peak <= max(K//2, q-K//2, magnitude-q)
    return peak


def raw_bounds(q, loose, mask):
    """Bound all ordered products by magnitude, independent of the packed row code."""
    x = [loose if mask & (1 << i) else q//2 for i in range(8)]
    assert 2*max(x) < LIMIT
    # Round the product to nearest with quotient approximation error <= floor(q/2)/R.
    z = [(LIMIT*q+value*(q//2))//R for value in x]
    assert max(z) < LIMIT
    totals = [0]*8
    for i in range(8):
        for j in range(8):
            small, large = sorted((i, j))
            second = z[large] if i+j >= 8 else x[large]
            totals[(i+j) % 8] += x[small]*second
    assert max(totals) < 1 << 63
    # Raw output equals (total-c*q)/R, with signed correction c.
    assert q*(2-q) % R == 1
    raw = [(total+LIMIT*q)//R for total in totals]
    assert max(raw) < LIMIT
    return raw


def mask_search(primes):
    """Use all eight negative input folds. Allow each output its own exact fallback."""
    margins = [[LIMIT]*8 for _ in range(256)]
    bounds = {}
    for q in primes:
        magnitude = terminal_bound(q)
        loose = folded_bound(magnitude, q)
        negative = raw_bounds(q, loose, 0xff)
        corrected = [folded_bound(value, q) for value in negative]
        assert 2*max(negative) < 3*q
        for mask in range(256):
            positive = raw_bounds(q, loose, mask)
            for k, value in enumerate(positive):
                assert value+q//2 < LIMIT
                margins[mask][k] = min(margins[mask][k], LIMIT-value-corrected[k])
        bounds[q] = magnitude
    scores = [8+mask.bit_count()+sum(gap > 0 for gap in row)
              for mask, row in enumerate(margins)]
    assert max(scores) == scores[MASK] == 21 and min(margins[MASK]) > 0
    print("Terminal input peak, shift margin", max(bounds.values()), 3*K//2-max(bounds.values()))
    print("Masks, maximal folds, ties", len(scores), max(scores), scores.count(max(scores)))
    print("Join margins", hex(MASK), *margins[MASK])
    print("All-fold minimum margin", min(margins[0xff]))
    return bounds


def signed(value):
    return (value+LIMIT) % R-LIMIT


def half_fold(value, q):
    assert -LIMIT <= value+K//2 < LIMIT
    result = value-q*((value+K//2) >> 30)
    assert signed(result) == result
    return result


def center(value, q):
    return (value+q//2) % q-q//2


def encode(value, q):
    w = center(value, q)
    t = (R*w+q//2)//q
    assert signed(t) == t and (t*q+LIMIT)//R == w
    return w, t


def terminal_root(q, index):
    for seed in range(2, q):
        root = pow(seed, (q-1)//N, q)
        if pow(root, N//2, q) == q-1:
            exponent = 4*(1+2*int(f"{index:017b}"[::-1], 2))
            return encode(pow(root, exponent, q), q)
    raise ValueError("missing root")


def square(raw, sign, mask, root, q):
    """Evaluate the signed triangular product and check against a literal convolution."""
    w, t = root
    x = [half_fold(value, q) if mask & (1 << i) else center(value, q)
         for i, value in enumerate(raw)]
    z = {j: signed(sign*x[j]*w-q*((sign*x[j]*t+LIMIT)//R)) for j in range(4, 8)}
    outputs = []
    peak = 0
    for k in range(8):
        total = 0
        for i in range(8):
            j = (k-i) % 8
            if i <= j:
                first = x[i] if i == j else 2*x[i]
                assert signed(first) == first
                total += first*(z[j] if i+j >= 8 else x[j])
                peak = max(peak, abs(total))
        assert peak < 1 << 63
        correction = signed(total*(2-q))
        actual = (total >> 32)-((correction*q) >> 32)
        assert signed(actual) == actual and R*actual == total-correction*q
        expected = sum(raw[i]*raw[(k-i) % 8]*(sign*w if i > k else 1) for i in range(8))
        assert (R*actual-expected) % q == 0
        outputs.append(actual)
    return outputs, peak


def samples(magnitude, q, rng):
    h = q//2
    edges = (-magnitude, -h-1, -h, -K//2-1, -K//2, -K//2+1, -1, 0, 1,
             K//2-1, K//2, K//2+1, h, h+1, magnitude)
    for value in edges:
        yield [value]*16
        yield [value, -value]*8
    for _ in range(8):
        yield [rng.randint(-magnitude, magnitude) for _ in range(16)]


def replay(bounds):
    rng = Random(202612212342)
    vectors = peak_partial = peak_raw = peak_join = 0
    for q, magnitude in bounds.items():
        for index in INDICES:
            root = terminal_root(q, index)
            inverse, quotient = encode(pow(root[0], -1, q), q)
            for values in samples(magnitude, q, rng):
                positive, left = square(values[:8], 1, MASK, root, q)
                negative, right = square(values[8:], -1, 0xff, root, q)
                peak_partial = max(peak_partial, left, right)
                peak_raw = max(peak_raw, max(map(abs, positive+negative)))
                for a, raw in zip(positive, negative, strict=True):
                    b = half_fold(raw, q)
                    total, delta = a+b, a-b
                    peak_join = max(peak_join, abs(total), abs(delta))
                    assert peak_join < LIMIT
                    plain = signed(total-q*(total >> 30))
                    weighted = signed(delta*inverse-q*((delta*quotient) >> 32))
                    assert -q < 8*plain < 9*q and -q < 4*weighted < 5*q
                    assert (plain-a-raw) % q == (weighted*root[0]-a+raw) % q == 0
                vectors += 1
    print("Physical roots, vectors, sibling words, joins", len(bounds)*len(INDICES),
          vectors, 16*vectors, 8*vectors)
    print("Observed partial, raw and join peaks", peak_partial, peak_raw, peak_join)


def damage_checks(q):
    """Two repeated final split inputs at the first physical root break cheaper variants."""
    root = terminal_root(q, 0)
    w, t = root
    assert root == (-472837637, -1658170342)
    for a, b, mask, overflow in ((612368388, 171172381, 0xff, 2181562272),
                                 (612368336, 260931048, MASK, 2183640765)):
        x, y = a-q*(a >> 30), b*w-q*((b*t) >> 32)
        plus, minus = [x+y-q]*8, [x-y]*8
        positive, _ = square(plus, 1, mask, root, q)
        negative, _ = square(minus, -1, 0xff, root, q)
        raw = negative[7]
        damaged = positive[7]-half_fold(raw, q) if mask == 0xff else positive[7]+raw
        assert damaged == overflow and signed(damaged) % q != damaged % q
        repaired, _ = square(plus, 1, MASK, root, q)
        assert abs(repaired[7])+abs(half_fold(raw, q)) < LIMIT
        print("Overflow with", "all half folds" if mask == 0xff else "raw negative", damaged)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed arithmetic checks")
    moduli = fields()
    replay(mask_search(moduli))
    damage_checks(moduli[0])
