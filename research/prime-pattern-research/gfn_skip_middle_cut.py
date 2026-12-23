"""Check half-scaled odd octet rows and the delayed factor of two."""

from random import Random

from gfn_skip_layers import FIELDS, K, ORDER, R, half, layers


def root(q, order):
    seed = next(g for g in range(2, 128) if pow(g, q//2, q) == q-1)
    w = pow(seed, (q-1)//order, q)
    assert pow(w, order//2, q) == q-1
    return w


def ranges():
    peaks = []
    for q in FIELDS:
        x = half.folded_bound(layers(q, False)[-1], q)
        z = (q*(R//2)+x*(q//2))//R
        assert 2*x < R//2 and z < R//2
        original = half.raw_bounds(q, x, 0xff)
        for k in range(8):
            # Each odd row has four unordered pairs, all off the diagonal.
            bound = ((k+1)*x*x+(7-k)*x*z)//(1+(k & 1))
            cap = (bound+q*(R//2))//R
            assert bound < 1 << 63 and cap < R//2
            if k % 2 == 0:
                assert cap == original[k]
                join = cap+half.folded_bound(cap, q)
            else:
                join = 2*cap
            assert join < R//2
            peaks.append((k % 2, bound, cap, join))
    for parity in (0, 1):
        rows = [row[1:] for row in peaks if row[0] == parity]
        print("Parity, peak partial, raw, join", parity, *map(max, zip(*rows)))


def times(x, root_value, q, rounded):
    w, t = half.encode(root_value, q)
    assert abs(x) < R//2
    numerator = x*t+(R//2 if rounded else 0)
    assert abs(numerator) < 1 << 63
    y = x*w-q*(numerator//R)
    assert abs(y) < R//2
    return y


def octet(values, sign, w, q, cut=True):
    """Replay the signed triangular terms against an ordered dense product."""
    x = [half.half_fold(v, q) for v in values]
    z = {j: times(sign*x[j], w, q, True) for j in range(4, 8)}
    sums = [0]*8
    for i in range(8):
        for j in range(i, 8):
            k = (i+j) % 8
            first = x[i] if i == j or (cut and k % 2) else 2*x[i]
            assert abs(first) < R//2
            sums[k] += first*(z[j] if i+j >= 8 else x[j])
            assert abs(sums[k]) < 1 << 63
    out = []
    for k, value in enumerate(sums):
        correction = half.signed(value*(2-q))
        actual = (value >> 32)-((correction*q) >> 32)
        assert R*actual == value-correction*q and abs(actual) < R//2
        dense = sum(values[i]*values[(k-i) % 8]*(sign*w if i > k else 1)
                    for i in range(8))
        scale = 2 if cut and k % 2 else 1
        assert (scale*R*actual-dense) % q == 0
        out.append(actual)
    return out


def terminal(left, right, w, q):
    a = octet(left, 1, w, q)
    b = octet(right, -1, w, q)
    plain, weighted = [], []
    inverse = pow(w, -1, q)
    for k in range(8):
        y = b[k] if k % 2 else half.half_fold(b[k], q)
        total, delta = a[k]+y, a[k]-y
        assert max(abs(total), abs(delta)) < R//2
        plain.append(total-(total//K)*q)
        weighted.append(times(delta, inverse, q, False))
    return plain+weighted


def split(values, w, q):
    plain = [x-(x//K)*q for x in values[:8]]
    weighted = [times(y, w, q, False) for y in values[8:]]
    return ([x+y-q for x, y in zip(plain, weighted)],
            [x-y for x, y in zip(plain, weighted)])


def square32(data, q):
    """Two levels in X^32+1, compensating only at the final butterfly."""
    w = root(q, 8)
    first = [times(x, w*w, q, True) for x in data[16:]]
    parts = []
    for sign, z in ((1, w), (-1, w**3)):
        child = [x+sign*y for x, y in zip(data[:16], first)]
        parts.append(terminal(*split(child, z, q), z, q))
    good, damaged = [], []
    for upper in (False, True):
        for i, (a, b) in enumerate(zip(*parts)):
            x = b-a if upper else a+b-q
            base = K*(w*w if upper else 1)  # R/4 cancels two levels and finish.
            good.append(times(x, base*(1+i % 2), q, True) % q)
            damaged.append(times(x, base, q, True) % q)
    return good, damaged


def replay():
    rng = Random(517710)
    samples = words = faults = 0
    for q in FIELDS:
        magnitude = layers(q, False)[-1]
        w = root(q, ORDER)
        for index in half.INDICES:
            exponent = 1+2*int(f"{index:017b}"[::-1], 2)
            z = pow(w, exponent, q)
            for values in half.samples(magnitude, q, rng):
                terminal(values[:8], values[8:], z, q)
                samples += 1
        for _ in range(12):
            data = [rng.randint(-q, q) for _ in range(32)]
            direct = [0]*32
            for i, x in enumerate(data):
                for j, y in enumerate(data):
                    direct[(i+j) % 32] += x*y if i+j < 32 else -x*y
            good, bad = square32(data, q)
            assert good == [x % q for x in direct]
            assert bad[::2] == good[::2] and bad[1::2] != good[1::2]
            words += len(good)
            faults += 1
    print("Physical sibling pairs, dense words, joins", samples, samples*16, samples*8)
    print("Negacyclic words, missing compensations caught", words, faults)


def damage():
    """Full-scale raw sums overflow on each row even with a legal local split."""
    q = FIELDS[0]
    w = root(q, ORDER)
    assert w == 356961072
    witnesses = ((-14938972, -21927860), (-14940759, -367966346),
                 (-14941614, 44025445), (-14941903, -541700908),
                 (-14941838, -89013238), (-14941696, -18325497),
                 (-14942175, -375809087), (-14942181, -356768271))
    damaged = []
    for k, (x, y) in enumerate(witnesses):
        assert max(abs(x), abs(y)) <= q//2
        left, right = split([x]*8+[y]*8, w, q)
        a = octet(left, 1, w, q, False)
        b = octet(right, -1, w, q, False)
        raw = a[k]+b[k]
        assert raw >= R//2 and half.signed(raw) % q != raw % q
        damaged.append(raw)
        terminal(left, right, w, q)
    print("Unscaled sums without correction", *damaged)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed arithmetic checks")
    ranges()
    replay()
    damage()
