"""Independent signed middle certificate from odd exponents and one row bit."""

from math import isqrt


K = 1 << 30
LIMIT = 2*K
R = 4*K
FIELDS = (2105, 2102, 2097, 2090, 2084, 2081, 2070, 2067, 2049, 2015, 2010)


def rounded(q, magnitude, error):
    return (LIMIT*q + magnitude*error)//R


def primitive_errors(q, depth):
    """Natural odd powers, up to sign. Inverting reverses this list."""
    n = 1 << depth
    g = next(x for x in range(2, q) if pow(x, q//2, q) == q-1)
    v = pow(g, (q-1)//(4*n), q)
    assert pow(v, 2*n, q) == q-1
    step = v*v % q
    residue = R*v % q
    errors = []
    for _ in range(n):
        errors.append(min(residue, q-residue))
        residue = residue*step % q
    assert residue == -R*v % q
    return errors


def fixed(errors, depth):
    n = len(errors)
    oriented = []
    for j in range(n):
        mirror = bool(j & (n//4))
        if depth in (4, 5):
            mirror ^= bool(j & 1)
        oriented.append(errors[n-1-j] if mirror else errors[j])
    return oriented


def advance(q, inputs, errors, depth, biased=False):
    plain = K//2 + 2*abs(q-K)
    pad = max(q-K, 2*(K-q))
    outputs = []
    for j, error in enumerate(errors):
        cap = inputs[j % len(inputs)]
        if depth % 2 and biased:
            value = q + pad + (cap*error+R-1)//R
        else:
            value = (plain if depth % 2 else cap) + rounded(q, cap, error)
        outputs.append(value)
    return outputs


def trace(q, errors, reset, biased=False):
    current = [q + rounded(q, q, q//2)]
    peaks = []
    for d, row in enumerate(errors, 1):
        current = advance(q, current, row, d, biased and d < 9)
        peaks.append(max(current))
        if d % reset == 0:
            current = [peaks[-1]]
    return peaks, current


def repair(q, errors, boundary):
    """Keep the row number across the transpose. Forget every register index."""
    maximum = max(boundary)
    row_caps = [max(boundary[j::512]) for j in range(512)]

    def pair(inputs):
        a = advance(q, inputs, errors[12], 13)
        b = advance(q, a, errors[13], 14)
        return a, b

    _, relaxed = pair([maximum])
    offending = [j for j, x in enumerate(relaxed) if x >= LIMIT]
    rows = {j % 512 for j in offending}
    if rows:
        assert len(rows) == len(offending)
        cap = max(row_caps[r] for r in rows)
        inputs = [cap if r in rows else maximum for r in range(512)]
        # Flipping the low physical row bit is an XOR of 256 after bit reversal.
        _, damaged = pair([inputs[r ^ 256] for r in range(512)])
        assert [j for j, x in enumerate(damaged) if x >= LIMIT] == offending
        labels = sorted(int(f"{r:09b}"[::-1], 2) for r in rows)
        print("Row labels", labels, "shared input cap", cap)
    else:
        inputs = [maximum]
    a, b = pair(inputs)
    c = advance(q, b, errors[14], 15)
    d = advance(q, c, errors[15], 16)
    peaks = [max(x) for x in (a, b, c, d)]
    assert max(peaks) < LIMIT
    print("Relaxed peak, failures, repaired peaks", max(relaxed), len(offending), *peaks)
    return peaks


def terminal(q, entry, divide):
    plain = K//2 + 2*abs(q-K)
    cap = plain + rounded(q, entry, q//2)
    assert cap < 3*K//2
    x = max(K//2, q-K//2, cap-q)
    z = rounded(q, x, q//2)
    total = max((i+1)*x*x + (7-i)*x*z for i in range(8))
    assert 2*x < LIMIT and total + LIMIT*q < 1 << 63
    raw = (total + LIMIT*q)//R
    if divide:
        assert max(plain + raw, 2*rounded(q, plain, q//2)) < LIMIT
        join = 3*plain
    else:
        assert raw < 3*K//2
        join = raw + max(K//2, q-K//2, raw-q)
    assert join < LIMIT
    return cap, x, raw, join


def audit():
    results = []
    for i, k in enumerate(FIELDS):
        q = (k << 19) + 1
        assert all(q % d for d in range(3, isqrt(q)+1, 2))
        uniform = [[q//2]]*16
        worst, _ = trace(q, uniform, 4)
        assert (max(worst) >= LIMIT) == (i < 2)
        if i < 2:
            natural = [primitive_errors(q, d) for d in range(1, 17)]
            free = [[max(a, b) for a, b in zip(row, reversed(row))] for row in natural]
            print("Field", k, "free orientation peaks by reset length")
            for period in (2, 4, 16):
                peaks, _ = trace(q, free, period)
                print(period, *peaks[9::2])
                assert (max(peaks) >= LIMIT) == (period < 16 or i == 0)
            errors = [fixed(row, d) for d, row in enumerate(natural, 1)]
            frozen, _ = trace(q, errors, 16)
            assert max(frozen) < LIMIT
            biased, _ = trace(q, errors[:8], 4, biased=True)
            columns, _ = trace(q, errors[:8], 4)
            assert max(biased + columns) < LIMIT and biased[-1] <= columns[-1]
            print("Biased and centered entry", biased[-1], columns[-1])
            middle = []
            boundary = [columns[-1]]
            for d in range(9, 13):
                boundary = advance(q, boundary, errors[d-1], d)
                middle.append(max(boundary))
            middle.extend(repair(q, errors, boundary))
            alt, _ = trace(q, uniform[:8], 4, biased=True)
            alt9 = advance(q, [alt[-1]], errors[8], 9)
            alt10 = advance(q, alt9, errors[9], 10)
            assert (max(alt10) >= LIMIT) == (i == 0)
            print("Uniform biased entry, depth ten", alt[-1], max(alt10))
        else:
            biased, _ = trace(q, uniform[:8], 4, biased=True)
            assert max(biased) < LIMIT and biased[-1] <= worst[7]
            middle = worst[8:]
        assert max(middle) < LIMIT
        results.append((*middle, *terminal(q, middle[-1], i < 6)))
    print("All fields, depths 9..17 and folded, raw, join", *map(max, zip(*results)))


if __name__ == "__main__":
    audit()
