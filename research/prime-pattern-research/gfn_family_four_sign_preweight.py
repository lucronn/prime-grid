"""Fold the signed octet filter through a tunable number of transform layers."""

from random import Random

import numpy as np

from gfn_family_four_sign_host import FIELDS, LABELS
from gfn_family_four_sign_units import grid, sign_action


def roots(m, q):
    """Each parent value has children w and -w in transform order."""
    for a in range(2, q):
        g = pow(a, (q-1)//(2*m), q)
        if pow(g, m, q) == q-1:
            break
    assert pow(g, m, q) == q-1
    exponents = [m]
    stages = []
    while len(exponents) < m:
        stages.append([pow(g, e//2, q) for e in exponents])
        exponents = [child for e in exponents for child in (e//2, e//2+m)]
    return stages


def layers(data, stages, weights, depth, q, inverse):
    """Only the first span positions in each active half change twiddles."""
    n = len(data)
    span = n//(4 << depth)
    order = range(len(stages))
    for level in reversed(order) if inverse else order:
        groups = 1 << level
        half = n//(2*groups)
        if level == (1 if inverse else 2):
            for quarter, row in enumerate(weights):
                start = quarter*(n//4)
                for i in range(span):
                    data[start+i] = data[start+i]*row[i % 8] % q
        for group, root in enumerate(stages[level]):
            w = pow(root, -1, q) if inverse else root
            start = 2*half*group
            cut = span if 2 <= level < 2+depth else 0
            if cut:
                row = weights[4*group//groups]
                adjusted = [w*factor % q for factor in row]
            for i in range(half):
                factor = adjusted[i % 8] if i < cut else w
                lo = start+i
                hi = lo+half
                a, b = data[lo], data[hi]
                if inverse:
                    data[lo], data[hi] = (a+b) % q, factor*(a-b) % q
                else:
                    data[lo], data[hi] = (a+factor*b) % q, (a-factor*b) % q


def terminal(values, t, delta, q, fault):
    eighth = pow(delta, 8, q)
    assert t != eighth
    wrap = t if not delta or fault == "wrap" else t*pow(eighth, -1, q) % q
    square = [0]*16
    for i, a in enumerate(values):
        for j, b in enumerate(values):
            square[i+j] += a*b
    u = [(square[i]+wrap*square[i+8]) % q for i in range(8)]
    if not delta:
        return u
    factor = t*pow(t-eighth, -1, q) % q
    result = [factor*sum(u) % q]
    for term in u[:7]:
        result.append((result[-1]-term) % q)
    return result


def filtered(data, q, a, b, sign, k, depth, fault=None):
    m = len(data)//8
    stages = roots(m, q)
    assert 0 <= depth <= len(stages)-2
    delta, left, right = [], [], []
    for start in range(0, m//2, m//8):
        orientations = {(pow(t, m//4, q)-pow(t, 3*m//4, q)) % q
                        for t in stages[-1][start:start+m//8]}
        assert len(orientations) == 1
        w = orientations.pop()
        assert w*w % q == 2
        d = (a+sign*b*w) % q
        delta.extend([d]*(m//4))
        scale = pow(sign*w-1, k, q)
        left.append([pow(d or 1, i, q) for i in range(8)])
        right.append([scale*pow(d or 1, -i, q) % q for i in range(8)])
    if fault == "forward":
        left = [[1]*8]*4
    if fault == "inverse":
        right = [[1]*8]*4
    work = data.copy()
    layers(work, stages, left, depth, q, False)
    for j, d in enumerate(delta):
        t = stages[-1][j//2]
        if j % 2:
            t = q-t
        work[8*j:8*j+8] = terminal(work[8*j:8*j+8], t, d, q, fault)
    layers(work, stages, right, depth, q, True)
    normal = pow(m, -1, q)
    return [v*normal % q for v in work]


def reference(data, q, sign, k):
    """Schoolbook negacyclic square and literal signed unit in coefficient order."""
    n = len(data)
    assert n*max(map(abs, data))**2 < 2**63
    product = np.convolve(np.array(data, dtype=np.int64), data).tolist()+[0]
    raw = [product[i]-product[n+i] for i in range(n)]
    for _ in range(k):
        raw = sign_action(raw, -1, sign)
    return [v % q for v in raw]


def valid(out, raw, q, a, b, sign):
    # Check (J-Delta)K = J*C exactly, avoiding terminal division.
    difference = [x-y for x, y in zip(out, raw, strict=True)]
    rotated = [-difference[-1], *difference[:-1]]
    product = sign_action(out, a, sign*b)
    return all((x-y) % q == 0 for x, y in zip(rotated, product, strict=True))


def prices():
    n = 1 << 21
    m = n//8
    print("Depth, standalone products, changed twiddle bytes, modular saved over five, wide saved")
    for depth in (0, 4, 8, 12, 16):
        extra = 15*m//2**depth
        twiddles = 4*(2**depth-1)*15
        print(depth, extra, 8*twiddles, 5*(7*m-extra), 5*7*m)
    assert 8*(1_104_000_000-1)**2 < 2**64
    assert 8*(1_104_000_000-1) < 2**34


def main():
    rng = Random(202612236)
    checks = words = faults = zeros = 0
    for q in FIELDS[:5]:
        for x, y, k, _ in LABELS:
            a, b = grid.eighth(x, y)
            for n in (64, 256):
                data = [rng.randrange(-10**8, 10**8) for _ in range(n)]
                for sign in (-1, 1):
                    raw = reference(data, q, sign, k)
                    maximum = (n//32).bit_length()-1
                    for depth in range(maximum+1):
                        out = filtered(data, q, a, b, sign, k, depth)
                        assert valid(out, raw, q, a, b, sign)
                        checks += 1
                        words += n
                    for fault in ("forward", "inverse", "wrap"):
                        wrong = filtered(data, q, a, b, sign, k, maximum, fault)
                        assert not valid(wrong, raw, q, a, b, sign)
                        faults += 1
        # Force exactly one zero orientation, with delta=1 on the other half.
        w = roots(8, q)[-1][0]
        w = (w**2-w**6) % q
        a, b = pow(2, -1, q), pow(2*w, -1, q)
        data = [rng.randrange(-10**8, 10**8) for _ in range(256)]
        for sign in (-1, 1):
            raw = reference(data, q, sign, 2)
            out = filtered(data, q, a, b, sign, 2, 2)
            assert valid(out, raw, q, a, b, sign)
            zeros += 1
    x, y, k, _ = LABELS[4]
    a, b = grid.eighth(x, y)
    data = [rng.randrange(-10**6, 10**6) for _ in range(8192)]
    for sign in (-1, 1):
        q = FIELDS[0]
        raw = reference(data, q, sign, k)
        for depth in (0, 4, 8):
            out = filtered(data, q, a, b, sign, k, depth)
            assert valid(out, raw, q, a, b, sign)
            checks += 1
            words += len(data)
    print("Cases, checked coefficients, rejected faults, zero-delta cases", checks, words, faults, zeros)
    prices()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with checks enabled")
    main()
