"""Coupled exact-output and carried-digit obstructions on full balanced boxes."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import isqrt, prod
from random import Random

from prime_norm_window_wheel_nativefold import R, fold, split
from prime_norm_window_wheel_unitfold import N, channels


def isolate(n, b, s, halo=False):
    delta = b+(b-s)%2
    if halo:
        assert s % 2 == 0
        pairs = [(s//2+2*b*(i+1), s//2-2*b*(i+1)+i%b) for i in range(3*b)]
    else:
        pairs = [((s+delta)//2+i*b, (s-delta)//2-i*b+i%b) for i in range(3*b)]
    sites = [j % n for pair in pairs for j in pair]
    assert len(set(sites)) == 6*b
    hits = Counter()
    for i, j in combinations_with_replacement(range(6*b), 2):
        position = (sites[i]+sites[j]-s) % n
        if position < b:
            assert i % 2 == 0 and j == i+1
            hits[position] += 1
        elif halo:
            assert 2*b <= position < n-b
    assert hits == Counter({i: 3 for i in range(b)})
    if halo:
        assert not any(s-b <= p < s+2*b for p in sites)


def general():
    cases = 0
    for b in range(1, 11):
        for n in (6*b*b+1, 6*b*b+2):
            for s in (0, 1, n//2, n-1):
                isolate(n, b, s)
                cases += 1
        n = 48*b*b
        isolate(n, b, n//2, True)
        cases += 1
    isolate(N, 256, N//2, True)
    assert 6*724**2+1 <= N < 6*725**2+1
    x = 2**51-1
    assert 2*x*x < 2**103 and 32*(2**103)**8 == 2**829
    # log(2) < .694, so 1+log(x) < 36.394.
    assert (1000*x*x)**3 > 2**290*36394**3
    assert 1499*((2**829-5)//24+1) < 2**(2048-1213)
    print("isolated geometries, record deficit", cases+1, (290-258)*256)


def exponent(j, n, r):
    return (r*j+n-1)//n


def signed_pair(value, t):
    low = (-value+t//2) % t-t//2
    high = (-value-low)//t
    assert -t//2 <= high < t//2
    return low, high


def input_box(b, r, data, fault=None):
    n = 48*b
    t = 1 << (r//n-1)
    digits = {}
    for i in range(8):
        column, bit = divmod(i, 2)
        d = (i%4+1)*(1 if fault == "spacing" else 2)*b+(i//4)*(n//4)
        p = n//4+d+(column % 2)*n
        q = (n//4-d) % n+(column//2)*n
        if fault == "wrap" and column == 3:
            q -= n
        assert p not in digits
        digits[p] = -t if bit else -1
        for j, values in enumerate(data):
            v = signed_pair(values[column], t)[bit]
            offset = q+j
            assert offset not in digits
            weight = 1 << (exponent(p, n, r)+exponent(offset, n, r)
                           -exponent(p+offset, n, r))
            digits[offset] = v if fault == "weight" else (2//weight)*v
    for j, v in digits.items():
        h = 1 << (exponent(j+1, n, r)-exponent(j, n, r)-1)
        assert 0 <= j < 2*n and -h <= v < h
    return {j: v for j, v in digits.items() if v}


def raw_columns(digits, n, r):
    raw = Counter()
    for (i, a), (j, b) in combinations_with_replacement(digits.items(), 2):
        index = i+j
        shift = exponent(i, n, r)+exponent(j, n, r)-exponent(index, n, r)
        raw[index] += (1 if i == j else 2)*(a*b << shift)
    return raw


def window(raw, b):
    n = 48*b
    return [tuple(raw[n//2+j+c*n] for c in range(4)) for j in range(-b, 2*b)]


def geometry():
    rng = Random(20261220355)
    stats = Counter()
    for b in (1, 2, 5, 9):
        n = 48*b
        for r in (5*n, 5*n+1, 6*n-1, 5*n+n//3):
            t = 1 << (r//n-1)
            lo, hi = -(t+1)*(t//2-1), (t+1)*(t//2)
            assert hi-lo+1 == t*t
            assert all(-a-t*z == v for v in range(lo, hi+1)
                       for a, z in [signed_pair(v, t)])
            inputs = [[(v,)*4]*b for v in (lo, 0, hi)]
            inputs += [[tuple(int((j, k) == (index, col)) for k in range(4))
                        for j in range(b)] for index, col in product(range(b), range(4))]
            inputs.append([tuple(rng.randint(lo, hi) for _ in range(4)) for _ in range(b)])
            for data in inputs:
                zeros = [(0,)*4]*b
                goal = zeros+[tuple(4*x for x in row) for row in data]+zeros
                for fault in (None, "spacing", "wrap", "weight"):
                    digits = input_box(b, r, data, fault)
                    actual = window(raw_columns(digits, n, r), b)
                    if not fault:
                        assert actual == goal
                        assert all(not n//2-b <= j%n < n//2+2*b for j in digits)
                        stats["correct"] += 1
                    elif actual != goal:
                        stats[fault] += 1
    assert min(stats.values()) > 0
    print("box checks", dict(stats))


def pass_digits(values, widths, cuts):
    out = []
    carry = 0
    records = []
    for j, (coefficient, width) in enumerate(zip(values, widths)):
        if j in cuts:
            records.append(carry)
        high = (coefficient+carry+(1 << (width-1))) >> width
        out.append(coefficient+carry-(high << width))
        carry = high
    return out, carry, records


def complete(digits, n, r, u, multiplier, modulus):
    offsets = [exponent(j, n, r) for j in range(2*n+1)]
    widths = [y-x for x, y in zip(offsets, offsets[1:])]
    raw = raw_columns(digits, n, r)
    a, z = zip(*(fold([raw[i+k*n] for k in range(4)], u) for i in range(n)))
    b = n//48
    s = n//2
    neighbors = [j+c*n for c in (0, 1) for j in range(s-b, s+2*b)]
    selected = [j+c*n for c in (0, 1) for j in range(s, s+b)]
    cuts = {s, s+b, s+n, s+n+b}
    terms = a+z
    record = tuple((terms[j] % modulus, terms[j] % 2, digits.get(j, 0)) for j in neighbors)
    first, c, left = pass_digits([v*multiplier for v in terms], widths, cuts)
    first[0] -= c
    first[n] -= u*c
    final, top, right = pass_digits(first, widths, cuts)
    assert abs(top) <= 1 and not any(left+right)
    x = sum(value << offsets[j] for j, value in digits.items())
    result = sum(value << offsets[j] for j, value in enumerate(final) if value)+(top << (2*r))
    level = 1 << r
    assert (level*result-multiplier*x*x) % (level*level+u*level+1) == 0
    return record, tuple(final[j] for j in selected), top


def example():
    fields = channels()
    primes = [p for p, _, _ in fields]
    modulus = prod(primes)
    b, n = 64, 48*64
    r = 11*n+n//3
    small = next(a for a in range(3, 65536, 6) if all(split(p, a) for p in primes))
    u = small+6*modulus
    assert all((p+1) % (2*n) == 0 and split(p, u) for p in primes)
    left = [(0,)*4]*b
    right = left.copy()
    right[0] = (1, small, 1, 0)
    for multiplier in (1, 3, 6):
        outcomes = [complete(input_box(b, r, data), n, r, u, multiplier, modulus)
                    for data in (left, right)]
        x, y = outcomes
        assert x[0] == y[0] and x[1] != y[1] and x[2] == y[2]
        print("witness trace offset, scale, changed digits, first change", small, multiplier,
              sum(a != b for a, b in zip(x[1], y[1])), x[1][0], y[1][0])


def short_multiple(u, q):
    steps = isqrt(q)+1
    residues = sorted((u*i % q, i) for i in range(steps+1))
    residues.append((residues[0][0]+q, residues[0][1]))
    gap, index = min((right[0]-left[0], right[1]-left[1])
                     for left, right in zip(residues, residues[1:]))
    a = abs(index)
    h = gap if index > 0 else -gap
    assert 1 <= a <= steps and abs(h) < steps and (a*u-h) % q == 0
    return a, h


def translate(a, h, c, d, t):
    origin = t//2
    row = (origin+a*c, origin+h*c+a*d, origin+h*d+a*c, origin+a*d)
    assert all(-(t+1)*(t//2-1) <= x <= (t+1)*(t//2) for x in row)
    return row


def uniform():
    stats = Counter()
    for q in range(3, 128, 2):
        for u in range(33, 128, 6):
            a, h = short_multiple(u, q)
            exact = set()
            residues = set()
            for c, d in product(range(-2, 2), repeat=2):
                row = translate(a, h, c, d, 16)
                raw = fold(row, u)
                assert raw == (-8*u+(h-u*a)*c, -8*u+(h-u*a)*d)
                exact.add(raw)
                residues.add(tuple(x % q for x in raw))
            assert len(exact) == 16 and len(residues) == 1
            stats["tiny fibers"] += 1
    rng = Random(20261220355)
    b, n = 32, 48*32
    r = 8*n+n//3
    for q, sign in product((17*19, 31*37), (-1, 1)):
        for u in range(2**21+1, 2**21+6001, 6):
            a, h = short_multiple(u, q)
            if h*sign > 0:
                break
        assert h*sign > 0 and u % 6 == 3
        traces = []
        for _ in range(3):
            data = [translate(a, h, rng.randrange(-64, 64), rng.randrange(-64, 64), 128)
                    for _ in range(16)]+[(0,)*4]*16
            digits = input_box(b, r, data)
            traces.append([complete(digits, n, r, u, scale, q) for scale in (1, 3, 6)])
        for group in zip(*traces):
            assert len({out[0] for out in group}) == len({out[2] for out in group}) == 1
            assert len({out[1] for out in group}) == 3
            stats["full squares"] += 3
    print("uniform", dict(stats))
    t = 2**51
    for a, h, c, d in product((1, 2**64), (-2**64+1, 0, 2**64-1),
                               (-2**36, 2**36-1), (-2**36, 2**36-1)):
        row = translate(a, h, c, d, t)
        for value in row:
            small, large = signed_pair(value, t)
            assert -small-large*t == value
    # All possible support sums before reduction, in the lower n positions.
    b = 65536
    last = b-65
    support = []
    for d in (2, 4, 6, 8, 14, 16, 18, 20):
        support.append(((12+d)*b, (12+d)*b))
        start = ((12-d) % 48)*b
        support.append((start, start+last))
    for i, j in combinations_with_replacement(range(len(support)), 2):
        lo, hi = (support[i][k]+support[j][k] for k in range(2))
        for wrap in (0, N):
            if i//2 != j//2 or i == j:
                assert hi < wrap+23*b or lo >= wrap+26*b
            else:
                assert (lo % N, hi % N) == (24*b, 24*b+last)
            assert hi < wrap+N-128 or lo >= wrap+N
    bits = 74*(b-64)
    print("uniform bits, bits/site, bytes, read us", bits, bits/b, bits//8, bits/8/320000)


def physical():
    b = 65536
    assert N == 48*b and R//N == 52
    assert (34*R+N-1)//N == 1796 and (76*R)//N == 4012
    # Bound a packet difference component and the full scaled fold.
    bound = 2**102*2**1796*2**104//(2**104-1)
    assert bound < 2**1899 and bound+1 < 2**1900
    assert 24*(2**2078+2)*bound < 2**4012
    assert 2*N*2*(2**52)**2 < 2**128
    assert 6*(2**2078+2)*2**128+2**2160+2**52 < 2**(2160+52)
    assert 2**2160*2**2078+2**4300+2**53 < 2**(4300+52)
    assert 52*43 > 2160+1 and 52*84 > 4300+1
    packets, tail = divmod(b, 76)
    assert tail+76-34-1 >= 43
    bits = 18*packets*(4*102-2*128)
    print("packets, tail, active, side bits, bits/site", packets, tail,
          18*packets, bits, bits/b)
    print("one-block auxiliary bytes, one read us at 320GB/s", bits//8, bits/8/320000)


if __name__ == "__main__":
    general()
    geometry()
    example()
    physical()
    uniform()
