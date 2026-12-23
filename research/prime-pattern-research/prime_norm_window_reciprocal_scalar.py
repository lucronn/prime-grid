"""Exact scalar transforms for the 18M reciprocal square and its local fold."""

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import ceil, isqrt, prod
from random import Random

import prime_norm_window_reciprocal_local as local
from prime_norm_window_reciprocal_phase import B, H, M, PAD, RAW, U, convolve, value


R = 1 << 32
MASK = R-1
WIDTH, HEIGHT = 4096, 4608
LIVE = 2*M
PEAK = LIVE*(H+1)**2
NARROW = (2113929217, 2095054849, 1868562433)
MIXED = (2113929217, 2095054849, 4076863489)
WIDE = (2113929217, 4076863489, 3510632449)


def root(p, size):
    """Exact order by checking every distinct prime divisor of the order."""
    assert (p-1) % size == 0
    assert size == 9*(size & -size)
    for seed in range(2, 100):
        w = pow(seed, (p-1)//size, p)
        if pow(w, size//2, p) != 1 and pow(w, size//3, p) != 1:
            assert pow(w, size, p) == 1
            return w
    raise AssertionError("root not found")


def menu():
    assert WIDTH*HEIGHT == PAD and RAW == 2*LIVE+1
    primes = []
    for k in range(MASK//PAD, 0, -1):
        p = k*PAD+1
        if all(p % d for d in range(3, isqrt(p)+1, 2)):
            primes.append(p)
    small = [p for p in primes if p < R//2]
    big = [p for p in primes if p > R//2]
    assert tuple(small[:3]) == NARROW
    assert tuple(small[:2]+big[:1]) == MIXED
    assert tuple(small[:1]+big[:2]) == WIDE
    assert prod(NARROW) < PEAK < prod(MIXED) < 2*PEAK < prod(WIDE)
    # The unshifted row with all d_i=-H-1 attains the peak.
    assert PEAK < 2**94 and PEAK//B**2 < 2**22
    assert 2*B+2**22 < 3*B
    cutoff = prod(MIXED)//(2*(H+1)**2)
    lower = cutoff
    upper = 2*LIVE-2-cutoff
    start, stop = (lower+1)//2, upper//2+1
    assert 2*cutoff*(H+1)**2 < prod(MIXED) < 2*(cutoff+1)*(H+1)**2
    p, q, r = MIXED
    assert cutoff*(H+1)**2 // (p*q) < r//2
    print("prime menu, narrow, wide", len(primes), len(small), len(big))
    print("mixed ambiguity interval, source indices inclusive, parity bytes",
          lower, upper, start, stop-1, ceil((stop-start)/8))
    for group in (NARROW, MIXED, WIDE):
        print("primes, Q/peak, primitive roots", group, prod(group)/PEAK,
              [root(p, PAD) for p in group])
    # This is an energy criterion. It makes no lower-bound claim about
    # joint coefficient decoders using additional observations.
    low = 3*H//4
    zero = Fraction(LIVE, 8)*(5*low**2+3*(H+1)**2)
    one = Fraction(LIVE, 8)*(5*(H+1)**2+3*(H//2+1)**2)+1
    assert max(zero, one) < prod(NARROW)
    print("narrow zero/one bound over product", float(zero/prod(NARROW)),
          float(one/prod(NARROW)))
    return stop-start


def schedule(parity_reads):
    """Source-level accounting. Keep table lookups separate from data buffers."""
    # One direction, including the phases between the 512-point passes.
    binary = 64*(3*5+2*7)
    width = 8*binary+512*(5+7)
    height = 9*binary+512*(10+8)
    products = 2*(HEIGHT*width+WIDTH*height)+4*PAD+PAD+LIVE
    binary_adds = 64*3*24
    adds = 2*(HEIGHT*(8*binary_adds+512*24)+WIDTH*(9*binary_adds+512*42))
    binary_roots = 64*(3*3+2*7)
    roots = 2*(HEIGHT*(8*binary_roots+512*10)+WIDTH*(9*binary_roots+512*12))+4*PAD
    print("scalar per field products, add/sub, table reads", products, adds, roots)

    # Both reflected lines run in the tail even at u = 0 and u = 512.
    pairs = PAD//2
    repeated = 2*9*1024
    tail = pairs+repeated
    exchanges = 10*(pairs+tail)
    pair_products = exchanges+2*pairs+4*(tail//2)
    scales = 2*pairs+65*(pairs//9)+tail//2
    pair_adds = 2*exchanges+2*52*(pairs//9)+4*(tail//2)
    pair_roots = 10*pairs+2*(pairs//9)+5*tail+tail//2
    print("packed per field pair products, scales, add/sub, table reads",
          pair_products, scales, pair_adds, pair_roots)

    # Charge one Word per distinct raw position in each tile and row,
    # plus a separate boundary pass. Include the unshift lookahead.
    groups = ceil(M/253)
    boundary = 2*(63+6)
    reads = boundary
    for a in range(0, M, 253):
        b = min(a+253, M)
        reads += 2*(b+1-max(0, a-62))+2*(b+1-max(0, a-5))
    assert reads == 4*M+4+boundary*groups
    common = 12*(RAW+reads)+2*32*121+8*LIVE
    histogram = 2*4*256*(groups+ceil(groups/64))+7*8
    packed = 12*24*pairs+24*repeated+16*LIVE+histogram+common
    scalar = 3*(20*PAD+8*LIVE)+12*PAD+8*parity_reads+common
    print("shared bytes, histogram bytes, packed and scalar total bytes",
          common, histogram, packed, scalar)
    print("logical saving against unshifted packed", f"{1-scalar/packed:.5%}")


def mont(x, y, p):
    """Subtractive Montgomery product with unsigned 32-bit high/low operations."""
    lo, hi = x*y & MASK, x*y >> 32
    correction = lo*(2-p) & MASK
    subtract = correction*p >> 32
    return (hi-subtract+(p if hi < subtract else 0)) & MASK


def check_words():
    rng = Random(185764)
    trials = 0
    for p in sorted(set(NARROW+MIXED+WIDE)):
        inverse = pow(R, -1, p)
        assert p*(2-p) % R == 1
        corner = (0, 1, p//2, p//2+1, p-2, p-1)
        tests = list(product(corner, repeat=2))
        tests.extend((rng.randrange(p), rng.randrange(p)) for _ in range(1234))
        for x, y in tests:
            assert mont(x, y, p) == x*y*inverse % p
            added = (x+y) & MASK
            if added < x or added >= p:
                added = (added-p) & MASK
            assert added == (x+y) % p
            assert ((x-y+(p if x < y else 0)) & MASK) == (x-y) % p
            if p < R//2:
                shoup = y*R//p
                raw = (x*y-((x*shoup) >> 32)*p) & MASK
                assert raw < 2*p and min(raw, (raw-p) & MASK) == x*y % p
            trials += 1
    print("word arithmetic checks", trials)


@lru_cache(None)
def levels(n, w, p):
    """Ordered forward DIF stages. Use the reverse sequence for inverse DIT."""
    result = []
    assert pow(w, n, p) == 1
    while n > 1:
        radix = 2 if n % 2 == 0 else 3
        assert n % radix == 0
        span = n//radix
        steps = tuple(pow(w, j, p) for j in range(span))
        result.append((radix, n, span, steps, pow(w, span, p)))
        w = pow(w, radix, p)
        n = span
    return result


def transform(data, w, p, inverse=False):
    """One in-place transform in unpermuted storage with an unscaled inverse."""
    stages = levels(len(data), pow(w, -1, p) if inverse else w, p)
    for radix, n, span, steps, eta in reversed(stages) if inverse else stages:
        for start in range(0, len(data), n):
            for j, phase in enumerate(steps):
                i = start+j
                a = data[i]
                b = data[i+span]
                if inverse:
                    b = b*phase % p
                if radix == 2:
                    data[i] = (a+b) % p
                    data[i+span] = (a-b) % p if inverse else (a-b)*phase % p
                else:
                    c = data[i+2*span]
                    phase2 = phase**2 % p
                    if inverse:
                        c = c*phase2 % p
                    mixed = (b-c)*eta
                    first, second = a-c+mixed, a-b-mixed
                    data[i] = (a+b+c) % p
                    data[i+span] = first % p if inverse else first*phase % p
                    data[i+2*span] = second % p if inverse else second*phase2 % p


def reverse_frequency(i, length):
    out = 0
    while length > 1:
        radix = 2 if length % 2 == 0 else 3
        out = out*radix+i % radix
        length //= radix
        i //= radix
    return out


def scalar_square(row, width, height, p, fault=None):
    n = width*height
    assert len(row) <= n
    w = root(p, n)
    ww, wh = pow(w, height, p), pow(w, width, p)
    padded = row+[0]*(n-len(row))
    rows = [padded[j::height] for j in range(height)]
    for line in rows:
        transform(line, ww, p)
    for s in range(width):
        index = s if fault == "order" else reverse_frequency(s, width)
        phase = [pow(w, s*j, p) for j in range(height)]
        column = [rows[j][index]*phase[j] % p for j in range(height)]
        transform(column, wh, p)
        column = [x*x % p for x in column]
        transform(column, wh, p, True)
        for j, x in enumerate(column):
            undo = 1 if fault == "twiddle" else pow(phase[j], -1, p)
            rows[j][index] = x*undo % p
    scale = pow(n, -1, p)
    result = [0]*n
    for j, line in enumerate(rows):
        transform(line, ww, p, True)
        result[j::height] = [x*scale % p for x in line]
    return result


@lru_cache(None)
def constants(group):
    p, q, r = group
    return pow(p, -1, q), pow(p*q, -1, r)


def lift(residues, group, parity):
    p, q, r = group
    a, b, c = residues
    first, last = constants(group)
    pair = a+p*((b-a)*first % q)
    assert pair < 2**63
    z = pair+p*q*((c-pair)*last % r)
    modulus = p*q*r
    negative = 2*z > modulus if parity is None else (z & 1) != parity
    return z-modulus if negative else z


def check_physical():
    for p in sorted(set(NARROW+MIXED+WIDE)):
        w = root(p, PAD)
        for length in (WIDTH, HEIGHT):
            z = pow(w, PAD//length, p)
            sites = ((0, -1), (1, 7), (length//2, 13), (length-1, -3))
            data = [0]*length
            for i, x in sites:
                data[i] = x % p
            transform(data, z, p)
            for j in range(length):
                expected = sum(x*pow(z, i*j, p) for i, x in sites) % p
                assert data[reverse_frequency(j, length)] == expected
            transform(data, z, p, True)
            assert all(x == length*dict(sites).get(i, 0) % p for i, x in enumerate(data))
    print("verified all frequencies of production-width and height passes")


def check_steps():
    rng = Random(185774)
    counts = [0, 0]
    failures = {"order": 0, "twiddle": 0}
    cases = 0
    for group in (NARROW, MIXED, WIDE):
        modulus = prod(group)
        for x in (-PEAK, -PEAK//2, -1, 0, 1, PEAK//2, PEAK):
            if abs(x) >= modulus:
                continue
            parity = None if group == WIDE else x & 1
            residues = [x % p for p in group]
            assert lift(residues, group, parity) == x
            residues[1] = (residues[1]+1) % group[1]
            assert lift(residues, group, parity) != x
            if parity is not None:
                assert lift([x % p for p in group], group, parity ^ 1) != x
        for m, u in ((121, U), (139, 3+6*2**356)):
            length = B**m
            candidate = length**2+u*length+1
            inv = pow(length, -1, candidate)
            row = [H, -H-1]*m
            x = value(row)
            for factor in (6, 3, 1):
                s = int(group == NARROW and 8*sum(abs(d) > 3*H//4 for d in row) > 3*len(row))
                counts[s] += 1
                z = local.shifted(row, s)
                assert sum(d*d for d in z)*LIVE < modulus*len(row)
                raw = convolve(z, z)
                residues = [scalar_square(z, 16, 36, p) for p in group]
                assert all(not any(channel[len(raw):]) for channel in residues)
                out = []
                for k in range(len(raw)):
                    parity = 0 if k & 1 else z[k//2] & 1
                    if group == WIDE:
                        parity = None
                    out.append(lift([channel[k] for channel in residues], group, parity))
                assert out == raw
                row, _ = local.local_fold(out, m, u, factor, s, tile=128)
                x = factor*x*x*inv % candidate
                assert value(row) % candidate == x
                cases += 1
            signed = [rng.randrange(-H-1, H+1) for _ in range(2*m+1)]
            correct = scalar_square(signed, 16, 36, group[0])
            assert correct[:4*m+1] == [x % group[0] for x in convolve(signed, signed)]
            for fault in failures:
                failures[fault] += scalar_square(signed, 16, 36, group[0], fault) != correct
    assert min(counts) and min(failures.values()) == 6
    print("chain steps, shifts, failures caught", cases, counts, failures)


if __name__ == "__main__":
    parity_reads = menu()
    schedule(parity_reads)
    check_words()
    check_physical()
    check_steps()
