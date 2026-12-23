"""Guard an unweighted 18M linear square for the dense reciprocal family."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from math import ceil
from random import Random

from mersenne_radix_five import MODULUS as Q, P31, P61
from prime_norm_window_queueprice import PLANS, direct, releases
from prime_norm_window_wheel_nativefold import ONE, R, dot, mul, power


BITS = 36
B = 1 << BITS
H = B // 2
M = R // BITS
N = 2*M + 1
RAW = 2*N - 1
PAD = 18 << 20
U = 6*(1 << 2075) - 3
TAPS = 58
INVERSE = pow(P31, -1, P61)
WEIGHTS = (32, 24, 8, 4, 2, 1)
SCALE = 1024


def tent(x, scale):
    return min(2*x, scale - 2*x)


def orbit(x, scale):
    row = []
    for _ in WEIGHTS:
        row.append(x*x)
        x = tent(x, scale)
    return row


def limits(scale):
    points = [orbit(x, scale) for x in range(scale//2+1)]
    return [tuple(map(max, left, right)) for left, right in zip(points, points[1:])]


TABLE = limits(SCALE)


def weighted(row):
    return sum(w*y for w, y in zip(WEIGHTS, row, strict=True))


def histogram(row):
    # Reflect about 1/4. Later tent iterates coincide and shift zero only grows.
    bins = Counter(256+min(255, abs(abs(d)-B//4) >> 26) for d in row)
    return [sum(count*TABLE[j][s] for j, count in bins.items())*(B//SCALE)**2
            + len(row)*(16*B+256) for s in range(len(WEIGHTS))]


def guards():
    assert M*BITS == R == direct.R and (B**(TAPS-1) < U < B**TAPS)
    assert RAW <= PAD and 2*M*H*H > Q
    # The 36-phase telescoping bound for independently rounded prefixes.
    full = B*B*(F(N, 9)+F(5, 1296)) + N*(H+F(1, 4))
    assert full < Q
    for x in range(1025):
        d = F(x, 2048)
        t = tent(d, 1)
        assert d*d + (4*t-3*t*t - 4*d+3*d*d)/9 == min(4*d, F(1))/9
    # Convex quadratics between the tent-map corners.
    endpoints = [weighted(orbit(j, 64)) for j in range(33)]
    assert max(endpoints) == 8*64**2 and min(endpoints[16:]) == 8*64**2
    six = N*(F(8*B*B, sum(WEIGHTS))+16*B+256)
    print("digits, raw, padding", N, RAW, PAD-RAW)
    print("36 shifts, six shifts, energy/Q", float(full/Q), float(six/Q))
    for bits in (9, 10):
        scale = 1 << bits
        peak, slot = max((weighted(row), j) for j, row in enumerate(limits(scale)))
        cap = N*(F(peak*(B//scale)**2, sum(WEIGHTS))+16*B+256)
        print("histogram bits, peak, bin, bound/Q", bits, peak, slot, float(cap/Q))
        assert (cap < Q) == (bits == 10)
    assert (peak, slot) == (8447648, 336)
    assert N*(SCALE//2)**2 < 2**42
    counts = {8: 3, 10: 10, 11: 16, 12: 4, 14: 2}
    for s in range(5):
        assert sum(c*orbit(j, 32)[s] for j, c in counts.items()) == 4*32**2
    lower = (2*M//35)*(4*B*B - 35*16*B)
    assert lower > Q
    print("five shifts obstruction/Q", lower/Q)


def five():
    """Construct simultaneous tent-map paths by selecting the upper inverse."""
    c = F(114, 1000)
    words = (2*M-1)//16
    assert 576*words+35 < 2*R-1
    loss = F(1, 16*256)/(1-F(1, B))
    bound = (c-loss)*16*words*(B-1)**2
    assert bound > Q
    for size in (2048, words):
        eps = F(1, 4*size)
        mean = 2*(c+eps)+F(1, 512)
        for _ in range(3):
            mean = F(3, 2)*c+2*eps+mean/2
        assert mean < (1-3*c)/2
    print("any five, words, mean before fifth, energy/Q", words, float(mean), float(bound/Q))

    # Each numerator at time t has denominator 2^t. The lower inverse
    # leaves its numerator unchanged. A higher word is invisible to a prefix.
    size = 2048
    for positions in ((8, 15, 22, 29, 36), (32, 33, 34, 35, 36), (15, 17, 26, 31, 36)):
        paths = [0]*size
        times = [t+36*i for i in range(2) for t in positions]
        saved = {}
        for t in times:
            unit = 1 << t
            goal = ceil(c*size*unit**2)
            total = sum(a*a for a in paths)
            assert total < goal
            for j, a in enumerate(paths):
                high = unit//2-a
                total += high*high-a*a
                paths[j] = high
                if total >= goal:
                    break
            assert goal <= total < goal+unit**2//4
            saved[t] = paths.copy()
        for t, expected in saved.items():
            unit = 1 << t
            for a, reference in zip(paths, expected, strict=True):
                assert min(a % unit, -a % unit) == reference
    print("inverse paths, selected prefixes", 3*size, 3*size*len(times))


def value(row):
    out = 0
    for a in reversed(row):
        out = out*B+a
    return out


def limbs(x):
    sign = -1 if x < 0 else 1
    x = abs(x)
    result = []
    while x:
        x, low = divmod(x, B)
        result.append(sign*low)
    return result


def recode(row, shift):
    out = []
    incoming = 0
    for d in row:
        h, low = divmod((d << shift)+H, B)
        out.append(low-H+incoming)
        incoming = h
    assert not incoming and value(out) == value(row) << shift
    return out


def convolve(a, b):
    result = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return result


def root(p, size):
    assert (p*p-1) % size == 0
    for a in range(1, 64):
        z = power((a, 1), (p*p-1)//size, p)
        if power(z, size//2, p) != ONE and power(z, size//3, p) != ONE:
            assert power(z, size, p) == ONE
            return z
    raise AssertionError("missing radix-nine root")


def transformed(digits, p, size):
    """Independent mini DFT with Frobenius pairing and direct inverse."""
    z = root(p, size)
    roots = [power(z, i, p) for i in range(size)]
    x = [(v % p, 0) for v in digits]
    spectral = [None]*size
    for i in range(size):
        if spectral[i] is None:
            a, b = dot([roots[i*j % size] for j in range(len(x))], x, p)
            mate = i*p % size
            assert i != mate or b == 0
            spectral[i], spectral[mate] = (a, b), (a, -b % p)
    squares = [mul(v, v, p) for v in spectral]
    out = []
    for i in range(size):
        a, b = dot([roots[-i*j % size] for j in range(size)], squares, p)
        assert not b
        out.append(a*pow(size, -1, p) % p)
    assert not any(out[2*len(x)-1:])
    return out[:2*len(x)-1]


def lift(a, b, parity):
    z = a+P31*((b-a)*INVERSE % P61)
    return z if z % 2 == parity else z-Q


def unshift(raw, s):
    factor = 1 << (2*s)
    if raw[0] % factor:
        raise ValueError("nonintegral unshift")
    return [a//factor+(b % factor)*(B//factor) for a, b in zip(raw, raw[1:]+[0])]


def shorten(raw):
    out = [0]*(len(raw)+2)
    for j, a in enumerate(raw):
        hi, out0 = divmod(a, B)
        out2, out1 = divmod(hi, B)
        out[j] += out0
        out[j+1] += out1
        out[j+2] += out2
    assert value(out) == value(raw) and max(map(abs, out)) < 3*B
    return out


def add(out, start, row, factor):
    for j, a in enumerate(row, start):
        out[j] += factor*a


def carry(row, length):
    result = []
    c = 0
    for d in row[:length]:
        c, low = divmod(c+d+H, B)
        result.append(low-H)
    return result, c+value(row[length:])


def fold(raw, m, u, scale):
    c0, c1, c2, c3 = [shorten(raw[j:j+m]) for j in range(0, 4*m, m)]
    top = raw[-1]
    assert 0 <= top <= 2
    taps = limbs(u)
    out = [0]*(2*m+2*len(taps)+2)
    add(out, 0, c1, 1)
    add(out, 0, c3, -1)
    add(out, 0, convolve(c0, taps), -1)
    add(out, 0, taps, top)
    add(out, m, c2, 1)
    add(out, m, c0, -1)
    add(out, m, convolve(c3, taps), -1)
    add(out, m, limbs(u*u-1), top)
    assert scale*max(map(abs, out)) < 2**84
    digits, k = carry([scale*d for d in out], 2*m)
    assert abs(k) < 2**2142
    correction = limbs(k)
    digits.extend([0]*(len(correction)+len(taps)))
    add(digits, 0, correction, -1)
    add(digits, m, convolve(correction, taps), -1)
    digits, trit = carry(digits, 2*m)
    assert abs(trit) <= 1
    return digits+[trit]


def prefix_guard(x, n):
    energies = []
    for s in range(BITS):
        y = x << s
        before = y
        row = []
        for i in range(1, n+1):
            k = BITS*i
            after = (y+(1 << (k-1))) >> k
            row.append(before-B*after)
            before = after
        assert before == 0 and value(row) == y
        energies.append(sum(a*a for a in row))
    assert sum(energies) <= BITS*(B*B*(F(n, 9)+F(5, 1296))+n*(H+F(1, 4)))


def replay():
    counts = Counter()
    rng = Random(166096404)
    for p in (P31, P61):
        print("physical order, root", p, PAD, root(p, PAD))
    for z in (-Q+1, -Q//2, -1, 0, 1, Q//2, Q-1):
        assert lift(z % P31, z % P61, z % 2) == z
        assert lift(z % P31, z % P61, 1-z % 2) != z
    try:
        unshift([1, 0], 1)
    except ValueError:
        pass
    else:
        raise AssertionError("accepted a nonintegral shift")
    for m in (4, 8, 16, 120):
        length = B**m
        u = min(U, 6*((1 << (18*m-48))//6)-3)
        assert u % 6 == 3 and u*u < length//2**96
        modulus = length**2+u*length+1
        tie = [v for s in range(6) for v in (H >> s, -(H >> s))]
        rows = [[d]*(2*m)+[c] for d, c in ((-H, 1), (H-1, -1), (0, 0))]
        rows.extend([pattern[j % len(pattern)] for j in range(2*m)]+[0]
                    for pattern in (tie, tie[::-1]))
        rows += [[rng.randrange(-H, H) for _ in range(2*m)]+[0] for _ in range(2)]
        for index, row in enumerate(rows):
            x = value(row)
            prefix_guard(x, len(row))
            estimates = histogram(row)
            chosen = min(range(6), key=estimates.__getitem__)
            assert min(estimates)*N < Q*len(row)
            for s, bound in enumerate(estimates):
                d = recode(row, s)
                energy = sum(x*x for x in d)
                assert energy <= bound
                if s == 0:
                    counts["phase zero over scaled budget"] += energy*N >= Q*len(row)
                if s == chosen:
                    assert energy*N < Q*len(row)
                raw = convolve(d, d)
                assert max(map(abs, raw)) <= energy < Q
                if m <= 16 and index == 5:
                    residues = [transformed(d, p, 9*m//2) for p in (P31, P61)]
                    counts["DFT channels"] += 2
                else:
                    residues = [[z % p for z in raw] for p in (P31, P61)]
                recovered = [lift(a, b, 0 if k % 2 else d[k//2] % 2)
                             for k, (a, b) in enumerate(zip(*residues, strict=True))]
                assert recovered == raw
                counts["raw coefficients"] += len(raw)
                plain = unshift(recovered, s)
                assert value(plain) == x*x
                counts["naive unshift errors"] += value([v >> (2*s) for v in raw]) != x*x
                for scale in (1, 3, 6):
                    out = fold(plain, m, u, scale)
                    assert (value(out)*length-scale*x*x) % modulus == 0
                    counts["folds"] += 1
    assert counts["phase zero over scaled budget"] and counts["naive unshift errors"]
    print("controls", dict(counts))


def chains():
    counts = Counter()
    for m, u, passes in ((3, 39, True), (4, 57, False)):
        length = B**m
        modulus = length**2+u*length+1
        for base in (3, 6):
            x = base
            row = [0]*m+[base]+[0]*m
            exponent = (modulus-1)//2
            for bit in bin(exponent)[3:]:
                scale = base if bit == "1" else 1
                bounds = histogram(row)
                s = min(range(6), key=bounds.__getitem__)
                digits = recode(row, s)
                coeffs = convolve(digits, digits)
                row = fold(unshift(coeffs, s), m, u, scale)
                x = x*x*scale % modulus
                assert value(row) % modulus == x*length % modulus
                counts[s] += 1
            assert x == pow(base, exponent, modulus)
            assert (value(row) == -length) == (x == modulus-1) == passes
    print("Euler steps by shift", sorted(counts.items()), "total", sum(counts.values()))


def traffic():
    # Hypothetical streaming layout, with explicit edge reads for a 4096-site tile.
    tile = 4096
    groups = ceil(N/tile)
    passes = 2*12*PAD
    histograms = 2*4*256*groups
    parity = 2*ceil(N/8)
    length = M+TAPS+1
    tiles = ceil(length/tile)
    reads = 1  # Top coefficient for the low edge of both output blocks.
    for start in range(0, length, tile):
        stop = min(start+tile, length)
        for back in (2, TAPS+1):
            # Each row needs one right neighbor to undo the shift.
            reads += 2*max(0, min(M+1, stop+1)-max(0, start-back))
    raw = 16*(RAW+reads)
    folded = 2*12*2*length
    centered = 8*(5*N-2+groups-1)
    correction = ceil(2142/BITS)
    constants = 4*(1+groups+tiles) + 8*(TAPS*(tiles+3)+2*correction)
    total = 4*passes + histograms + parity + raw + folded + centered + constants
    assert U < B**TAPS and 2**2142 < B**correction
    assert 12*(3*TAPS*B**2+8*B) < 2**84
    assert (Q+B) < 2**57*(B-1)
    assert (ceil(2*R/32)+1)*2**62 < Q//2 and 2*ceil(2*R/32)+1 < 20 << 20
    print("tap products, carry correction products", 2*(M+2)*TAPS, ceil(2142/BITS)*TAPS)
    print("groups, tiles, raw reads", groups, tiles, reads)
    print("bytes spectral, histograms, parity, raw, folded, centered, constants, total",
          4*passes, histograms, parity, raw, folded, centered, constants, total)
    print("320 GB/s service ms, full and after removing 1 or 2 spectral passes",
          *((total-i*passes)/320_000_000 for i in range(3)))
    assert total-2*passes < 2_140_775_168 < total-passes
    print("two-pass headroom bytes", 2_140_775_168-(total-2*passes))


def crossing(stages, step, reserve):
    """Reprice the nested release model at separate primary and replay rates."""
    log_b = stages[-1].log_b
    p = direct.GAMMA_EXP*log_b/(direct.HEIGHT*direct.LN2)
    miss = [1-p*direct.ratio(log_b, s) for s in stages[:-1]]

    def score(day):
        end = day*direct.DAY-reserve
        counts = [(end-s.ticks)//step for s in stages]
        total, late = counts[0], counts[-1]
        early = total-late
        assert 0 <= late <= total <= direct.CAP
        product = D(1)
        for q, a, b in zip(miss, counts, counts[1:]):
            if a > b:
                product *= q**(a-b)
        v, mean = direct.VARIANCE, direct.MEAN
        loss = product*(1+p*early*v/(mean**2*(1-p))) + 2*v*(p*early/mean)**2
        net = 1-(1-p)**late*loss-p*v/(4*(mean-total))-D(".002002")-D(total)/2**128
        return net, total

    lo = (stages[-1].ticks+reserve+direct.DAY-1)//direct.DAY
    hi = (stages[0].ticks+direct.CAP*step+reserve)//direct.DAY
    while lo+1 < hi:
        mid = (lo+hi)//2
        if score(mid)[0] < D(".50"):
            lo = mid
        else:
            hi = mid
    before, _ = score(lo)
    after, tests = score(hi)
    assert before < D(".50") <= after
    print("days, years, tests, adjacent scores", hi, hi/365.25, tests, float(before), float(after))
    return hi


def price():
    stages = releases(PLANS[0], 8, direct.LAST)
    base = 66_899_224
    for linear in (0, 1):
        primary, replay = direct.path(linear, True)
        reference = crossing(stages, primary, replay)
        assert reference == (50_348_054, 50_348_148)[linear]
        slow = (2*R-1)*(ceil(F(20*base, 9))-base)
        trial = crossing(stages, primary+(2*R-1)*base, replay+slow)
        control = crossing(stages, primary+slow, replay+slow)
        print("linear ms, saving vs 20M, ratio, vs 9M", linear,
              1-trial/control, control/trial, 1-trial/reference)
        if linear == 0:
            floor = 2_200_000*direct.TICKS
            assert stages[-1].ticks <= floor*direct.ideal(stages[-1])
            paced = crossing(stages, floor, replay+slow)
            print("fixed launch-spacing ceiling vs 9M", 1-paced/reference)


if __name__ == "__main__":
    guards()
    five()
    replay()
    chains()
    traffic()
    price()
