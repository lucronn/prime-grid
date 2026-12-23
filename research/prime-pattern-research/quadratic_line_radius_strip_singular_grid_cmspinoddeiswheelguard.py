"""Guarded primitive reads, odd accumulators and singleton tag controls."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelalias import combine, root
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelblocks import direction_weight
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph import graph, phase
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections import levels
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelspacing import NU, PRIMES
from structure import primes_through


def dilations():
    wheel = prod(p for p in primes_through(65536)
                 if p >= 5 and (p <= 1024 or p % 8 in (1, 7)))
    primes = [p for p in PRIMES if p > 1024]
    protected = [(1, 1)]+[(b, v) for b in (2, 4, 6, 8, 10) for v in range(1, 1 << b, 2)]
    assert len(protected) == 683 and len(primes) >= 2*len(protected)
    stats = Counter()
    for x, y in ((1, 0), (17, 12)):
        for sign in (1, -1):
            values = [(1, 2)]
            reference = []
            for i, (b, v) in enumerate(protected):
                pair = primes[2*i:2*i+2]
                assert prod(pair) > 1 << 18
                for p in pair:
                    square = p*p
                    stride = wheel*pow(2, NU+2, square) % square
                    assert gcd(stride, square) == p
                    delta = v*pow(2, 111490646-b, square) % square
                    target = x+sign*root(p)*y
                    assert target % p
                    value = -(target+(1 << 17)*stride)*pow(delta, -1, square) % square
                    values.append((value, square))
                    reference.append((target, stride, delta, p))
            scale, modulus = combine(values)
            assert scale % 2 and scale < modulus
            for target, stride, delta, p in reference:
                residue = (target+delta*scale) % (p*p)
                assert residue % p == 0
                forced = -residue//p*pow(stride//p, -1, p) % p
                assert forced == (1 << 17) % p
                stats["components"] += 1
            stats["scale bits max"] = max(stats["scale bits max"], scale.bit_length())
            stats["modulus bits"] = modulus.bit_length()
            stats["directed guards"] += len(protected)
    print("Dilation", dict(stats))


def selected(j):
    if j <= 2:
        return {0}
    return {4*v for v in selected(j-2)} | set(range(2, 1 << j, 4))


def clean_offsets():
    stats = Counter()
    for j in range(1, 13):
        mask = selected(j)
        for v in range(1 << j):
            valuation = (v & -v).bit_length()-1
            assert (v in mask) == (v == 0 or valuation < j-1 and valuation % 2 == 1)
            stats["offsets"] += 1
            stats["kept"] += v in mask
        assert 1 << (j-1) not in mask
    print("Offset recurrence", dict(stats))


def lifted_counts(raw, x0, stride, period, scale, clean):
    mask = selected(period.bit_length()-1)
    inv = pow(scale, -1, period)
    true, opposite = Counter(), Counter()
    for address, mass in raw.items():
        gap = address-(x0-1)//4
        v = (inv*gap) % period
        index, rem = divmod(gap-scale*v, stride//4)
        if rem or clean and v not in mask:
            continue
        if v == 0:
            true[index] += mass
        if v == period//2:
            opposite[index] += mass
    return true, opposite


def toy_dilation():
    wheel, q, period = 17*23, 2, 8
    size = wheel << 9
    stride = size//q
    first = 2*up(175*size, 2048)
    heights = [y for y in range(first, first+20, 2) if y % 3][:4]
    source = factor(heights[-1]//2-1)
    stats = Counter()
    for y in heights:
        raw = coefficients(source, y)[0]
        starts = [x for x in range(1, stride, 4)
                  if (x*x-2*y*y-1) % (8*period) == 4*period and gcd(2*y*y-x*x, wheel) == 1]
        for x0 in (starts[0], starts[-1]):
            reference, other = lifted_counts(raw, x0, stride, period, 1, False)
            for sign in (-1, 1):
                value = -(x0+2*q*stride+sign*root(17)*y)*pow(2*period, -1, 289)
                scale = (value+289*(value % 2 == 0)) % 578
                if scale > 289:
                    scale -= 578
                assert scale % 2 and 4*abs(scale)*period*20 < size
                true, opposite = lifted_counts(raw, x0, stride, period, scale, False)
                assert true == reference and not opposite
                assert all(-2*q <= i < 2*q for i in true)
                stats["guarded"] += 1
                stats["missing guard"] += bool(other)
                stats["true entries"] += sum(true.values())
    print("Toy CRT", dict(stats))


def physical(wheel, k, d, s):
    size, period, q = wheel << k, 1 << (d-2), 1 << s
    stride = size//q
    series = factor(size//2-1)
    stats = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if not y % 3:
            continue
        raw = coefficients(series, y)[0]
        for x0 in range(1, stride, 4):
            norm = 2*y*y-x0*x0
            if (norm+1) % (2 << d) != 1 << d or gcd(norm, wheel) > 1:
                continue
            true, opposite = lifted_counts(raw, x0, stride, period, 1, False)
            exact = levels(list(true.elements()), 4*q)
            for scale in (1, -1):
                kept, ghost = lifted_counts(raw, x0, stride, period, scale, True)
                assert kept == true and not ghost
                assert levels(list(kept.elements()), 4*q) == exact
                stats["nodes"] += len(exact)
            wrong = levels(list((true+opposite).elements()), 4*q)
            stats["wrong endpoint"] += sum(a != b for a, b in zip(exact, wrong, strict=True))
            stats["starts"] += 1
    return stats


def modular():
    stats = Counter()
    for j in (4, 5, 6):
        period = 1 << j
        exponent = 3*(j-2)//2
        for chart in product(range(2), repeat=2):
            for u in ((0, 0, 0), (1, -1, 2)):
                s, grad = graph(*u, chart, period)
                low = [t*pow(grad[3], -1, 8) % 8 for t in grad[:3]]
                bins = []
                for digits in product(range(period//8), repeat=3):
                    h = tuple(a+8*b for a, b in zip(low, digits, strict=True))
                    angle = phase((*h, 1), chart, j)-sum(a*b for a, b in zip(h, u, strict=True))-s
                    bins.append(angle)
                for gap in (0, 1, period//4, period//2):
                    sign = int(gap == 0)-int(gap == period//2)
                    for bits in (5, 18, 23, 34, 36, 48):
                        modulus = (1 << bits)-1
                        total = 0
                        for angle in bins:
                            total = (total+direction_weight(j, (angle+gap) % period)) % modulus
                        diff = total*pow(2, (1-exponent) % bits, modulus) % modulus
                        assert diff == sign % modulus
                        full = (abs(sign)+diff)*pow(2, -1, modulus) % modulus
                        assert full == int(gap == 0)
                        stats["ring"] += 1
                        stats["wrong parity"] += (total % 2) != (sign % 2)
                        assert (full+modulus) % 2 != full % 2
    for width in (3, 5, 7):
        count = 1 << width
        for subset in (range(0, count, 2), range(1, count), range(count)):
            values = []
            for seed in range(count):
                total = sum(1-2*((seed & v).bit_count() % 2) for v in subset)
                values.append(total)
            assert sum(t*t for t in values) == count*len(subset)
            stats["sign families"] += 1
    print("Ring", dict(stats))


def mul9(a, b):
    value = 0
    while b:
        if b & 1:
            value ^= a
        b >>= 1
        a <<= 1
        if a & 512:
            a ^= 529
    return value


def mul(a, b):
    x, y = a % 512, a >> 9
    z, w = b % 512, b >> 9
    return (mul9(x, z)^mul9(y, w)) | ((mul9(x, w)^mul9(y, z)^mul9(y, w)) << 9)


def tag(a):
    result = 1
    power, square = a, mul(a, a)
    for j in range(7):
        result |= power << (1+18*j)
        power = mul(power, square)
    return result


def sketches():
    for a in range(1, 512):
        power = a
        for _ in range(9):
            power = mul9(power, power)
        assert power == a
    words = [0x1101+3271*i for i in range(16)]
    tags = {a: tag(a) for a in words}
    assert all((tag(a)^tag(a)) == 0 for a in words)
    accepted = Counter()
    for subset in range(1, 1 << len(words)):
        count = subset.bit_count()
        if count % 2 == 0:
            continue
        code = 0
        for i, a in enumerate(words):
            if subset >> i & 1:
                code ^= tags[a]
        proposed = code >> 1 & ((1 << 18)-1)
        # Keep the whole field as possible proposals to strengthen this control.
        success = proposed != 0 and code == tag(proposed)
        if count <= 13:
            assert success == (count == 1)
        accepted[count, success] += 1
    print("Odd subsets by size and acceptance", dict(accepted))


def budget():
    expected = 386*72322
    deterministic = Fraction(88*37, 10000*15*14)
    hybrid = deterministic+Fraction(134, 1000000)
    limit = Fraction(1, 500)
    projected = Fraction(88*37, 10000)*(Fraction(1, 210)+Fraction(1, 768))
    for bits, channels, loss, signed in ((34, 1, 0, False), (36, 127, deterministic, False),
                                          (48, 26, projected, False), (18, 1, 0, True),
                                          (23, 127, hybrid, True)):
        modulus = (1 << bits)-1
        risk = Fraction(4*expected*channels, modulus**2) if signed else Fraction(expected, modulus)
        assert risk+loss+Fraction(1, 1 << 128) < limit
        print("Word, channels, signed, overflow, combined", bits, channels, signed,
              float(risk), float(risk+loss))


if __name__ == "__main__":
    dilations()
    clean_offsets()
    toy_dilation()
    combined = Counter()
    for shape in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        combined.update(physical(*shape))
    print("Trees", dict(combined))
    modular()
    sketches()
    budget()
