"""Partner-filtered single traces and an alias budget for a whole prime row."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import gcd, isqrt, prod
from operator import xor

import numpy as np
from flint import arb, ctx

from prime_moment_row import check_polynomial, evaluate, monomial
from prime_norm_half_jump import positive
from prime_norm_half_lottery_common_guard import UNIT, ceildiv, census
from prime_norm_prefix import H, L, LOSS
from prime_norm_window_ternary import square_root
from primitive import divide, multiply
from structure import primes_through
from theta_decode import Field, locator


DEPTH = 209_590_324
SLOTS = 2**23-1
DROPS = (1_301_888, 2_603_929)
EXTENDED_DROP = 7_629_341


def squares(p):
    return {x*x % p for x in range(p//2+1)}


def local_count(p, delta, both):
    """Number of ordered residue pairs with a nonzero implied target."""
    sigma = 1 if p % 3 == 1 else -1
    if not delta % p:
        return (p-1)*(p-sigma)
    qr = squares(p)
    horizontal = (p+(1 if delta % p in qr else -1))//2
    vertical = p
    if both:
        vertical = (p+(1 if 3*delta % p in qr else -1))//2
    # On the excluded N=0 conic a single test also admits y=0 at inert p.
    excluded = p-1 if sigma == 1 else 2*int(not both and delta % p in qr)
    return horizontal*vertical-excluded


def local_tests():
    stats = Counter()
    for p in primes_through(79)[2:]:
        qr = squares(p)
        by_norm = {a: {x for x in qr if (a-x)*3 % p in qr} for a in range(1, p)}
        for delta in range(p):
            left = right = 0
            for r, y in product(range(p), repeat=2):
                a = (4*r*r+3*y*y-delta) % p
                if not a:
                    continue
                stats["unit pairs"] += 1
                x_ok = 4*r*r % p in by_norm[a]
                y_ok = (a-3*y*y) % p in by_norm[a]
                assert x_ok == ((3*y*y-delta)*3 % p in qr)
                assert y_ok == ((4*r*r-delta) % p in qr)
                left += y_ok
                right += x_ok and y_ok
            assert left == local_count(p, delta, False)
            assert right == local_count(p, delta, True)
            stats["local shifts"] += 1
            stats["singular"] += not delta and left > p*(p-1)
    assert stats["singular"]
    print("local", dict(stats))


def crt_tests():
    stats = Counter()
    for primes in ((5, 7), (5, 11), (7, 13)):
        period = prod(primes)
        qr = squares(period)
        for h in range(-period, period+1):
            delta = 32*27*h
            both = single = 0
            for r in range(period):
                for y in range(period):
                    a = (4*r*r+3*y*y-delta) % period
                    if gcd(a, period) != 1 or (a-3*y*y) % period not in qr:
                        continue
                    single += 1
                    both += 3*(a-4*r*r) % period in qr
            for count, two in ((single, False), (both, True)):
                assert count == prod(local_count(p, delta, two) for p in primes)
                stats["exact products"] += 1
            stats["partial content"] += 1 < gcd(h, period) < period
        for base in (2, 4):
            for cap in (7, 41, 81, 105, 3*period+1):
                total = sum(prod(base if h % p == 0 else 1 for p in primes)
                            for h in range(1, cap+1))
                assert total <= cap*prod(1+F(base-1, p) for p in primes)
                stats["content sums"] += 1
    print("crt", dict(stats))


def axis_inputs(size, first, primes):
    """Lists of normal and free energies, filtered using only the common label."""
    quadratics = [(p, squares(p)) for p in primes]
    normal, free = [], []
    for i in range(-size//4, size//4):
        r = 6*i+1
        valid = all(3*(first-4*r*r) % p in qr for p, qr in quadratics)
        normal.append(((3*i*i+i)//2, valid))
    for t in range(-7*size//64, 7*size//64):
        y = 16*t+3
        valid = all((first-3*y*y) % p in qr for p, qr in quadratics)
        free.append((8*t*t+3*t, y, valid))
    return normal, free


def tags(first, step, count, modulus):
    """Build a full power-of-two tag polynomial by doubling, then remove its last term."""
    assert not count & (count+1)
    terms = {first: 1}
    width = 1
    while width <= count:
        jump = monomial(width, modulus)
        terms.update({index+width*step: divide(multiply(jump, tag), modulus)[1]
                      for index, tag in terms.items()})
        width *= 2
    assert terms.pop(first+step*count) == monomial(count, modulus)
    return terms


def trace_product(normal, free, addresses, order):
    """Evaluate the two binary unaries and the address multiplier in the cyclic ring."""
    binary = Counter((g+f) % order for g in normal for f in free)
    trit = order//3
    coefficients = [0]*3
    for index, tag in addresses.items():
        for j in range(3):
            if binary[(index+j*trit) % order] & 1:
                coefficients[j] ^= tag
    # 1 + zeta + zeta^2 = 0 in the field of four elements.
    return coefficients[0] ^ coefficients[2], coefficients[1] ^ coefficients[2]


def root_trace(size, y_values, addresses, depth):
    """One-sided normalized roots followed by the dyadic geometric power."""
    order = 3**depth
    coefficients = [0]*3
    for index, tag in addresses.items():
        base = 96*index+31
        field = 0
        for y in y_values:
            root = square_root(base-3*y*y, depth+1)
            w = (root*pow(2, -1, 3*order)) % (3*order)
            field ^= 1 << ((w-2)//3)
        shift = 1
        mask = (1 << order)-1
        while shift < size//2:
            forward = ((field << shift) & mask) ^ (field >> (order-shift))
            back = (field >> shift) ^ ((field << (order-shift)) & mask)
            field = forward ^ back
            shift *= 2
        for j in range(3):
            if field >> (j*(order//3)) & 1:
                coefficients[j] ^= tag
    return coefficients[0] ^ coefficients[2], coefficients[1] ^ coefficients[2]


def trace_tests(modulus):
    stats = Counter()
    for size, primes, count in ((128, (5,), 3), (256, (5, 7), 7),
                               (512, (5, 7, 11), 7)):
        gap = prod(primes)
        start = (size*size+11)//12
        limit = 96*(start+gap*(count+1))+31
        direct = positive(limit)
        for first in range(start, start+min(gap, 50)):
            label = 96*first+31
            if gcd(label, gap) != 1:
                continue
            addresses = tags(first, gap, count, modulus)
            truth = reduce(xor, (monomial(j, modulus) for j in range(count)
                                 if direct[label+96*gap*j] & 1), 0)
            x, y = axis_inputs(size, label, primes)
            normal = [g for g, _ in x]
            free = [f for f, _, _ in y]
            filtered_x = [g for g, keep in x if keep]
            filtered_y = [f for f, _, keep in y if keep]
            sites = [site for _, site, keep in y if keep]
            # A primitive ternary root can only cancel complete triples.
            # On unit vertical sites even a collision with a nonunit is impossible.
            base = 3
            while base <= 4*size:
                base *= 3
            assert len({g % base for g in filtered_x}) == len(filtered_x)
            fibers = Counter(f % base for f in filtered_y)
            for f, site, keep in y:
                if keep and site % 3:
                    assert fibers[f % base] == 1
                    stats["unique vertical"] += 1
            exact = Counter(g+f for g in filtered_x for f in filtered_y)
            for index in addresses:
                assert exact[index] == direct[96*index+31]
                stats["integer positions"] += 1
                stats["genuine hits"] += exact[index]
            stats["wrong tag"] += bool(truth and truth != divide(multiply(truth, 2), modulus)[1])
            for depth in (6, 7, 8, 9, 10, 11):
                order = 3**depth
                plain = trace_product(normal, free, addresses, order)
                one = trace_product(normal, filtered_y, addresses, order)
                two = trace_product(filtered_x, filtered_y, addresses, order)
                assert one == root_trace(size, sites, addresses, depth)
                aliases = Counter()
                for index in addresses:
                    spacing = order//3
                    for offset in range(index % spacing, max(exact, default=0)+1, spacing):
                        if offset != index and exact[offset]:
                            aliases[(offset-index)//spacing] += exact[offset]
                if not aliases:
                    assert two == (truth, 0)
                    stats["clean"] += 1
                    stats["unfiltered wrong when clean"] += plain != two
                    stats["one wrong when clean"] += one != two
                stats["alias survives"] += bool(aliases)
                stats["aliased error"] += two != (truth, 0)
                stats["negative"] += any(h < 0 for h in aliases)
                stats["positive"] += any(h > 0 for h in aliases)
                stats["rows"] += 1
    assert all(stats[k] for k in ("negative", "positive", "unfiltered wrong when clean",
                                 "one wrong when clean", "wrong tag", "aliased error"))
    print("traces", dict(stats))


def tag_checks():
    field = Field(23)
    alpha = 2
    modulus = check_polynomial(field, alpha)
    assert modulus == 0x20820cd24a0c145433
    assert monomial(SLOTS, modulus) == 1
    # Evaluate the location polynomial by direct substitution at the known test positions.
    stats = Counter()
    for panel in ((), (0,), (SLOTS-1,), (1, 60000), (0, 958, SLOTS-1), (11, 94, 105)):
        word = reduce(xor, (monomial(i, modulus) for i in panel), 0)
        sums = [evaluate(field, word, field.power(alpha, u)) for u in (1, 3, 5)]
        polynomial = locator(field, sums)
        assert len(polynomial) == len(panel)+1
        for j in set(panel) | {0, 1, 28, SLOTS-1}:
            point = field.power(alpha, j)
            value = 0
            for coef in reversed(polynomial):
                value = field.mul(value, point) ^ coef
            assert (value == 0) == (j in panel)
            stats["locator checks"] += 1
    print("tags", hex(modulus), dict(stats))
    return modulus


def mixed_slot_tests(modulus):
    """The slot digits must agree before either energy can be read."""
    stats = Counter()
    size = 256
    step = 5
    for first in range(5500, 5518):
        addresses = tags(first, step, 7, modulus)
        rows = []
        for index in addresses:
            x, y = axis_inputs(size, 96*index+31, (5, 7, 11))
            rows.append(([g for g, keep in x if keep], [f for f, _, keep in y if keep]))
        for order in (81, 729, 6561):
            direct = [0, 0]
            for (index, tag), (normal, free) in zip(addresses.items(), rows):
                a, b = trace_product(normal, free, {index: tag}, order)
                direct[0] ^= a
                direct[1] ^= b
            for scale in (1, 3, 9):
                period = order*scale
                left = Counter()
                right = Counter()
                for j, ((index, tag), (normal, free)) in enumerate(zip(addresses.items(), rows)):
                    for g in normal:
                        left[(scale*(g-index)+j) % period] ^= tag
                    for f in free:
                        right[(scale*f-j) % period] ^= 1
                coefficients = [0]*3
                for j in range(3):
                    for pos, tag in left.items():
                        if right[(j*(period//3)-pos) % period]:
                            coefficients[j] ^= tag
                observed = [coefficients[0] ^ coefficients[2], coefficients[1] ^ coefficients[2]]
                if scale > len(rows)-1:
                    assert observed == direct
                    stats["slot packings"] += 1
                else:
                    stats["short tag errors"] += observed != direct
    assert stats["short tag errors"]
    print("packed", dict(stats))


def wave_tests():
    """Numerical controls for the analytic bounds, with exact permutations."""
    stats = Counter()
    for p in primes_through(103)[2:]:
        qr = squares(p)
        inverse = [pow(x, -1, p) for x in range(1, p)]
        for delta in range(1, p):
            pairs = Counter((x+delta*inverse[x-1])*pow(2, -1, p) % p for x in range(1, p))
            indicator = np.array([(x*x-delta) % p in qr for x in range(p)], dtype=int)
            zeros = np.array([(x*x-delta) % p == 0 for x in range(p)], dtype=int)
            assert [pairs[x] for x in range(p)] == list(2*indicator-zeros)
            coeff = np.fft.fft(indicator)
            assert np.max(np.abs(coeff[1:])) < np.sqrt(p)+1+1e-9
            stats["odd frequencies"] += p-1
    for power in range(1, 9):
        d = 2**power
        indices = np.arange(d)
        free = (8*indices**2+3*indices) % d
        assert len(set(free)) == d
        inverse = np.argsort(free)
        for parity in (0, 1):
            normal = (6*indices**2+(6*parity+1)*indices+2*parity) % d
            assert len(set(normal)) == d
            for start in {0, 1, 5 % d, d-1}:
                phi = inverse[(start-normal) % d]
                wave = np.zeros((d, d))
                wave[indices, phi] = 1
                transform = np.abs(np.fft.fft2(wave))
                assert np.max(transform[::2, 1::2]) < 1e-8
                assert np.max(transform[1::2, ::2]) < 1e-8
                assert np.max(transform[1::2, 1::2]) <= 8*np.sqrt(d)+1e-8
                stats["primitive dyadic"] += 3*d*d//4
    print("waves", dict(stats))


def variance_tests():
    """Measure squared deviations on full odd cycles and their dyadic prefixes."""
    stats = Counter()
    for primes in ((5,), (5, 7), (11, 13), (5, 7, 11)):
        for h in (1, 5, 7, 11, 35, 143):
            delta = 32*27*h
            active = [p for p in primes if delta % p]
            period = prod(active)
            qr = squares(period)
            inverse = pow(3, -1, period)
            for parity in (0, 1):
                masks = [
                    [int((4*(12*i+6*parity+1)**2-delta) % period in qr)
                     for i in range(period)],
                    [int(((16*i+3)**2-delta*inverse) % period in qr)
                     for i in range(period)],
                ]
                for d in (8, 32, 256):
                    inverse_free = {(8*i*i+3*i) % d: i for i in range(d)}
                    graph = [inverse_free[(7-6*i*i-(6*parity+1)*i-2*parity) % d]
                             for i in range(d)]
                    for length in (3, period+2):
                        vectors = []
                        for mask in masks:
                            complete, tail = divmod(length, period)
                            mass = sum(mask)
                            counts = [complete*mass+sum(mask[(i+d*j) % period] for j in range(tail))
                                      for i in range(period)]
                            variance = sum((period*x-length*mass)**2 for x in counts)
                            assert sum(counts) == length*mass
                            prefix = [counts[(i-d//2) % period] for i in range(d)]
                            restricted = sum((period*x-length*mass)**2 for x in prefix)
                            assert restricted <= ceildiv(d, period)*variance
                            assert variance <= period**3*length*prod(
                                (1+1/np.sqrt(p))**2+((p+1)/(2*p))**2 for p in active)
                            stats["variance checks"] += 1
                            stats["nonconstant"] += restricted > 0
                            vectors.append(prefix)
                        left, right = vectors
                        total = sum(x*right[graph[i]] for i, x in enumerate(left))
                        assert total**2 <= sum(x*x for x in left)*sum(y*y for y in right)
                        stats["graph products"] += 1
    assert stats["nonconstant"]
    print("variance", dict(stats))


def extended():
    cutoff = 105_250_000
    endpoints = {2**25, 99_000_000, cutoff}
    split = census(1, endpoints)
    inert = census(5, endpoints)
    for end in sorted(endpoints):
        count, low, high = [split[end][j]+inert[end][j] for j in range(3)]
        print("wheel from five", end, count, low//UNIT, ceildiv(high, UNIT))
        if end == 2**25:
            assert low//UNIT >= 48_397_931
        if end == 99_000_000:
            initial_count = count-2
            initial_bits = ceildiv(high, UNIT)
    count -= 2
    assert count == 6_046_250
    m = H//2-18
    d_upper = H//2-48_397_931-457
    bits = ceildiv(high, UNIT)
    # The outward rounding depends on the other sieve cuts included.
    assert bits <= 151_846_100
    assert d_upper+bits < 2**29
    assert m-bits > 14_000_000
    assert arb(cutoff).sqrt()*5 < 75_000*arb(2).log()
    assert arb(8*cutoff).log()-arb(2**25).log() < arb("3.3")
    assert 5*arb("3.3") < 24*arb(2).log()
    assert arb(99_000_000).sqrt()*4 < 57_709*arb(2).log()
    slack = 2*m-(3*d_upper+1)//2-initial_bits-2*initial_count-2*(57_709+30)-4
    assert slack > 1_000_000
    assert arb(5).log() < arb("2.322")*arb(2).log()
    margin = m-151_846_100-F("2.322")*count-75_000
    assert margin > 135_900
    assert 3**15 > SLOTS and 3**14 < SLOTS
    log3 = arb(3).log()/arb(2).log()
    risk = 92+EXTENDED_DROP*log3-2*count
    assert risk < -180
    print("wave slack", slack, "variance slack", float(margin), "log2 risk upper", risk,
          "packed log2 order", (DEPTH-EXTENDED_DROP+15)*log3,
          "log2 surviving sites above", m-count-11)


def physical():
    ctx.prec = 128
    # Exact count by an odd-only sieve.
    flags = bytearray([1])*(2**24)
    flags[0] = 0
    for p in range(3, isqrt(2**25)+1, 2):
        if flags[p//2]:
            start = p*p//2
            flags[start::p] = bytes(len(range(start, len(flags), p)))
    count = sum(flags)-3  # omit 3,5,7
    assert count == 2_063_685
    assert F(1, 1)/F(".03240017066179")/F(35, 8) < 8
    log3 = arb(3).log()/arb(2).log()
    for sides, drop in enumerate(DROPS, start=1):
        risk = 78+drop*log3-sides*count
        assert risk < -160
        print("axes", sides, "drop", drop, "log2 risk upper", risk,
              "log2 order", (DEPTH-drop)*log3)
    assert 25*4*105*2**(22+23+1)*8**6 < 2**78
    assert 320*10**9*8*366*86400 < 2**67
    k = H//2
    d = k-48_574_621
    # The sampling law has a small extra CRT word and two independent uniform inputs.
    assert 2**23*2**(368+1) < 2**400
    assert 3*d-H-24 > 60
    assert (1-F(35, 16)*F(".03240017066179"))**1024 < F(1, 2**100)
    single = F(1, 1)/(F(".03240017180909")*H*F(".693147180559946"))-F(1, 2**180)
    high = F(1, 1)/(F(".03240017066179")*(H-33)*F(".693147180559945"))
    pair = high**2+F(1, 2**180)
    false_mark = high*(H-33)/(H-289)/2**25+F(1, 2**127)
    gross = (3*SLOTS*single-SLOTS*(SLOTS-1)*pair)/4
    net = gross-SLOTS*false_mark-LOSS-F(1, 2**100)-F(1, 2**160)
    print("single times L, pair times L²", float(single*L), float(pair*L**2))
    print("gross", float(gross), "net", float(net))
    assert net > F(".525")
    prefix, final = H-32-d-1, d-2
    squares_used, linear = 2*prefix+final, 3*prefix+final
    print("proof path", squares_used, linear)
    for unit in (0, F(".001")):
        remaining = 290*86400-3*3600-60-4*SLOTS*F(".001")
        remaining -= 2*(squares_used*F(".0066899224")+linear*unit)
        print("remaining seconds", float(remaining))


if __name__ == "__main__":
    local_tests()
    crt_tests()
    ring = tag_checks()
    trace_tests(ring)
    mixed_slot_tests(ring)
    wave_tests()
    variance_tests()
    physical()
    extended()
