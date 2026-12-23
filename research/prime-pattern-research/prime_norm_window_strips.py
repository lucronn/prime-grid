"""Linear rank strips, exact two-axis sweeps and clipped congruence controls."""

from array import array
from collections import Counter, defaultdict
from decimal import Decimal as D, getcontext
from itertools import product
from math import gcd, isqrt, log, pi, sqrt

import numpy as np
from flint import fmpz

from prime_norm_window_bilateral import LN2, R, YEAR, shift_code
from prime_norm_window_quartets import A
from prime_norm_window_translates import balanced, selection

getcontext().prec = 58
G = 2*R-A-20
START_BITS = 221229712
HEIGHT = 2*R+1
LEVEL = (START_BITS-R)//2-2000
ORDER = 2**17-1
POLY = 0x20009


def f(x):
    return 2*x*x+x


def b(v):
    return 9*v*v-2*v


def sweeps(t, span, scale):
    """Generate every site of a thin strip before the stride test."""
    upper = t+span
    assert scale**2 <= 72*t+17 and 72*upper+17 < 2*scale**2
    assert 24*span < scale
    for v in range(-scale//12, scale//12+1):
        square = 8*(upper-b(v))+1
        if square < 0:
            continue
        s = isqrt(square)
        if s < scale//4 or not s % 2:
            continue
        x = ((s if s % 4 == 1 else -s)-1)//4
        delta = f(x)+b(v)-t
        if delta >= 0:
            yield x, v, delta, 0
    for x in range(-scale//16, scale//16+1):
        if abs(4*x+1) >= scale//4:
            continue
        square = 9*(upper-f(x))+1
        if square < 0:
            continue
        c = isqrt(square)
        if c % 9 not in (1, 8):
            continue
        v = ((c if c % 9 == 8 else -c)+1)//9
        delta = f(x)+b(v)-t
        if delta >= 0:
            yield x, v, delta, 1


def direct_box(scale):
    # |4x+1|<sqrt(2)*scale/3, |9v-1|<scale/2.
    table = defaultdict(list)
    start = (scale**2+71)//72
    for x in range(-scale//8, scale//8+1):
        cost = f(x)
        for v in range(-scale//16, scale//16+1):
            energy = cost+b(v)
            if start <= energy < start+1500:
                table[energy].append((x, v))
    return table


def toy_strips(powers):
    stats = Counter()
    for scale in (512, 1024, 2048, 4096):
        table = direct_box(scale)
        for n, stride in ((7, 3), (8, 5), (15, 7)):
            span = (n-1)*stride
            if 24*span >= scale:
                continue
            for offset in range(0, 257, 8):
                tag = direct = 0
                for d in range(4):
                    t = (scale**2+71)//72+offset+256*d
                    result = list(sweeps(t, span, scale))
                    found = {(x, v, u) for x, v, u, axis in result}
                    truth = {(x, v, u) for u in range(span+1) for x, v in table[t+u]}
                    assert found == truth and len(found) == len(result)
                    folded = Counter()
                    for x, v, u, axis in result:
                        assert u <= span
                        stats["axis "+str(axis)] += 1
                        stats["bad orientation"] += axis == 1 and v > 0
                        stats["off stride"] += u % stride != 0
                        if u % stride:
                            continue
                        rank = u//stride
                        tag ^= powers[4*rank+d]
                        folded[rank] += 1
                        stats["first"] += rank == 0
                        stats["last"] += rank == n-1
                    for rank in range(n):
                        target = t+rank*stride
                        assert len(table[target]) == folded[rank]
                        if len(table[target]) % 2:
                            direct ^= powers[4*rank+d]
                        if fmpz(72*target+17).is_prime():
                            assert folded[rank] % 2
                            stats["prime occurrences"] += 1
                    stats["bands"] += 1
                    stats["empty"] += not folded
                    stats["multiple"] += sum(folded.values()) > 1
                assert tag == direct
    assert all(stats[name] for name in ("first", "last", "axis 0", "axis 1",
                                        "bad orientation", "off stride", "empty", "multiple"))
    print("sweeps", dict(stats))


def codes():
    powers = array("I", [0])*ORDER
    logs = array("i", [-1])*(ORDER+1)
    value = 1
    for i in range(ORDER):
        assert value and logs[value] == -1
        powers[i], logs[value] = value, i
        value = shift_code(value, 1, POLY)
    assert value == 1
    aliases = 0
    lanes = bytearray(ORDER+1)
    for i in range(2**15):
        for d in range(4):
            z = powers[(4*i+d) % ORDER]
            aliases += divmod(logs[z], 4) != (i, d)
            # (1+e)^d over F2[e]/e^3, with the constant lane omitted.
            y = 1
            for _ in range(d):
                y ^= (y << 1) & 7
            word = (i << 2) | (y >> 1)
            assert word == 4*i+d and not lanes[word]
            lanes[word] = 1
    assert aliases == 1 and all(lanes) and lanes[0]
    assert fmpz(ORDER).is_prime() and pow(2, 2*R-18, ORDER) == 64
    assert pow(2, G+4, ORDER) == 32 and 64*2048 % ORDER == 1
    print("field size, aliases, product-algebra codes", len(powers), aliases, sum(lanes))
    return powers


def geometric(powers):
    # Each term is (coefficient log, q exponent), with q^period=gamma.
    stats = Counter()
    for period, odd, factor in product((32, 128, 256), (1, 3, 5), (1, 2, 4)):
        step = odd*factor
        length = period//factor

        def reduce_terms(terms):
            row = Counter()
            for log_value, exponent in terms:
                wrap, residue = divmod(exponent, period)
                row[residue] ^= powers[(log_value+wrap) % ORDER]
            return {k: v for k, v in row.items() if v}

        for n in (4, 8, 16):
            terms = [(4*i, -step*i) for i in range(n)]
            actual = reduce_terms(terms)
            dyadic = [(0, 0)]
            for j in range(n.bit_length()-1):
                dyadic += [(a+(4 << j), x-(step << j)) for a, x in dyadic]
            assert actual == reduce_terms(dyadic)
            assert reduce_terms(dyadic[:-1]) == reduce_terms(terms[:-1])
            product_terms = terms+[(a+4, x-step) for a, x in terms]
            assert reduce_terms(product_terms) == reduce_terms([(0, 0), (4*n, -step*n)])
            stats["masks"] += 1
        inverse = [(4*i, -step*i) for i in range(length)]
        product_terms = inverse+[(a+4, x-step) for a, x in inverse]
        assert len(reduce_terms(inverse)) == length
        assert reduce_terms(product_terms) == {0: 1 ^ powers[4*length-odd]}
        assert all(count == 2 for count in Counter(x % period for a, x in product_terms).values())
        stats["inverse"] += 1
    print("twisted identities", dict(stats))


def conics():
    stats = Counter()
    for modulus in (2, 4, 8, 16, 32, 64, 128, 5, 7, 11, 13, 25, 49, 121, 20, 35, 56, 100):
        primes = [p for p in (5, 7, 11, 13) if modulus % p == 0]
        x, v = np.indices((modulus, modulus))
        for t in (0, 1, 2, 5, 8, 13):
            if gcd(72*t+17, modulus) > 1:
                continue
            entries = (f(x)+b(v)-t) % modulus == 0
            count = modulus
            for p in primes:
                count = count//p*(p-1 if p % 8 in (1, 3) else p+1)
            assert entries.sum() == count
            coefficients = np.fft.fft2(entries)
            power = abs(coefficients)**2
            assert abs(power.sum()/modulus**2-count) < 1e-8
            common = np.gcd(np.gcd(x, v), modulus)
            cap = (3 if modulus % 2 == 0 else 1)*2**len(primes)
            assert np.all(power <= cap**2*modulus*common+1e-6)
            stats["no gcd violations"] += int((power > cap**2*modulus+1e-6).sum())
            stats["classes"] += count
            stats["frequencies"] += modulus**2
    assert stats["no gcd violations"]
    print("conic checks", dict(stats))


def geometry():
    # Real-space inclusion and the affine determinant test.
    stats = Counter()
    for scale in (2**14, 2**16, 2**20):
        for n, stride in ((7, 15), (16, 14), (31, 27)):
            span = (n-1)*stride
            start = scale**2/72+17/72
            for shift in (span/4, span/4+stride):
                radius = sqrt(start+shift)
                thick = span/scale
                assert (radius-thick/4)**2 > start
                assert (radius+5*thick/4)**2 < start+span
                stats["nesting"] += 1
    for a, linear in ((72, -16), (18, 9)):
        for u, z, h, k, slope in product(range(-3, 4), range(11, 15), range(1, 6),
                                         range(2, 8), range(-4, 5)):
            if h == k:
                continue

            def energy(j):
                return (z+slope*j)**2+a*(u+j)**2+linear*(u+j)-1

            det = k*(energy(h)-energy(0))-h*(energy(k)-energy(0))
            assert det == (slope*slope+a)*h*k*(h-k) != 0
            stats["secants"] += 1
            stats["small modulus triples"] += det % 5 == 0
    print("strip geometry", dict(stats))


def slices():
    # Unit angular quadrature after t=R cos(theta) in the two slice integrals.
    angle = (np.arange(1024)+.5)*pi/1024
    nodes, weights = np.polynomial.legendre.leggauss(32)
    error = 0.
    for r, width, m in product((1., 3., 11.), (.01, .125), (2, 9, 11, 38, 81, 242)):
        freq = sqrt(m/18)

        def disk(radius):
            phase = np.cos(2*pi*freq*radius*np.cos(angle))
            return 2*pi*radius**2*np.mean(np.sin(angle)**2*phase)/sqrt(18)

        def boundary(radius):
            phase = np.cos(2*pi*freq*radius*np.cos(angle))
            return 2*pi*radius*np.mean(phase)/sqrt(18)

        integrated = width/2*sum(weight*boundary(r+width*(x+1)/2) for x, weight in zip(nodes, weights))
        error = max(error, abs(disk(r+width)-disk(r)-integrated))
    assert error < 1e-11
    # Equal radii must be combined before invoking a frequency gap.
    for length in (8, 16, 32, 64):
        counts = Counter(9*x*x+2*v*v for x, v in product(range(-2*length+1, 2*length), repeat=2)
                         if max(abs(x), abs(v)) >= length)
        ordered = sorted(counts)
        assert max(counts.values()) > 4
        assert all(sqrt(y/18)-sqrt(x/18) >= (y-x)/(57*length)
                   for x, y in zip(ordered, ordered[1:]))
        assert sum(c*c for c in counts.values()) < 176*length**2*(1+log(44*length**2))**3
    print("slices max absolute error, final modes, peak multiplicity", error, len(counts),
          max(counts.values()))


def folded_control():
    # Seven rank steps, four translates, sixteen equally spaced residual rows.
    scale, n, stride, step = 4096, 7, 16, 256
    table = direct_box(scale)
    patterns = []
    cancelled = 0
    for start in range(24):
        base = (scale**2+71)//72+start*stride
        word = 0
        for h in range(stride):
            sites = sum(len(table[base+i*stride+d*step+h]) for i in range(n) for d in range(4))
            cancelled += sites > 0 and sites % 2 == 0
            word |= (sites % 2) << h
        check = 0
        for d in range(4):
            for _, _, delta, _ in sweeps(base+d*step, n*stride-1, scale):
                check ^= 1 << (delta % stride)
        assert word == check
        patterns.append(word)
    assert cancelled and len(set(patterns)) > 1
    for mask in (0, 0x5A36, 0xFFFF):
        sums = sum((stride-2*(x ^ y ^ mask).bit_count())**2 for x, y in product(patterns, repeat=2))
        moment = 0
        for i, j in product(range(stride), repeat=2):
            correlation = sum(1-2*(((x >> i) ^ (x >> j)) & 1) for x in patterns)
            sign = 1-2*(((mask >> i) ^ (mask >> j)) & 1)
            moment += sign*correlation**2
        assert sums == moment
        if not mask:
            duplicate = sum((stride-2*(x ^ x).bit_count())**2 for x in patterns)
            assert duplicate*len(patterns) > moment
    for x, y in product(patterns, repeat=2):
        signs = [4-2*(((x ^ y) >> i) & 15).bit_count() for i in range(0, stride, 4)]
        best = max(abs(sum(a*b for a, b in zip(signs, flips)))
                   for flips in product((-1, 1), repeat=4))
        assert best == sum(map(abs, signs)) and best**2 <= 4*sum(a*a for a in signs)
    print("folded rows, cancelled, independent pairs", stride*len(patterns), cancelled,
          len(patterns)**2)


def proof_control():
    stats = Counter()
    for r, a, spacing in ((12, 11, 1), (18, 17, 1), (24, 17, 223)):
        divisor = 2**a
        limit = 2**(2*r+1-2*a)
        for start, i, d in product(range(12), range(8), range(4)):
            delta = 2**(2*r-12)
            label = 2**(2*r)+1+divisor*(3+18*(spacing*start+5*i))+72*d*delta
            assert label < 2**(2*r+1) and label % 72 == 17
            assert (label-1) % (2*divisor) == divisor
            remainder = (label-1)//divisor % divisor
            prime = bool(fmpz(label).is_prime())
            for base in (3, 6):
                passed = pow(base, (label-1)//2, label) == label-1
                assert not prime or passed
                assert not (passed and remainder > limit) or prime
                stats["powers"] += 1
            stats["accepted"] += prime and remainder > limit
            stats["skipped prime"] += prime and remainder <= limit
    assert stats["accepted"] and stats["skipped prime"]
    print("proof controls", dict(stats))


def residual_cost(mu, pair):
    false_ratio = D(2)**-23
    lower = 2*mu*(1-D("1e-6")-false_ratio)-pair*(2*mu)**2
    assert 0 < lower < 2*mu*(1+D("1e-6")+false_ratio) < D(".5")
    energy = (1-2*lower)**24
    year_bits = YEAR*320_000_000_000*8
    assert year_bits < 2**67
    for bits in (69, 70, 71):
        bound = energy+D(2)**(-bits)
        annual = 1-bound/(1-D(2)*year_bits/2**bits)**2
        rounded = 1-bound/(1-D(2)**(68-bits))**2
        assert (annual > D(".5")) == (bits >= 70)
        assert (rounded > D(".5")) == (bits >= 71)
        print("remaining bits, odd, energy, annual, rounded", bits, float(lower),
              float(energy), float(annual), float(rounded))
    for bits, per_cell, budget in ((70, 1024, year_bits), (71, 64, 2**67)):
        cell_energy = energy+(1-energy)/per_cell
        probability = 1-cell_energy/(1-D(2)*budget/2**bits)**2
        assert probability > D(".5")
        print("bits, cell size, lower probability", bits, per_cell, float(probability))


def calendar():
    boost_low = 1/(3*D(".03240017180909"))
    boost = 1/(3*D(".03240017066179"))
    rho = 3/(HEIGHT*LN2)
    rate = boost*rho
    mean = 4*65535*rate*(1+D("1e-6"))
    ceiling = 1-(1-mean)**(D(2**22)/(4*65535))
    assert ceiling < D(".437")
    print("22-bit blind ceiling", float(ceiling))
    assert max((2**19+144*d+j).bit_count() for d in range(4) for j in range(10)) <= 8
    assert 49_000_000+116055+20 < START_BITS
    digit = 56*2**28*(2*65535*(-D(2)*154500**2/START_BITS).exp()
                       +18*(-D(2)*5000**2/(G-START_BITS)).exp())
    assert digit < D(2)**-260
    assert 56*(D(2)**(HEIGHT-3*A)+D(2)**(49_000_000+116055+21-A)+D(2)**-86) < D(2)**-79
    cap = G//2+154500+5000+8
    primary = 1+(HEIGHT-2)*D(".0066899224")+cap*D(".002")
    replay = primary+cap*D(".001")
    print("digit log2, small, primary, replay", float(digit.ln()/LN2), cap, float(primary), float(replay))
    v = (D("1.782")*(40*LN2+D(".5")/(40*LN2))/(3*boost_low)).ln()
    tail = D(G+6)/(40*(2**40-1))
    assert v+tail < D(".48") and (D(".48").exp()-1)/D(".48") < D("1.3")
    for n, groups in ((65535, 37), (32767, 56), (32768, 56)):
        mu = 4*n*rate
        log_mean = 3*(v+n*tail)/(4*n-1)
        bound = D(HEIGHT)**2/(2*R*LEVEL)*(1+D("1.3")*log_mean)+D(2)**-200
        pair = D("12.052")
        assert bound < pair
        if n <= 32768:
            # For a pair of residual shifts, at most one rank per translate
            # and shift can meet a forbidden class at any off-wheel prime.
            long_tail = D(HEIGHT)/(40*(2**40-1))
            off_diagonal = (8*v+8*n*long_tail)/(8*n-1)
            joint = D(HEIGHT)**2/(2*R*LEVEL)*(1+D("1.3")*off_diagonal)+D(2)**-200
            assert joint < pair
            residual_cost(mu, pair)
        for count in (groups-1, groups):
            net, margin = selection(mu, pair, count, 6, D(2)**-23)
            assert (net > D(".5")) == (count == groups)
            print("rank, pair, tree, net, margin", n, float(bound), balanced(count, 6),
                  float(net), float(margin))
        if n == 32768:
            assert net-groups*rate*(1+D("1e-6")) > D(".5")
            print("debit one alias", float(net-groups*rate*(1+D("1e-6"))))
        slots = n*4*groups
        available = YEAR-75*86400-4*groups*4700-D(".0010003")*slots-1-primary-replay
        print("slots, bytes, seconds", slots, groups*((START_BITS+1+86+7)//8), float(available))


def physical_bounds():
    # Exponents and margins; no physical norm is constructed.
    odd_high = 49_000_000+116055
    odd_low = 47_999_997+116054
    span_bits = A-2+odd_high+16
    block_bits = 6_200_000
    assert span_bits == 159847034 and span_bits+block_bits+8 < R
    assert 3*block_bits+24 < min(odd_low, R)
    omega = 2**20//3+2+49_000_000//20
    assert omega < 2_800_000
    assert 2*D(2).sqrt()*2**12*2/LN2+2 < 34000
    for extra in (0, 55_000_000):
        m = odd_high+extra
        assert m < R and extra <= A-2
        ratio = A-2-extra+14
        print("filter bits upper, log2 span ratio lower", m, ratio)
    # Highly conservative bound including every divisor and shell.
    ratio_sqrt = 1/D(2).sqrt()
    assert 4*49*(1+ratio_sqrt)/(1-ratio_sqrt)**3 < 2**15
    assert (R+2)**2 < 2**56
    rms = 2_800_000+40_300+(m+1)//2
    main = ratio-7
    assert rms < 54_900_000 and main == 55_730_970
    assert 2*(54_900_000-main+1)+10 < -1_650_000
    assert odd_high/2+R/2+2_800_000+10 < 2*R//3
    assert A-2+14-7 > 2*R//3+13
    print("width, omega, RMS log upper, half main log lower", span_bits, omega, rms, main-1)


if __name__ == "__main__":
    codes_table = codes()
    geometric(codes_table)
    toy_strips(codes_table)
    folded_control()
    proof_control()
    conics()
    geometry()
    slices()
    physical_bounds()
    calendar()
