"""Signed theta masks, three-sections, exact address controls and proof budgets."""

from collections import Counter
from decimal import Decimal as D, getcontext
from math import isqrt, prod

from flint import fmpz

from prime_norm_window_affine import split_exists
from prime_norm_window_gaussian_lifts import parity_checks
from prime_norm_window_triangular import (
    BOOST, DIGIT_LOSS, ELL, G, LAMBDA, LN2, LOSS, PI_UPPER, PRIME_TAIL,
    R, SMALL, UPPER, WHEEL, YEAR, coefficients, prime_sieve_constant,
    section, triangle,
)

getcontext().prec = 55
PAIR = D("32.06")
ALPHA = D(".00013")
A = R-1428
GROUPS = (128, 64, 32, 16, 8, 4, 2, 1, 1)
POLYS = {16: 0x1100B, 13: 0x201B}


def psi(v):
    return 9*v*v-2*v


def three_sections(full):
    data = []
    for residue, slope, shift in ((0, -2, 0), (1, -4, 0), (2, -8, 1)):
        size = len(range(residue, 16384, 3))
        clip = (1 << size)-1
        triangles = sum(1 << triangle(k) for k in range(isqrt(2*size)+1))
        value = 0
        for v in range(-isqrt(size), isqrt(size)+1):
            value ^= triangles << (9*v*v+slope*v)
        expected = section(full, 3, residue) & clip
        assert value << shift & clip == expected
        if shift:
            errors = ((value & clip) ^ expected).bit_count()
            assert errors
            print("missing section shift", errors)
        data.append(expected)
    return data[0]


def canonical_towers(full):
    stats = Counter()
    for odd in (1, 3, 5, 15):
        for a in (3, 4, 5):
            for stride in (2, 4):
                q = odd*2**a
                step = stride*q
                k0 = -q if stride == 2 else q
                period = step*step
                offset = step*(step+2*k0+1)//2
                cut = a+(stride == 4)
                high = 2*cut+2
                side = offset >> cut
                width = period >> cut
                assert period == (1 << high)*odd**2
                size = 8192
                clip = (1 << size)-1
                direct = full & clip
                for start in (period, offset, period-offset):
                    for i in range(start, size, period):
                        direct ^= (direct << i) & clip
                reduced = 1
                for s in range(1, size, 2):
                    exponent = -5 if s % 3 == 0 else 1
                    line = s % width in (side, width-side)
                    zero = s % (odd*odd) == 0
                    if line:
                        exponent += 1 << cut
                        stats["side"] += 1
                    if zero:
                        exponent -= 1 << high
                    if line and zero:
                        assert odd == 1
                        stats["overlap"] += 1
                    if odd % 3 == 0 and (line or zero):
                        assert s % 3 == 0 and line != zero
                    index = s
                    while index < size:
                        if exponent & 1:
                            reduced ^= (reduced << index) & clip
                        exponent >>= 1
                        index *= 2
                assert reduced == direct and reduced & 3 == 3
                stats["bits"] += size
    print("canonical", dict(stats))


def shift_code(value, direction, poly):
    if direction == 0:
        return value
    if direction == -1:
        return (value ^ (poly if value & 1 else 0)) >> 1
    shifted = value << 1
    return shifted ^ poly if shifted >= 1 << (poly.bit_length()-1) else shifted


def rank_controls(bits):
    modulus = POLYS[bits]
    powers = [1]
    for _ in range(1, 2**bits-1):
        powers.append(shift_code(powers[-1], 1, modulus))
    assert shift_code(powers[-1], 1, modulus) == 1
    assert len(set(powers)) == len(powers) and 0 not in powers
    trials = 1 if bits == 16 else 8
    n = trials*len(powers)
    first = -(n//2)
    buckets = Counter(powers[(j+(bits == 13)) % len(powers)] for j in range(first, first+n))
    assert len(buckets) == len(powers) and set(buckets.values()) == {trials}
    print("tag bits, ranks, alternatives", bits, n, trials)
    return powers


def twisted(q, stride, top, poly):
    step = stride*q
    k0 = q if stride == 4 else -q
    period = step*step//3
    offset = step*(step+2*k0+1)//6
    assert 0 < offset < period
    values = {triangle(k0)//3: 1}
    for first, direction in ((period, 0), (offset, 1), (period-offset, -1)):
        for extra in range(first, top+1, period):
            for i, code in list(values.items()):
                if i+extra <= top:
                    values[i+extra] = values.get(i+extra, 0) ^ shift_code(code, direction, poly)
    return {i: code for i, code in values.items() if code}


def toy_tags(low, powers, bits):
    stats = Counter()
    stride = 4 if bits == 16 else 2
    lengths = (3, 5, 7) if stride == 4 else (4, 6, 8)
    for q in (6, 12, 18):
        for n in lengths:
            last = (n-1)//2
            m = q*(stride*last+1)
            slots = [(j, triangle(q*(stride*j+1))//3) for j in range(-(n//2), last+1)]
            outside = triangle(q*(1-stride*(n//2+1)))//3
            for base in (0, 1, 4, 13, 24):
                top = base+triangle(m)//3
                if top >= 5461:
                    continue
                assert max(t for j, t in slots) <= top < outside
                expected = {t: powers[(j+(stride == 2)) % len(powers)] for j, t in slots}
                actual = twisted(q, stride, top, POLYS[bits])
                assert expected == actual
                assert outside in twisted(q, stride, outside, POLYS[bits])
                found = direct = reversed_code = 0
                for j, t in slots:
                    if low >> (top-t) & 1:
                        found ^= actual[t]
                    label = 72*(top-t)+17
                    if prod(e+1 for _, e in fmpz(label).factor())//2 % 2:
                        direct ^= expected[t]
                        reversed_code ^= powers[(-j-(stride == 2)) % len(powers)]
                assert direct == found
                stats["tags"] += 1
                stats["bad sign"] += reversed_code != direct
                stats["wrong clip"] += actual != twisted(q, stride, outside, POLYS[bits])
                stats["bits"] += top+1
    assert stats["bad sign"] and stats["wrong clip"] == stats["tags"]
    print("weighted", bits, dict(stats))


def group_controls(low):
    stats = Counter()
    for stride, n in ((2, 8), (4, 7)):
        q = 12
        m = q*(stride*((n-1)//2)+1)
        support = [triangle(q*(stride*j+1))//3 for j in range(-(n//2), (n+1)//2)]
        mask = sum(1 << t for t in support)
        starts = [0, 4, 7, 11, 4, 0, 3, 3, 10, 11, 17, 19, 22, 23, 25, 26]
        tops = [b+triangle(m)//3 for b in starts]
        marks = []
        for top in tops:
            marks.append(sum((low >> (top-t)) & 1 for t in support) % 2)
        for depth in range(5):
            length = 1 << depth
            for begin in range(0, 16, length):
                group = tops[begin:begin+length]
                top = max(group)
                combined = 0
                for h in group:
                    combined ^= mask << (top-h)
                got = sum(low >> (top-i) & 1 for i in range(top+1) if combined >> i & 1) % 2
                assert got == sum(marks[begin:begin+length]) % 2
                stats["groups"] += 1
                stats["merged"] += combined.bit_count() < length*n
                stats["empty"] += not combined
    assert stats["merged"] and stats["empty"]
    print("shared shifts", dict(stats))


def mini_proofs():
    stats = Counter()
    for r in (18, 24):
        x0, d, q = 2**(2*r), 2**(r-1), 15*2**(r-7)
        for n, stride in ((7, 4), (8, 2)):
            m = q*(stride*((n-1)//2)+1)
            fixed = 2**(r-7)*(4*stride)
            for x in range(40):
                base = x0+d*(3+18*x)+1
                if base % 5 == 0:
                    continue
                assert base % 72 == 17
                top = base+24*triangle(m)
                assert top < fixed**3
                assert top < 24*triangle(q*(1-stride*(n//2+1)))
                for j in range(-(n//2), (n+1)//2):
                    label = top-24*triangle(q*(stride*j+1))
                    assert base <= label and label % 72 == 17 and label % 5 == base % 5
                    assert (label-1) % fixed == 0
                    product_ab, sum_ab = divmod((label-1)//fixed, fixed)
                    split = split_exists(sum_ab, product_ab)
                    prime = bool(fmpz(label).is_prime())
                    for witness in (3, 6):
                        passed = pow(witness, (label-1)//2, label) == label-1
                        assert prime == (passed and not split)
                    stats["labels"] += 1
                    stats["primes"] += prime
    print("mini proof", dict(stats))


def reflection():
    stats = Counter()
    for odd in (1, 3, 5):
        for a in range(3, 8):
            q = (1 << a)*odd
            for stride in (2, 4):
                xs = [2*q*(stride*j+1)+1 for j in range(-4, 5)]
                for x in xs:
                    for partner in xs:
                        for sign in (1, -1):
                            y, rem = divmod(2*sign*partner-x, 3)
                            if rem or (x+y) % 4:
                                continue
                            other = (x-y)//2
                            assert x*x+3*y*y == partner**2+3*other**2
                            assert (sign*partner+3*other)//2 == x
                            for z in range(-383, 385, 3):
                                if (9*y*y+8*z*z-1) % (2**(a+3)):
                                    continue
                                assert sign == 1 and a % 2 == 1
                                assert 2*((z & -z).bit_length()-1) == a-1
                                stats["odd-a hits"] += 1
                                stats["fixed"] += x == partner
    assert stats["fixed"]
    print("reflection", dict(stats))


def local_support():
    checks = 0
    for p in SMALL:
        # Count all nonzero conic fibres by a linear-size residue histogram.
        squares = Counter(i*i % p for i in range(p))
        for n in (1, next(i for i in range(2, p) if i not in squares)):
            count = sum(squares[(n-9*j*j)*pow(8, -1, p) % p] for j in range(p))
            assert count == p-(1 if (-2) % p in squares else -1)
            for scale in (8, 9):
                zero_other = squares[(n*pow(scale, -1, p)) % p]
                assert 5*(count-zero_other) >= 2*p
            checks += 1
    assert {triangle(i) % 8 for i in range(16)} == set(range(8))
    for modulus in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        assert len({triangle(i) % modulus for i in range(modulus)}) == modulus
        images = {psi(v) % modulus for v in range(modulus)}
        assert all(j in images for j in range(0, modulus, 8))
    assert {psi(i) % 81 for i in range(81)} == set(range(81))
    lifts = 0
    for p in SMALL[:8]:
        for x in range(p):
            for v in range(p):
                if (72*(triangle(x)+psi(v))+17) % p == 0:
                    continue
                for root, f, derivative in ((x, triangle, 2*x+1), (v, psi, 18*v-2)):
                    if derivative % p:
                        assert len({f(root+p*i) % (p*p) for i in range(p)}) == p
                        lifts += 1
    # A nonunit norm at an inert prime cannot be treated as nonsingular.
    assert [(a, b) for a in range(5) for b in range(5) if (9*a*a+8*b*b) % 5 == 0] == [(0, 0)]
    assert triangle(24*WHEEL) % 8 == 4 and triangle(48*WHEEL) % 8 == 0
    max_omega = 2**16+(R-144)//16
    assert R-8-5-3*max_omega > 134_000_001
    assert R//2+45 < 134_000_000
    print("local conics, lifts, omega bound", checks, lifts, max_omega)


def projected():
    stats = Counter()
    for top in (128, 511, 1201):
        triangles = [triangle(k) for k in range(isqrt(2*top)+1) if triangle(k) <= top]
        second = [psi(v) for v in range(-isqrt(top), isqrt(top)+1) if psi(v) <= top]
        for shifts in ([0, 12, 51], [0, 12, 12, 51], [3, 3]):
            factors = [triangles, second, shifts]
            count = sum(x+y+z == top for x in triangles for y in second for z in shifts) % 2
            for i in range(3):
                pair = Counter(x+y for x in factors[i-2] for y in factors[i-1] if x+y <= top)
                remaining = Counter(factors[i])
                for modulus in (8, 15, 24, 40):
                    allowed = {x % modulus for x in remaining}
                    retained = [p for p, v in pair.items() if v % 2 and (top-p) % modulus in allowed]
                    got = sum(remaining[top-p] for p in retained) % 2
                    assert got == count
                    if shifts == [3, 3]:
                        assert not got
                    stats["products"] += 1
                    stats["retained"] += len(retained)
    print("projected", dict(stats))


def calendar(bits):
    odd = bits == 16
    trials, height, slack = (1, 19, 1424) if odd else (8, 17, 1425)
    n = (2**bits-1)*trials
    ratio = D(WHEEL)/2**ELL
    assert 0 < A and A % 2 == 0 and ratio > D(".957")
    assert (pow(2, 2*R, 72)+3*pow(2, R-LAMBDA, 72)+1) % 72 == 17
    assert 42*n*(3*ratio/2**11)**2 > 2
    assert 2+12*(3*(2 if odd else 1)*2**5)**2 < 2**height
    assert 2*slack+height == 2867
    rate = 3*(1-D(2)**-80)/((2*R+height)*LN2)
    assert rate*ratio/4 > D(2)**-29 and D(2)**-128 < rate*D(2)**-80
    log_max = (D("1.782")*(40*LN2+D(".5")/(40*LN2))/(3*BOOST)).ln()
    tail = D(R+10)/(40*(2**40-1))
    assert (log_max+tail).exp() < 4
    log_mean = 2*PRIME_TAIL+(PRIME_TAIL+log_max)/(n-1)+tail
    base = prime_sieve_constant(G-ELL-2, rate)
    mixed = ((1+D(1)/1024)*PRIME_TAIL).exp()
    pair = base*(1+3*log_mean/D(4).ln())*mixed+(D(2)**-100+D(2)**-159)/rate**2
    alpha = PI_UPPER**2/9*prod(1-1/D(p*p) for p in SMALL)-1
    false = alpha*3/((2*R-120)*LN2)+D(2)**-128*(1+60*LN2)+D(2)**-60+D(2)**-159
    assert pair < PAIR and false/rate < ALPHA
    z = n*BOOST*rate
    good, bad = z-PAIR*z*z, ALPHA*z
    q = good+bad
    qmax = q+4*PAIR*z*z/6
    v = 1-2*qmax
    derivative = sum(j*v**(j-1) for j in range(1, 257))
    derivative += sum(j*v**(j-1) for j in range(1, 256))
    derivative /= 256
    assert 4*derivative > 256 and n*BOOST*UPPER+bad < D(".5")

    def score(groups):
        success = 1-prod((1+(1-2*q)**m)/2 for m in groups)
        return good*success/q-LOSS-DIGIT_LOSS-D(2)**-78

    full = score(GROUPS)
    short = score((127, *GROUPS[1:]))
    assert short < D(".5") <= full
    assert n*256 == sum(GROUPS)*n
    assert trials*2**(7+bits) == 2**23
    assert trials*2**(7+bits)*BOOST*UPPER < D(".451739")
    print("bits, pair, false, derivative, 255, 256", bits, float(pair), float(false/rate),
          float(derivative), float(short), float(full))

    assert (5*BOOST*256*n).ln()-D(2)*2**34/G < -260*LN2
    assert (1-1/(2*BOOST))**512 < D(2)**-90
    cap = G//2+2**17+slack-LAMBDA+height+2
    squares = 2*R+height-2
    common = D(".0066899224")*squares+1
    primary = common+D(".002")*cap
    replay = common+D(".003")*cap
    budget = YEAR-75*86400-4700*256-D(".0010003")*256*n-trials
    budget -= trials*primary+replay
    assert budget > 0
    if trials == 8:
        assert budget < primary+1
    size = 256*((G+511*ELL-2+7)//8)
    print("slots, bytes, cap, squares, primary, replay, left, per bit", 256*n, size,
          cap, squares, float(primary), float(replay), float(budget), float(budget/(8+bits)))


if __name__ == "__main__":
    for width in (16, 13):
        calendar(width)
    data, _ = coefficients()
    low_section = three_sections(data)
    canonical_towers(data)
    for width in (16, 13):
        codes = rank_controls(width)
        toy_tags(low_section, codes, width)
    group_controls(low_section)
    parity_checks()
    mini_proofs()
    reflection()
    local_support()
    projected()
