"""Exact character packing, density after shift cancellation and calendar checks."""

from collections import Counter
from decimal import Decimal as D, ROUND_CEILING, getcontext
from itertools import combinations, product
from math import comb, gcd, isqrt, prod

import numpy as np

from pell import floor_sum
from primitive import divide, multiply
from prime_norm_window_joint import even_root
from prime_norm_window_load import K_BITS, R, b, f
from prime_norm_window_strips import G, HEIGHT, START_BITS, YEAR
from prime_norm_window_zero import FALSE, PAIR, RATE, selection, xor_sum


class Tower:
    """w = 1/zeta, beta = w^size, beta^bins = 1+beta."""

    def __init__(self, bins, size):
        self.bins = bins
        self.size = size
        self.degree = bins*size
        self.order = (2**bins-1)*size
        self.modulus = (1 << self.degree) | (1 << size) | 1
        self.beta = 1 << size
        self.root = [1]
        for _ in range(1, self.order):
            self.root.append(self.mul(2, self.root[-1]))
        assert len(set(self.root)) == self.order and self.mul(2, self.root[-1]) == 1
        assert pow(2, self.degree, self.order) == 1
        for p in (2, 3, 5):
            if self.degree % p == 0:
                assert pow(2, self.degree//p, self.order) != 1

    def mul(self, left, right):
        return divide(multiply(left, right), self.modulus)[1]

    def zeta(self, exponent):
        return self.root[-exponent % self.order]

    def trace(self, value):
        result = 0
        current = value
        for _ in range(self.size):
            result ^= current
            for _ in range(self.bins):
                current = self.mul(current, current)
        assert current == value
        assert result & ~sum(1 << (j*self.size) for j in range(self.bins)) == 0
        return result

    def answers(self, value, shift):
        shifted = self.mul(value, self.zeta(-shift))
        assert (self.trace(shifted) & 1) == (shifted & 1)
        return shifted & 1

    def weight(self, low):
        return 1 if low else 1 ^ self.beta


def field_checks():
    stats = Counter()
    for bins, size in ((2, 1), (2, 3), (2, 9), (2, 27), (4, 1), (4, 3), (4, 5), (4, 15)):
        field = Tower(bins, size)
        for j in range(field.order):
            observed = field.trace(field.zeta(j))
            assert observed == (field.zeta(j) if j % size == 0 else 0)
            stats["traces"] += 1
        for i, j in product(range(bins), repeat=2):
            phase = field.zeta((i-j)*size)
            value = field.mul(field.weight(i == 0), phase)
            assert value & 1 == (i == j)
            if bins == 2:
                first = field.mul(field.beta if i == 0 else 1, phase)
                assert ((first ^ (first >> size)) & 1) == (i == j)
            stats["bin pairs"] += 1
        for step in range(1, field.order):
            if gcd(step, field.order) != 1:
                continue
            images = {step*j % size for j in range(size) if gcd(j, size) == 1}
            assert images == {j for j in range(size) if gcd(j, size) == 1}
            stats["primitive changes"] += 1
        if bins == 4:
            assert all(5*j % field.order != 1 for j in range(field.order))
            assert pow(2, 5*field.degree, 5*field.order) == 1
            assert pow(2, field.degree, 5*field.order) != 1
            stats["fifth roots"] += 1
    for polynomial in (0b111, 0b1011, 0b10011, 0b11001, 0b100101, 0b1000011, 0x11B):
        degree = polynomial.bit_length()-1
        for i, j in product(range(degree), repeat=2):
            dual = polynomial >> (i+1)
            value = divide(dual << j, polynomial)[1]
            assert (value >> (degree-1)) == (i == j)
            stats["dual"] += 1
    print("fields", dict(stats))


def cyclic_input(field, terms, delta, untwist):
    data = [0]*delta
    inverse = pow(delta, -1, field.order) if untwist else None
    for exponent, weight in terms:
        quotient, residue = divmod(exponent, delta)
        power = exponent*inverse if untwist else quotient
        data[residue] ^= field.mul(weight, field.zeta(power))
    return data


def convolution(field, left, right, delta, untwist=False):
    first = cyclic_input(field, left, delta, untwist)
    second = cyclic_input(field, right, delta, untwist)
    result = field.mul(first[0], second[0])
    wrap = 1 if untwist else field.zeta(1)
    for index in range(1, delta):
        pair = field.mul(first[index], second[-index])
        result ^= field.mul(pair, wrap)
    return result


def panel(field, odd, n, stats):
    step = 4
    delta = step**2*odd
    period = 4*step**2
    stride = step*odd
    h = field.size*delta
    radius = max(1, field.size//6)
    margin = radius*delta
    span = 3*period+(n-1)*stride+3
    offset = 2*margin+span
    cap = field.bins*h-offset
    assert cap > offset
    xaxis = [x for x in range(-isqrt(cap), isqrt(cap)+1) if f(x) < cap]
    vaxis = [v for v in range(-isqrt(cap), isqrt(cap)+1) if b(v) < cap]
    left = [(f(x), field.weight(f(x)+offset < h)) for x in xaxis]
    sums = Counter(f(x)+b(v) for x in xaxis for v in vaxis)
    slots = [(cap-offset+margin+i*stride+d*period+g, 1+2*(i+n*d))
             for g, i, d in product((0, 2), range(n), range(4))]
    shifts = range(-radius, radius+1)
    for target, tag in slots:
        values = [target+shift*delta for shift in shifts]
        assert 0 <= min(values) <= max(values) < cap
        eligible = {level: sums[level] for level in values}
        stats["exact"] += sum(eligible.values())
        stats["multiple"] += sum(count > 1 for count in eligible.values())
        for shift in shifts:
            test = target+shift*delta
            expected = sums[test]
            got = 0
            for horizontal, weight in left:
                for v in vaxis:
                    difference = horizontal+b(v)-test
                    j, rem = divmod(difference, h)
                    if rem:
                        continue
                    term = field.mul(weight, field.zeta(j*field.size)) & 1
                    assert term == (difference == 0)
                    got += term
                    stats["aliases"] += int(difference != 0)
                    stats["weight missing"] += (field.zeta(j*field.size) & 1) != term
                    wrong = field.weight(horizontal+offset >= h)
                    stats["wrong weight"] += (field.mul(wrong, field.zeta(j*field.size)) & 1) != term
            assert got == expected
            stats["slot checks"] += 1
    for bit in range((8*n-1).bit_length()):
        selected = [t for t, tag in slots if (tag >> bit) & 1]
        right = [(b(v)-t, 1) for t in selected for v in vaxis]
        value = convolution(field, left, right, delta)
        if gcd(delta, field.order) == 1:
            assert value == convolution(field, left, right, delta, untwist=True)
            stats["untwists"] += 1
        direct = 0
        wrong = 0
        for x, weight in left:
            for y, _ in right:
                exponent, rem = divmod(x+y, delta)
                if not rem:
                    direct ^= field.mul(weight, field.zeta(exponent))
                    wrong ^= field.mul(weight, field.zeta(x//delta+y//delta))
        assert direct == value
        stats["bad carry"] += wrong != direct
        for shift in shifts:
            expected = sum(sums[t+shift*delta] for t in selected) % 2
            assert field.answers(value, shift) == expected
            stats["wrong shift"] += (field.mul(value, field.zeta(shift)) & 1) != expected
            ordinary = sum(count for t in selected for key, count in sums.items()
                           if (key-t-shift*delta) % (field.bins*h) == 0)
            assert ordinary % 2 == expected
            stats["tag checks"] += 1


def boundaries():
    stats = Counter()
    for bins in (2, 4):
        field = Tower(bins, 3)
        delta, h = 4, 12
        for length in (bins*h, bins*h+1):
            for x, y in product(range(length), repeat=2):
                j, rem = divmod(x-y, delta)
                if rem:
                    continue
                phase = field.zeta(j)
                matched = field.mul(field.weight(x < h), phase) & 1
                wrong = field.mul(field.weight(x <= h), phase) & 1
                if length == bins*h:
                    assert matched == (x == y)
                    stats["ties"] += x == h or y == h
                    stats["boundary errors"] += matched != wrong
                    stats["dense"] += 1
                else:
                    stats["short period errors"] += matched != (x == y)
    assert stats["short period errors"] and stats["boundary errors"]
    print("boundaries", dict(stats))


def miniature():
    stats = Counter()
    for bins, size, odd in ((2, 27, 1), (2, 9, 5), (4, 15, 1), (4, 5, 5), (4, 15, 5)):
        panel(Tower(bins, size), odd, 4, stats)
    print("panels", dict(stats))
    assert all(stats[key] for key in ("bad carry", "wrong shift", "weight missing",
                                      "wrong weight", "multiple", "untwists"))



def sparse_gate():
    stats = Counter()
    for step, scale, odd in ((16, 256, 1), (32, 1024, 5), (64, 2048, 3)):
        square = step*step
        delta = square*odd
        axis = range(-scale//8, scale//8)
        assert len(axis) < square
        for offset in (0, 3, 19):
            target = scale*scale//72+offset
            radius = 2
            lo, hi = target-radius*delta, target+radius*delta
            period = (2*radius+1)*delta
            keep = []
            for v in axis:
                x = even_root(target-b(v), square)//2
                if x >= square//2:
                    x -= square
                level = f(x)+b(v)
                if x in axis and lo <= level <= hi and (level-target) % delta == 0:
                    keep.append(v)
                stats["roots"] += 1
            xvalues = Counter(f(x) % period for x in axis)
            orig = Counter(f(x) for x in axis)
            for u in range(-radius, radius+1):
                level = target+u*delta
                direct = sum(orig[level-b(v)] for v in axis)
                cyclic = sum(xvalues[(level-b(v)) % period] for v in keep)
                raw = sum(xvalues[(level-b(v)) % period] for v in axis)
                assert cyclic == direct
                stats["dropped gate"] += (direct-raw) % 2
                stats["positions"] += 1
                stats["exact"] += direct
    assert stats["dropped gate"] and stats["exact"]
    print("sparse gate", dict(stats))


def covariance():
    mu = 4*32768*RATE
    lower = (1-D("1e-6")-FALSE)*mu-PAIR*mu**2
    upper = (1+D("1e-6")+FALSE)*mu
    pair = PAIR*mu**2+2*FALSE*mu
    assert lower > D(".0138") and upper < D(".01758") and pair < D(".00373")
    assert upper**2 < pair < lower
    assert D("12.05153")+D("7.382")/32768 < PAIR
    p = D(".0138")
    a = 1-2*p
    mixed = 1-4*p+4*D(".00373")
    mean = (1-a**24)/2
    corr = (mixed**24-a**48)/(1-a**24)**2
    print("single, joint, mean, covariance", float(lower), float(upper),
          float(pair), float(mean), float(corr))
    assert mean > D(".24458") and corr < D(".46741")
    for length in (40, 1024, 2**67):
        var = (1/mean-1)/length+(1-1/D(length))*corr
        distance = 1-D(".001")/mean
        chance = distance**2/(var+distance**2)
        assert chance > D(".65048")
        if length >= 1024:
            assert chance > D(".67850")
        print("set, minimum probability", length, float(chance))
    # Direct convolution of joint bits preserves within-quartet dependence.
    stats = Counter()
    for i, j, k in product(range(4), range(4), range(5)):
        p1, p2, joint = p+i*D(".001"), p+j*D(".001"), D(k)*D(".0009")
        law = [1-p1-p2+joint, p1-joint, p2-joint, joint]
        dist = [D(1), D(0), D(0), D(0)]
        for _ in range(24):
            dist = [sum(dist[x]*law[x ^ y] for x in range(4)) for y in range(4)]
        u, v = 1-2*p1, 1-2*p2
        z = 1-2*p1-2*p2+4*joint
        assert abs(4*dist[3]-(1-u**24-v**24+z**24)) < D("1e-45")
        direct = dist[3]/((dist[1]+dist[3])*(dist[2]+dist[3]))-1
        assert direct <= corr
        stats["joint laws"] += 1
        stats["false independence"] += abs(direct) > D(".01")
    print("dependence", dict(stats))


def subfields():
    """Check the index-two descent, allowing every other proper subfield."""
    stats = Counter()
    for size in (3, 5, 15, 45):
        field = Tower(4, size)
        order = field.order
        alpha = pow(2, 2*size, order)
        assert alpha*alpha % order == 1 and alpha % 15 == 4
        valid = []
        for delta in range(15):
            values = [field.root[(delta+4*i)*size % order] & 1 for i in range(4)]
            if values == [1, 0, 0, 0]:
                valid.append(delta)
        assert valid == [12]
        for u in range(1, size):
            if gcd(u, size) != 1:
                continue
            v = (alpha*u+12*size) % order
            assert (alpha*v+12*size) % order == u
            bad = alpha*u % order
            assert gcd(v, size) == 1
            for j in range(4):
                power = u+j*size
                source = field.zeta(power)
                conjugate = field.zeta(alpha*power)
                value = source ^ conjugate
                # The bottom bit is the constant part of the relative trace.
                out = field.mul(value, field.zeta(-u)) & 1
                assert out == field.mul(value, field.zeta(-v)) & 1
                stats["phase errors"] += out != field.mul(value, field.zeta(-bad)) & 1
                stats["fixed"] += 1
                if size <= 15:
                    direct = source
                    for _ in range(2*size):
                        direct = field.mul(direct, direct)
                    assert direct == conjugate and field.answers(value, u) == field.answers(value, v)
                    stats["explicit conjugates"] += 1
                for prime in (3, 5):
                    if size % prime == 0:
                        sub = field.zeta(prime*power)
                        assert not (field.mul(sub, field.zeta(-u)) & 1)
                        assert not (field.mul(sub, field.zeta(-v)) & 1)
                        stats["odd index"] += 1
    assert stats["phase errors"]
    for a, b5 in ((7, 5), (9, 7), (10, 8)):
        q3, q5 = 3**(a+1), 5**(b5+1)
        size = q3*q5//15
        limit = size//230
        alpha = pow(2, 2*size, 15*size)
        assert alpha % q3 == 1 and alpha % q5 == q5-1
        step_d, step_s = 10*q3, 6*q5
        first_d = 2*q3
        first_s = next(j for j in range(12*size % q5, step_s, q5) if j % 6 == 2)
        dlo, dhi = (limit+3)//4, (limit+1)//2
        slo, shi = limit, (5*limit+3)//4
        diffs = range(dlo+(first_d-dlo) % step_d, dhi, step_d)
        sums = range(slo+(first_s-slo) % step_s, shi, step_s)
        used = set()
        for diff, total in product(diffs, sums):
            u, v = (total-diff)//2, (total+diff)//2
            assert 0 < u < v <= limit and gcd(u*v, size) == 1
            assert (alpha*u+12*size) % (15*size) == v
            assert u not in used and v not in used
            used.update((u, v))
            stats["disjoint"] += 1
        if limit >= max(80*q3, 48*q5):
            assert len(used)//2 > limit**2//(2**16*size)
            stats["count bounds"] += 1
    assert stats["count bounds"] and stats["disjoint"]
    lo = D(".02024")
    cap = D(".01489")
    pair = PAIR*(4*32768*RATE)**2+2*FALSE*(4*32768*RATE)
    assert 2*((1-D("1e-6")-FALSE)*(4*32768*RATE)-PAIR*(4*32768*RATE)**2-pair) > lo
    assert 4*pair < cap
    z = 1-2*lo
    p = (1-z**24)/2
    corr = ((1-4*lo+4*cap)**24-z**48)/(1-z**24)**2
    distance = 1-D(".001")/p
    floor = distance**2/(distance**2+corr+(1/p-1)/2**67)
    assert floor > D(".45")
    print("subfields", dict(stats), float(p), float(corr), float(floor))


def wheel_log():
    """Truncate an integer prime product by batches, keeping 160 leading bits."""
    flags = np.ones(1 << 24, dtype=np.bool_)
    flags[:2] = False
    for p in range(3, isqrt(1 << 25)+1, 2):
        if p == 3 or flags[p//2]:
            flags[p*p//2::p] = False
    assert int(flags.sum()) == 2063687
    lead, exponent, guards, batches = 1, 0, 0, 0
    for start in range(0, len(flags), 2**18):
        primes = 2*(start+np.flatnonzero(flags[start:start+2**18]))+1
        if guards < 7284:
            extra = primes[(primes > 4096) & np.isin(primes % 8, (5, 7))][:7284-guards]
            guards += len(extra)
            primes = np.concatenate((primes, extra))
        for j in range(0, len(primes), 64):
            lead *= prod(map(int, primes[j:j+64]))
            shift = max(0, lead.bit_length()-160)
            exponent += shift
            lead >>= shift
            batches += 1
    assert guards == 7284 and batches < 2**16
    value = D(exponent)+D(lead).ln()/D(2).ln()
    assert D(48116051) < value < D(49116055)
    print("log2 wheel and guards", value, batches)
    return value


def under(n, modulus, slope, intercept, limit):
    """Count 0 <= i < n with (slope*i+intercept) mod modulus < limit."""
    return (floor_sum(n, modulus, slope, intercept)
            -floor_sum(n, modulus, slope, intercept-limit))


def smallest(n, modulus, slope, intercept, rank):
    low, high = -1, modulus-1
    while high-low > 1:
        middle = (low+high)//2
        if under(n, modulus, slope, intercept, middle+1) >= rank:
            high = middle
        else:
            low = middle
    return high


def physical():
    ln2 = D(2).ln()
    log3, log5 = D(3).ln()/ln2, D(5).ln()/ln2
    delta = 2*K_BITS+wheel_log()
    period = 2*R-18
    target = D(period)-delta+D(915).ln()/ln2
    scale = 2**96
    a, b, t = (int(y*scale) for y in (log3, log5, target))
    # The first b above the real endpoint can only have exponent of 3 equal to zero.
    n = t//b+1
    assert abs(D(n-1)*log5-target) > D("1e-10") and abs(D(n)*log5-target) > D("1e-10")
    best, runner = (smallest(n, a, b, -t, rank) for rank in (1, 2))
    assert best > 2**50 and runner-best > 2**50
    assert under(n, a, b, -t, best+1) == 1
    assert under(n, a, b, -t, a)-under(n, a, b, -t, a-2**50) == 0
    low, high = -1, n-1
    while high-low > 1:
        pivot = (high+low)//2
        if under(pivot+1, a, b, -t, best+1):
            high = pivot
        else:
            low = pivot
    power5 = high
    power3, remainder = divmod(best+t-b*power5, a)
    assert not remainder and power3 >= 0 and n*b-t > runner
    log_size = power3*log3+power5*log5
    factor = D(2)**(log_size-target)
    assert abs(log_size-target-D(best)/scale) < D("1e-20")
    print("log2 Delta, target, U", delta, target, log_size)
    print("mixed a,b, factor, next", power3, power5, factor, D(2)**(D(runner)/scale))
    samples = sorted((i*b) % a for i in range(4096))
    gap = max(y-x for x, y in zip(samples, samples[1:]+[samples[0]+a]))
    assert 2*gap < a
    print("4096 mesh factor", D(2)**(D(gap)/scale+D("1e-20")))
    log_u = D(period+2)-delta
    assert log_u > 60000000
    print("log2 positive shifts, minimum occupied log2", log_u, log_u-D(4000).ln()/ln2)
    assert power3 >= 1 and power5 >= 1
    assert log_u > max(7+(power3+1)*log3, 6+(power5+1)*log5)
    matched = 2*log_u-log_size-16
    assert matched > 62211871 and matched-D(1000).ln()/ln2 > 62211861
    print("pair and mismatch log2", matched, matched-D(1000).ln()/ln2)
    ternary = int(((target+1)/log3).to_integral_value(rounding=ROUND_CEILING))
    print("ternary, factor", ternary, D(2)**(ternary*log3-target-1))
    tuned = ternary-51
    optimum = D(2)**(target+1-tuned*log3)
    multiplier = int(optimum.to_integral_value(rounding=ROUND_CEILING))
    while gcd(multiplier, 15) != 1:
        multiplier += 1
    assert D("1e-13") < multiplier-optimum < 5
    print("tuned exponent, multiplier, factor", tuned, multiplier, D(multiplier)/optimum)
    for width in (1, 2, 5, 13, 100, 257):
        for m, k, cutoff in ((81, 32, 18), (37, 27, 1523), (117, 45, 68)):
            residues = sorted((i*k-cutoff) % m for i in range(width))
            for rank in (1, (width+1)//2, width):
                assert smallest(width, m, k, -cutoff, rank) == residues[rank-1]
    net, _ = selection(4*32768*RATE, PAIR, 56, 6, FALSE)
    print("conditional floor", net)


LOW = D(".01384888998")
HIGH = D(".01756901553")
JOINT = D(".0037200904")


def projection_bound(k, g):
    """Cauchy for the normalized number of odd replies."""
    a = 1-2*LOW
    z = 1-4*LOW+4*JOINT
    mean = (1-a**g)/2
    corr = (z**g-a**(2*g))/(1-a**g)**2
    return k/(1/mean+(k-1)*(1+corr))


def fourier_bound(k, g):
    """All joint parity inequalities are tight on one abstract law for k <= 4."""
    assert k <= 4
    failure = sum(comb(k, h)*(1-2*h*(LOW-(h-1)*JOINT))**g
                  for h in range(k+1))/2**k
    return 1-failure


def intersection_bound(k, h, mass, coef, g):
    """Joint integer moment of two independent bitmaps, with weight slack."""
    s = int((k-1)*(JOINT/LOW)**2)
    multiplier = 4
    vertex = (s+multiplier*h)//(1+multiplier)
    minimum = min((l-s)*(l-s-1)+multiplier*(l-h)*(l-h-1)
                  for l in (vertex, vertex+1))
    minimum = min(minimum, s*(s-1)+multiplier*JOINT/HIGH*h*(h-1))
    assert minimum > 0

    def failure(x):
        rhs = k*(k-1)*JOINT**2-2*s*k*LOW**2+s*(s+1)*x**2
        rhs += multiplier*JOINT*h*(h+1)*(x-mass)
        return (1-x)**g + coef*rhs/minimum

    return max(failure(mass), failure(D("1.5")*mass))


def eight_shifts(mass, coef):
    """Use pair/triple structure for exactly three active seeds."""
    e = 2*LOW-7*JOINT
    triples = 8*(7*JOINT-LOW)/3
    energy = 8*JOINT**2
    three = comb(18, 3)*(1-mass)**15
    assert mass+D(".001") < 1/D(16)

    def failure(delta):
        max_pair = e+3*delta
        total_pairs = 4*e+6*delta
        norm = energy+max_pair*total_pairs+9*delta**2
        triple_return = 9*max_pair*(JOINT*(triples+delta)-energy)
        triple_return += total_pairs**2*max_pair+9*delta*norm
        assert coef-three*mass-9*three*max_pair > 64
        return (1-mass-delta)**18+(coef-three*mass)*norm+three*triple_return

    assert JOINT*triples > energy
    return max(failure(D(0)), failure(D(".001")))


def collision_bound(k, g):
    """Price zero, one, and at least two active vectors separately."""
    h = 1+int((k-1)*JOINT/LOW)
    mass = k*(2*h*LOW-(k-1)*JOINT)/(h*(h+1))
    assert 0 < mass < D(".1")
    if g == 1:
        return mass
    if h == 1:
        return D(0)  # The exact Fourier bound covers k <= 4.
    end = D("1.5")*mass
    excess = D(h+1)/(h-1)
    coef = (1-(1-mass)**g-g*mass*(1-mass)**(g-1))/mass**2
    delta = D(".001") if (k, g) == (8, 18) else D(0)
    first = (1-mass-delta)**g + coef*(JOINT*(mass+delta)+(HIGH-JOINT)*excess*delta)
    last = (1-end)**g + coef*(JOINT*end+(HIGH-JOINT)*excess*(end-mass))
    middle = max(first, last)
    if delta:
        middle = max(middle, eight_shifts(mass, coef))
    if h >= 5 and 12 <= g <= 17:
        middle = min(middle, intersection_bound(k, h, mass, coef, g))
    tail = max(HIGH/end, (1-end)**g + HIGH/end*(1-(1-end)**g-g*end*(1-end)**(g-1)))
    return 1-max(middle, tail)


def counterexamples():
    """Explicit probability laws on nonzero words, all unspecified mass at zero."""
    sparse = {
        6: [(309441486, (7, 41, 52)), (806585634, (3, 6, 9, 20, 37, 40, 48)),
            (1116027120, (12, 17, 26, 34))],
        7: [(40579608, (33, 48, 96)), (228282270, (17, 65, 80, 112)),
            (309441486, (38, 44, 50, 84, 104)), (350021094, (81,)),
            (497144148, (34, 36, 40)), (537723756, (49, 97)),
            (806585634, (22, 76)), (1116027120, (5, 11, 24, 66))],
    }
    for k, g in enumerate((35, 25, 22, 22, 20, 19, 18), start=2):
        if k <= 4:
            floor = fourier_bound(k, g)
            witness = fourier_bound(k, g-1)
        else:
            if k in sparse:
                law = {item: D(num)/300000000000 for num, words in sparse[k] for item in words}
            else:
                triples = k*((k-1)*JOINT-LOW)/3
                pairs = (k*LOW-3*triples)/2
                law = {sum(1 << i for i in ix): mass/comb(k, h)
                       for h, mass in ((2, pairs), (3, triples)) for ix in combinations(range(k), h)}
            assert min(law.values()) > 0 and sum(law.values()) < D(".1")
            for h in (1, 2):
                for ix in combinations(range(k), h):
                    mask = sum(1 << i for i in ix)
                    value = sum(w for word, w in law.items() if word & mask == mask)
                    assert abs(value-(LOW if h == 1 else JOINT)) < D("1e-50")
            eigenvalues = [1-2*sum(w for word, w in law.items() if (word & mask).bit_count() % 2)
                           for mask in range(1 << k)]
            assert min(eigenvalues) > 0
            witness = 1-sum(v**(g-1) for v in eigenvalues)/2**k
            floor = collision_bound(k, g)
        print("certificate and shorter witness", k, g, float(floor), float(witness))
        assert witness < D(".502") < D(".50201") < floor


def bisect_odd(word, size):
    assert word.bit_count() % 2
    first, calls = 0, 0
    while size > 1:
        left = size//2
        parity = ((word >> first) & ((1 << left)-1)).bit_count() % 2
        calls += 1
        if parity:
            size = left
        else:
            first += left
            size -= left
    return first, calls


def shift_controls():
    stats = Counter()
    for length in range(1, 14):
        for word in range(1, 1 << length):
            if not word.bit_count() % 2:
                continue
            chosen, queries = bisect_odd(word, length)
            assert word >> chosen & 1 and queries <= (length-1).bit_length()
            tag = xor_sum(j for j in range(length) if word >> j & 1)
            stats["odd labels"] += 1
            stats["wrong tag"] += not (word >> tag & 1)
    for width, step, k in ((32, 4, 5), (128, 8, 4), (1024, 32, 12)):
        wraps = 0
        for shift in range(k):
            images = [(z+step*shift) % width for z in range(width)]
            assert sorted(images) == list(range(width))
            stats["coupled"] += width
        for z in range(width):
            wraps += any(z+step*u >= width for u in range(k))
        assert wraps == (k-1)*step
        stats["wraps"] += wraps
    for k in range(2, 6):
        pair = min(JOINT, LOW/(k-1))
        law = [D(0)]*(1 << k)
        for x in range(1, 1 << k):
            if x.bit_count() == 1:
                law[x] = LOW-(k-1)*pair
            if x.bit_count() == 2:
                law[x] = pair
        law[0] = 1-sum(law)
        assert min(law) >= 0
        dist = law
        for g in range(1, 37):
            exact = 1-dist[0]
            assert exact+D("1e-50") >= projection_bound(k, g)
            if k < 5:
                assert abs(exact-fourier_bound(k, g)) < D("1e-50")
                stats["sharp"] += 1
            else:
                assert exact+D("1e-50") >= collision_bound(k, g)
                stats["collisions"] += 1
            dist = [sum(prob*dist[j ^ x] for x, prob in enumerate(law))
                    for j in range(1 << k)]
    assert stats["wrong tag"]
    print("shift controls", dict(stats))


def shift_calendar():
    mu = 4*32768*RATE
    assert (1-D("1e-6")-FALSE)*mu-PAIR*mu**2 > LOW
    assert (1+D("1e-6")+FALSE)*mu < HIGH
    assert PAIR*mu**2+2*FALSE*mu < JOINT
    assert START_BITS+1-(49_000_000-116054) > K_BITS+60_000_000
    digit = 56*256*2**28*(2*65535*(-D(2)*154500**2/START_BITS).exp()
                          +18*(-D(2)*5000**2/(G-START_BITS)).exp())
    skip = 56*256*(D(2)**(HEIGHT-3*(K_BITS+2))
                   +D(2)**(49_000_000+116055+21-(K_BITS+2))+D(2)**-86)
    assert digit < D(2)**-252 and skip+digit+D(2)**-100 < D(2)**-60
    cap = G//2+154500+5000+8
    proof = 1+(HEIGHT-2)*D(".0066899224")+cap*D(".002")
    replay = proof+cap*D(".001")
    available = YEAR-75*86400-1-proof-replay
    proposals = []
    for k in range(2, 257):
        first_cauchy = None
        first_pass = None
        for g in range(1, 57):
            positions = k*g*4*32768
            debit = D(".002002")+FALSE*mu*g*k+D(2)**-60
            budget = available-4*4700*g*k-D(".0010003")*positions
            base = projection_bound(k, g)
            if first_cauchy is None and base-debit >= D(".5"):
                first_cauchy = g
            method = fourier_bound if k <= 4 else collision_bound
            net = max(base, method(k, g))-debit-D("1e-18")
            if net >= D(".5") and first_pass is None:
                first_pass = g
                if budget > 0:
                    proposals.append((g, k, k+(g-1).bit_length()+17,
                                      g*k, float(net), float(budget), positions,
                                      g*((START_BITS+1+86+7)//8)))
        if k in (2, 3, 4, 5, 6, 7, 8, 12, 16, 32, 64, 72, 75, 128, 256):
            print("shifts, Cauchy, combined, feasible", k, first_cauchy, first_pass,
                  proposals[-1] if proposals and proposals[-1][1] == k else None)
    for column in (0, 2, 3):
        print("best", column, min(proposals, key=lambda item: (item[column], item[3])))
    for g in (13, 14, 15):
        for k in range(2, 257):
            h = 1+int((k-1)*JOINT/LOW)
            mass = k*(2*h*LOW-(k-1)*JOINT)/(h*(h+1))
            net = 1-(1-mass)**g-D(".002002")-FALSE*mu*g*k-D(2)**-60
            if net > D(".5"):
                slots = k*g*4*32768
                budget = available-4*4700*g*k-D(".0010003")*slots
                print("separate", g, k, float(net), g*k+17, slots, float(budget))
                break


if __name__ == "__main__":
    getcontext().prec = 64
    field_checks()
    boundaries()
    miniature()
    sparse_gate()
    covariance()
    subfields()
    shift_controls()
    counterexamples()
    shift_calendar()
    physical()
