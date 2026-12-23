"""Whole-prefix high-coordinate sums and exact dyadic correction tests."""

from collections import Counter
from fractions import Fraction as Fr
from functools import cache
from itertools import combinations, product
from math import comb, prod
from random import Random

from prime_norm_half_lottery_carries import two_part
from prime_norm_half_lottery_lifts import simple
from prime_norm_half_lottery_orbits import first, second, inverse
from prime_norm_half_lottery_pool import order, rotate, binary_rank
from prime_norm_half_lottery_euler import LOW, HIGH, log_bounds
from structure import primes_through


def mean_grid(h, d, bits):
    c = h-d
    degree = (bits+1+d)//(d+1)
    precision = bits+1+(degree+1).bit_length()
    if c < precision:
        degree = min(degree, (1 << c)-1)
    width = 1 << c if c < precision else 0
    return degree, precision, width


def double_mean(values, width, bits):
    """Twice the mean is integral. For a long suffix use C=0 in the binomials."""
    total = 0
    for j in range(len(values)):
        numerator = 2*values[0]
        divisor = two_part(j+1)
        assert numerator % divisor == 0
        choose = comb(width-1, j) if width else (-1)**j
        total += numerator//divisor*choose*pow((j+1)//divisor, -1, 2 << bits)
        values = [b-a for a, b in zip(values, values[1:])]
    return total % (2 << bits)


def high_sum(h, d, w, target, branch, x, y, bits):
    """Newton expansion of the mean lifted root minus the mean low digit."""
    degree, precision, width = mean_grid(h, d, bits)
    m = 1 << d
    modulus = m << precision
    half = pow(2, h-1, modulus)
    left = (2*x-1)*half % modulus
    bottom = ((2*y-1)*half+w) % modulus
    values = []
    for n in range(degree+1):
        root = inverse(bottom+m*n, target, branch, modulus)
        values.append(((root-left) % modulus)//m)
    total = double_mean(values, width, bits)+1-width
    assert total % 2 == 0
    return (total//2) % (1 << bits)


def actual_outputs(h, d, w, target, branch, x, y, bits):
    size = 1 << h
    left, bottom = size*x-size//2, size*y-size//2
    modulus = size << bits
    return [divmod((inverse(t, target, branch, modulus)-left) % modulus, size)
            for t in range(bottom+w, bottom+size, 1 << d)]


def moment_tests():
    rng = Random(179)
    stats = Counter()
    example = None
    for h in range(3, 11):
        size = 1 << h
        target = (size//2-1)//3 if h % 2 else rng.randrange(size*size)
        for d in range(h+1):
            c = h-d
            w = rng.randrange(1 << d)
            limit = min(7, (1 << c)-1)
            base_x, base_y = rng.randrange(-4, 5), rng.randrange(-5, 6)
            for e, i in product((0, 1), repeat=2):
                x, y = base_x+i, base_y+i
                inputs = actual_outputs(h, d, w, target, e, x, y, h+7)
                original = [a for a, r in inputs]
                for bits in (1, 4, 9, h+4):
                    answer = high_sum(h, d, w, target, e, x, y, bits)
                    assert answer == sum(original) % (1 << bits)
                    stats["Newton sums"] += 1
                weights = {(j, k): [comb(n, j)*comb(r >> d, k)
                                    for n, (a, r) in enumerate(inputs)]
                           for j in range(limit+1) for k in range(limit-j+1)}
                for gap in (1, 4, 32):
                    shifted = actual_outputs(h, d, w, target+size*gap, e, x, y, h+7)
                    assert all(r == t for (_, r), (_, t) in zip(inputs, shifted))
                    increments = [b-a for (a, _), (b, _) in zip(inputs, shifted)]
                    for (j, k), weight in weights.items():
                        loss = (j+k+1).bit_length()-1
                        gain = gap << (c-loss)
                        diff = sum(v*r for v, r in zip(increments, weight))
                        assert diff % gain == 0
                        stats["weighted"] += 1
                        if k == 0 and j+1 == 1 << loss:
                            assert two_part(diff) == gain
                            stats["sharp"] += 1
                    if d == 0 and h % 2 and gap >= 4:
                        square = sum(b*b-a*a for (a, _), (b, _) in zip(inputs, shifted))
                        assert two_part(square) == 2*gap
                        stats["square failures"] += 1
                        if example is None:
                            example = (h, target, e, x, y, gap, square % (gap*size))
    print("sums", dict(stats), "square counterexample", example)


@cache
def double_bernoulli(j):
    if j == 0:
        return Fr(2)
    if j > 1 and j % 2:
        return Fr(0)
    return -sum(comb(j+1, k)*double_bernoulli(k) for k in range(j))/(j+1)


def limiting_sum(d, w, e, bits):
    """Independent power-series check at C=0, using a bit lift and Bernoulli numbers."""
    m = 1 << d
    root = 0
    for j in range(bits+d+1):
        if (3*(first(root, e)+second(w))+1) & (1 << j):
            root += 1 << j
    modulus = 2 << bits
    factor = -pow(12*root+6*e-1, -1, modulus)
    coeff = [root//m, factor*(16*w+3) % modulus]
    for j in range(2, (bits+1+d)//(d+1)+1):
        square = sum(coeff[k]*coeff[j-k] for k in range(1, j))
        coeff.append(factor*m*(6*square+8*(j == 2)) % modulus)
    twice = 1
    for j, value in enumerate(coeff):
        weight = double_bernoulli(j)
        twice += value*weight.numerator*pow(weight.denominator, -1, modulus)
    assert twice % 2 == 0
    return twice % modulus//2


def long_tests():
    stats = Counter()
    bits = 380
    for h in (110_730_997, 166_096_015):
        outputs = []
        for d in (0, 4, 16, 128, 1024):
            # With these parameters T0 = -1/3 at all required low precisions.
            target = -pow(3, -1, 1 << (d+bits+32))
            w = 179 % (1 << d)
            pair = []
            for e in (0, 1):
                value = high_sum(h, d, w, target, e, 2, 3, bits)
                assert value == limiting_sum(d, w, e, bits)
                translated = high_sum(h, d, w, target, e, 3, 4, bits)
                assert value == translated
                children = sum(high_sum(h, d+1, j, target, e, 2, 3, bits)
                               for j in (w, w+(1 << d)))
                assert value == children % (1 << bits)
                stats["subdivisions"] += 1
                pair.append(value)
            if d == 0:
                assert (3*sum(pair)-2) % (1 << bits) == 0
            outputs.append(tuple(a % (1 << 32) for a in pair))
        print("380-bit low words", h, outputs)
    print("long", dict(stats))


def spoofs():
    stats = Counter()
    for s, count in product((7, 10, 14), (2, 4, 8, 16)):
        period = 1 << s
        step = period//(2*count)
        assert step >= 4
        left, right = [], []
        for j in range(count+1):
            base = j*step
            pair = (base, base+period)
            if j % 2:
                pair = pair[::-1]
            left.extend([pair[0]]*comb(count, j))
            right.extend([pair[1]]*comb(count, j))
        assert len(left) == 1 << count
        assert all((a-b) % period == 0 for a, b in zip(left, right))
        # Compress repeated values before evaluating the moment controls.
        difference = Counter(left)
        difference.subtract(right)
        for outcome in (0, 1):
            for taps in (1, period//8):
                hits = sum(n for x, n in difference.items()
                           if x//period == outcome and x % 4 == 0 and x % period < 4*taps)
                assert hits % 2
                stats["opposite"] += 1
        for j in range(2*count+5):
            raw = sum(n*x**j for x, n in difference.items())
            assert raw % (period*step**count) == 0
            loss = max(0, j.bit_length()-1)
            bound = max(0, s-loss)+count*max(0, step.bit_length()-1-loss)
            value = sum(n*comb(x, j) for x, n in difference.items())
            assert value % (1 << bound) == 0
            stats["power and binomial"] += 1
    print("synthetic", dict(stats))


def histogram(h, d, w, target, x, y, period, taps, stats):
    """Factor the full stride-m histogram into two spatial sums on each endpoint."""
    size, m = 1 << h, 1 << d
    width, bottom, left = size//m, size*y-size//2+w, size*x-size//2
    length = width*period
    combined = direct = physical = 0
    phase = []
    for e in (0, 1):
        start = left+(inverse(bottom, target, e, m)-left) % m
        phase.append(((first(start, e)+second(bottom)-target)//m+m*(width-1)) % 2)
        for i in (0, 1):
            vertical = 0
            for v in range(width):
                height = bottom+m*v+size*i
                vertical ^= 1 << (((second(height)-second(bottom))//m) % length)
                low = left+(inverse(height, target, e, size)-left) % size
                for k in range(taps):
                    value = first(low+size*(i+4*k), e)+second(height)-target
                    assert value % size == 0
                    physical ^= 1 << ((value//size) % period)
            for u, k in product(range(width), range(taps)):
                pos = start+m*u+size*(i+4*k)
                shift = (first(pos, e)+second(bottom)-target)//m
                combined ^= rotate(vertical, length, shift)
                if h <= 5:
                    for v in range(width):
                        value = first(pos, e)+second(bottom+m*v+size*i)-target
                        direct ^= 1 << ((value//m) % length)
    if h <= 5:
        assert combined == direct
        stats["direct"] += 1
    projected = sum(((combined >> (width*a)) & 1) << a for a in range(period))
    assert physical == projected
    expected = 4*width-2 if taps == 1 else length//2-2
    assert order(combined, length) == expected
    # Strip off the leading power and inspect the next coefficient by Lucas.
    exponent = expected+1
    second_coeff = sum((combined >> j) & 1 for j in range(exponent, length)
                       if j & exponent == exponent) % 2
    assert second_coeff == phase[0]
    if width > 1:
        assert (order(projected, period) == expected//width) == (phase[0] == 0)
        stats["phase "+str(phase[0])] += 1
    if taps == period//8:
        toggle = combined ^ rotate(combined, length, length//2)
        assert toggle == ((1 << length)-1)//3 << phase[0]
        stats["half pairs"] += length//2
    stats["profiles"] += 1


def profile_tests():
    stats = Counter()
    for h in range(3, 8):
        size = 1 << h
        for target, (x, y) in product((1, first(-7, 0)+second(19)), ((2, 3), (-3, -4))):
            for d in sorted({0, h//2, h-1, h}):
                for period in (8, 2*size, 4*size):
                    for taps, w in product(sorted({1, period//8}), range(1 << d)):
                        histogram(h, d, w, target, x, y, period, taps, stats)
    print("profiles", dict(stats))


def decode(word, size, target):
    survivors = set()
    for a, b in product(word, repeat=2):
        difference = (b-a-2-14*size) % (4*size)
        if difference % 4:
            continue
        z = difference//4
        constant = 2*z*z-z-3*target
        t = simple(56, 13-16*z, constant, constant % 2, size)
        survivors.add(t % (size//2))
    return survivors


def decoder_tests():
    stats = Counter()
    for h in range(3, 12):
        size = 1 << h
        m = size//2
        for x, y, target in ((2, 3, 1), (-4, 1, (m-1)//3), (0, 0, 0)):
            left, bottom = size*x-m, size*y-m
            seen = Counter()
            for w in range(m):
                stats["prefixes"] += 1
                hits = Counter()
                phases = []
                for e in (0, 1):
                    r = left+(inverse(bottom+w, target, e, m)-left) % m
                    phases.append(((first(r, e)+second(bottom+w)-target)//m) % 2)
                    for t in (bottom+w, bottom+w+m):
                        v = left+(inverse(t, target, e, size)-left) % size
                        for i in (0, 1):
                            value = first(v+i*size, e)+second(t+i*size)-target
                            hits[(value//size) % (4*size)] += 1
                if any(phases):
                    continue
                word = tuple(sorted(a for a, n in hits.items() if n % 2))
                assert w in decode(word, size, target)
                seen[word] += 1
                stats["decoded"] += 1
                stats["full weight"] += len(word) == 8
            assert max(seen.values(), default=0) <= 56
            stats["distinct"] += len(seen)
    print("decoder", dict(stats))



def actual_bit(size, t, left, target, period, step, outcome):
    bit = 0
    for e, i in product((0, 1), repeat=2):
        root = inverse(t+i*size, target, e, size*period)
        digit = ((root-left)//size-i) % period
        bit ^= digit % 4 == 0 and digit//step == outcome and digit % step < step//2
    return bit


def selected_words(c, s, x, y, a, twice, stats):
    width, step = 1 << c, 1 << s
    period = 2*step if twice else step
    m = width*step//2
    size = width*m
    target = (size//2-1)//3+a*size
    bottom, left = size*y-size//2, size*x-size//2
    modulus = width*period

    def slope(t):
        root = inverse(t, target, 0, modulus)
        return -(16*t+3)*pow(12*root-1+6*m, -1, modulus) % modulus

    # Recover the first w with the required slope by lifting one bit at a time.
    stride = period//4
    w0 = 0
    for j in range(stride.bit_length()-1):
        if (slope(bottom+w0)+1) & (4 << j):
            w0 += 1 << j
    assert (slope(bottom+w0)+1) % period == 0
    base = inverse(bottom+w0, target, 0, 2*size)
    p = 12*base-1
    derivative = -(16*(bottom+w0)+3)*pow(p, -1, 2*size) % (2*size)
    linear = (derivative+1)//period
    quadratic = -(3*derivative**2+4)*pow(p, -1, 2*size)
    samples = (0, 1, width//2-1, width//2, width-1)
    words = [[], []]
    admitted = 0
    for n, w in enumerate(range(w0, m, stride)):
        delta = slope(bottom+w)
        j = (delta+1)//period
        assert delta == j*period-1
        if s == 3 and j > width//period:
            continue
        root = inverse(bottom+w, target, 0, size*period)
        intercept = (root-left)//m % modulus
        if s != 3:
            scale = 2*stride**2//m
            phase = (base-left)//m+scale*(2*linear*n+quadratic*n*n)
            adjustment = ((base-left) % m-n*stride)//m
            assert (phase+adjustment-intercept) % (2*width) == 0
            stats["phases"] += 1
            if (n+linear) % 2 == 0 or not width//2 <= phase % (2*width) < width:
                continue
            admitted += 1
        for outcome in range(1+twice):
            word = 0
            for v in range(width):
                z = (intercept+delta*v) % modulus
                low = z % (2*width) < width
                if s != 3 and v < width//2:
                    assert low
                high = z//(width*step) == outcome and z % (width*step) < width*step//2
                word |= int(low and high) << v
            for v in samples:
                actual = actual_bit(size, bottom+w+m*v, left, target, period, step, outcome)
                assert actual == (word >> v) & 1
                stats["root checks"] += 1
            words[outcome].append(word)
            if s == 3:
                changes = ((word ^ (word >> 1)) & ((1 << (width-1))-1)).bit_count()
                assert j*step//2-2 <= changes <= j*step//2
            else:
                # A short stride with a circular increment at most the high interval.
                k = min(range(1, 4), key=lambda r: min(r*delta % modulus, -r*delta % modulus))
                distance = min(k*delta % modulus, -k*delta % modulus)
                assert 4*distance <= modulus
                turns = (width//2-1)//k
                changes = sum(((word >> z) ^ (word >> (z+k))) & 1
                              for z in range(0, turns*k, k))
                assert abs(changes*modulus-2*turns*distance) <= 2*modulus
            stats["words"] += 1
    if s != 3:
        if width//2 < 8*scale:
            stats["short windows"] += 1
            stats["short admissions"] += admitted
        else:
            assert admitted == width//(8 if twice else 4), (c, s, twice, admitted)
    for rows in words[:1+twice]:
        if s == 3:
            assert len(set(rows)) >= width//period
        key = ("deep" if s == 3 else "shallow")+(" child" if twice else " parent")
        stats[key+" matrices"] += 1
        stats[key+" distinct"] += len(set(rows))
        stats[key+" ranks"] += binary_rank(rows)


def continuation_tests():
    stats = Counter()
    for c in range(5, 10):
        for s, twice in product((3, c+2), (False, True)):
            for x, y, a in ((2, 3, 0), (-3, 5, 7), (7, -2, 139)):
                selected_words(c, s, x, y, a, twice, stats)
    print("words", dict(stats))


def screen_test():
    n = 32767
    primes = primes_through(2**22+1)[2:]
    small = [p for p in primes if p < 71]
    lower = n
    for j in (1, 2, 3):
        for subset in combinations(small, j):
            modulus = prod(subset)
            lower += n//modulus if j == 2 else -((n+modulus-1)//modulus)

    @cache
    def damage(length):
        best = bound = length
        for j, p in enumerate(small[:12]):
            bound -= length//p
            bound += sum((length+p*q-1)//(p*q) for q in small[:j])
            best = min(best, bound)
        return best

    scale = 1 << 48
    lo = hi = scale
    variance = 0
    for p in reversed(primes[len(small):]):
        variance += (damage((n+p-1)//p)*hi)**2
        lo -= (lo+p-1)//p
        hi -= hi//p
    assert lower == 11934 and lo*1000 >= 284*scale
    assert variance < 390100*scale**2
    _, log_hi = log_bounds(Fr(2))
    bits = 2*(lower*Fr(".284")-64)**2/(390100*log_hi)
    assert bits > Fr("81.7")
    print("screen", len(primes), lower, lo, hi, variance, "tail bits", float(bits))


def physical():
    length = 166_096_399
    coarse = 110_730_990
    short = 83_048_277
    log_lo, _ = log_bounds(Fr(2))
    for h in (110_730_997, 166_096_015):
        rho = length-h
        s = rho-4
        d = (h+s)//2
        c = h-d
        assert 2*d == h+s-1 and c > 2**20+1
        assert 81+2*(length-coarse)-coarse == -91
        assert 2*coarse+1 <= 2*h+1 <= length+h+120
        assert 53+2*(length-short)-length == -102
        assert rho-short-44 < -100
        assert 2*length-17 > length+h+120
        assert 2*length-21-h > 8_388_631+200
        assert s-1-20-64 > 0
        moment_bits = s-64+2**20*(s-1-20-64)
        if s > c:
            phase = 2*s-3-d
            assert c+1-phase == 205 and 3*s-3 >= h+1
            assert s-c > 3
            rank = c//4-110
            assert 2*rank+205+8 < c//2
        else:
            rank = c//4-5
            assert rank+s+4 < c//2 and 2*rank+8 < c//2
        level = (2*length-21-h)//2-110
        tiny = Fr(1, 2**252)
        within = 18*Fr("1.12")*(1+Fr(1, 2**190))/(level*log_lo)**2
        cross = HIGH**2*(1+Fr("106.325")*tiny)+Fr(1, 2**200)
        excess = (HIGH*tiny+within+1023*cross)/(1024*LOW**2)-1
        success = (1-2*excess/(excess+Fr(15, 16)**2)
                   -64*(Fr(1, 2**335)+Fr(1, 2**91))/LOW
                   -Fr(1, 2**73)-Fr(1, 2**70)-Fr(1, 2**100))
        print("physical", h, "c", c, "moment bits", moment_bits, "rank", rank,
              "coarse rank", rho-154, "short rank", rho-155, "probability", float(success))
        assert success > Fr(".92543")



def integrated(coefficients, precision):
    modulus = 1 << precision
    terms = []
    for j, value in enumerate(coefficients, 1):
        power = two_part(j)
        assert value % power == 0
        terms.append((value//power)*pow(j//power, -1, modulus) % modulus)
    return terms


def evaluate_primitive(terms, z, modulus):
    value = 0
    for coeff in reversed(terms):
        value = (value+coeff)*z % modulus
    return value


def square_weights(h, d, w, target, e, x, y, bits, diagonal_bits):
    """Return the quadratic and linear target coefficients and the diagonal change."""
    assert bits <= h+1 and diagonal_bits <= min(bits, h-d+1)
    degree, precision, width = mean_grid(h, d, bits)
    modulus = 1 << precision
    m = 1 << d
    half = pow(2, h-1, m*modulus)
    left = (2*x-1)*half % (m*modulus)
    bottom = ((2*y-1)*half+w) % (m*modulus)
    start = left+(inverse(bottom, target, e, m)-left) % m
    p = 12*start+6*e-1
    vertical = 16*bottom+3
    # Integrate 1/(1+24*m*z) and the rational square of the slope.
    count = 1+(precision-1)//(d+2)
    work = modulus << count.bit_length()
    logarithm = integrated([pow(-24*m, j, work) for j in range(count)], precision)
    denominator = 1+24*(target-second(bottom))
    unit = pow(denominator, -1, work)
    numerator = (vertical**2, 32*m*vertical, 256*m*m)
    slope_square = []
    for j in range(count):
        value = numerator[j] if j < 3 else 0
        if j >= 1:
            value += 24*m*vertical*slope_square[-1]
        if j >= 2:
            value += 192*m*m*slope_square[-2]
        slope_square.append(value*unit % work)
    antiderivative = integrated(slope_square, precision)
    forward, sideways = [], []
    for n in range(degree+1):
        v = start+m*n
        t = bottom+m*n
        residual = (target-first(v, e)-second(t))//m
        z = residual*pow(12*v+6*e-1, -2, modulus) % modulus
        forward.append(evaluate_primitive(logarithm, z, modulus))
        # Invert g(t) on the horizontal interval, including its centered shift.
        value = target-first(v, e)
        root = simple(8, 3, -value, value % 2, m*modulus)
        index = ((root-bottom) % (m*modulus))//m
        sideways.append(evaluate_primitive(antiderivative, n, modulus)
                        -evaluate_primitive(antiderivative, index, modulus))
    linear = double_mean(forward, width, bits) % (1 << bits)
    quadratic = width*pow(p, -2, 1 << bits) % (1 << bits)
    diagonal = double_mean(sideways, width, bits)-2*high_sum(h, d, w, target, e, x, y, bits)
    return linear, quadratic, diagonal % (1 << diagonal_bits)


def square_tests():
    stats = Counter()
    for h in range(3, 11):
        size = 1 << h
        target = (size//2-1)//3+179*size
        for d in range(h+1):
            w = 179 % (1 << d)
            for x, y in ((2, 3), (-5, -2)):
                for e in (0, 1):
                    args = h, d, w, target, e, x, y
                    linear, quadratic, diagonal = square_weights(*args, h+1, h-d+1)
                    before = actual_outputs(*args, h+1)
                    base = sum(a*a for a, _ in before)
                    for gap in (1, -3, 4, 32):
                        after = actual_outputs(h, d, w, target+gap*size, e, x, y, h+1)
                        change = sum(a*a for a, _ in after)-base
                        assert (change-gap*linear-gap*gap*quadratic) % (2*size) == 0
                        stats["target"] += 1
                    other = actual_outputs(h, d, w, target, e, x+1, y+1, h+1)
                    change = sum(a*a for a, _ in other)-base
                    assert (change-diagonal) % (2 << (h-d)) == 0
                    stats["diagonal"] += 1
                    if h-d >= 2:
                        delta = sum((a % 4 == 0)-(b % 4 == 0)
                                    for (a, _), (b, _) in zip(before, other))
                        assert (4*delta-diagonal) % 8 == 0
                        stats["low parity"] += 1
    print("squares", dict(stats))


def collision_test():
    """Search actual small data for equal shifts and different three-bit parities."""
    for h in (3, 5, 7, 9):
        size = 1 << h
        target = (size//2-1)//3
        for x, y in ((2, 3), (-3, 5)):
            seen = {}
            for a in range(2*size):
                signature = []
                parity = 0
                for e, i in product((0, 1), repeat=2):
                    rows = actual_outputs(h, 0, 0, target+a*size, e, x+i, y+i, 3)
                    signature.append((sum(z for z, _ in rows) % 8, sum(z*z for z, _ in rows) % 8))
                    parity ^= sum(z == 0 for z, _ in rows) % 2
                key = tuple(signature)
                if key in seen and seen[key][1] != parity:
                    print("collision", h, x, y, seen[key], (a, parity), key)
                    return
                seen[key] = a, parity
    raise AssertionError("No three-bit collision")


def long_squares():
    for h in (110_730_997, 166_096_015):
        report = []
        for d in (0, 4, 16, 128, 1024):
            target = -pow(3, -1, 1 << (d+420))
            w = 179 % (1 << d)
            for e in (0, 1):
                answer = square_weights(h, d, w, target, e, 2, 3, 380, 380)
                children = [square_weights(h, d+1, j, target, e, 2, 3, 380, 380)
                            for j in (w, w+(1 << d))]
                assert all((a+b-v) % (1 << 380) == 0
                           for (a, b), v in zip(zip(*children), answer))
                assert answer[1] == 0
                if d == 0:
                    report.append(tuple(v % (1 << 32) for v in answer))
        print("380-bit square low words", h, report)



if __name__ == "__main__":
    moment_tests()
    long_tests()
    spoofs()
    profile_tests()
    decoder_tests()
    continuation_tests()
    screen_test()
    physical()
    square_tests()
    collision_test()
    long_squares()
