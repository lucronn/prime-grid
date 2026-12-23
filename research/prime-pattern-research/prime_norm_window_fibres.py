"""Replay high-completion blocks, Euler sections, pair bounds and proof calendars."""

from collections import Counter
from decimal import Decimal as D, getcontext
from itertools import product
from math import comb, factorial, gcd, isqrt, pi, prod

from flint import fmpz

from prime_norm_window_gaussian_lifts import (
    ALPHA, DIGIT_CAP, DIGIT_LOSS, EXPONENT, G, GRH_RATE, HEIGHT, LAMBDA,
    LN2, LOSS, SQUARES, YEAR,
)

getcontext().prec = 55
PREFIX = 32_768
MASK = (1 << PREFIX)-1
PAIR = D("35.7")
AREA = D("1.047198")
PI_UPPER = D("3.14159265358979323847")
SMALL = [p for p in range(5, 1025) if fmpz(p).is_prime()]
WHEEL = prod(SMALL)
BOOST = D(WHEEL)/prod(p-1 for p in SMALL)


def pentagonal(i):
    return i*(3*i+1)//2


PENTAGONALS = sorted(pentagonal(i) for i in range(-isqrt(PREFIX), isqrt(PREFIX)+1)
                     if pentagonal(i) < PREFIX)
EULER = sum(1 << i for i in PENTAGONALS)


def layer(j):
    scale = 16*4**j
    return (scale-16)//24, scale


def dilated_product(left, indices, scale):
    value = 0
    for i in indices:
        if i*scale >= PREFIX:
            break
        value ^= left << (i*scale)
    return value & MASK


def coefficients():
    # All positive coordinates with odd a and 4 | b occur once before parity.
    shells = Counter()
    limit = 24*PREFIX+16
    for b in range(4, isqrt(limit)+1, 4):
        j = (b & -b).bit_length()-3
        for a in range(1, isqrt(limit-b*b)+1, 2):
            n, remainder = divmod(a*a+b*b-17, 24)
            if not remainder:
                shells[j] ^= 1 << n

    # P(q)=E(q)P(q²) modulo two. Also check E(q)P(q)=1 directly.
    partition = 1
    for bit in range(PREFIX.bit_length()-1):
        partition = dilated_product(partition, PENTAGONALS, 2**bit)
    assert dilated_product(partition, PENTAGONALS, 1) == 1
    triangles = [3*k*(k+1) for k in range(isqrt(PREFIX//3)+1)]
    full = dilated_product(partition, triangles, 1)
    truncated = 0
    wrong = 0
    for j in range(max(shells)+1):
        shift, scale = layer(j)
        assert ((full ^ truncated) & -(full ^ truncated)).bit_length() == shift+1
        term = dilated_product(EULER, PENTAGONALS, scale)
        assert (term << shift) & MASK == shells[j]
        truncated ^= shells[j]
        wrong ^= term << (shift+(j > 0))
    assert full == truncated
    e3h = dilated_product(dilated_product(full, PENTAGONALS, 1), PENTAGONALS, 2)
    e20 = dilated_product(sum(1 << (4*i) for i in PENTAGONALS if 4*i < PREFIX),
                          PENTAGONALS, 16)
    h4 = sum(1 << (4*i+2) for i in range(PREFIX//4) if full >> i & 1)
    assert e3h == e20 ^ h4
    false = sum(not fmpz(24*i+17).is_prime() for i in range(PREFIX) if full >> i & 1)
    errors = ((wrong ^ full) & MASK).bit_count()
    assert errors and false
    print("prefix, layers, odd, composite odd, bad shifts", PREFIX, len(shells),
          full.bit_count(), false, errors)
    return full, shells


def geometric_bits(count, step):
    return ((1 << (count*step))-1)//((1 << step)-1)


def masked_euler(count, step):
    # Form the prefix of E(q) times the finite geometric polynomial.
    value = EULER
    while count > 1:
        value ^= (value << step) & MASK
        step *= 2
        count //= 2
    return value


def section_parity(top, step, count, j, stats):
    shift, scale = layer(j)
    assert step % scale == 0 and top >= shift
    target, residue = divmod(top-shift, scale)
    roots = [i for i in range(2*scale) if pentagonal(i) % scale == residue]
    assert len(roots) == 2 and roots[0] % 2 != roots[1] % 2
    filtered = masked_euler(count, step//scale)
    wrong_filter = masked_euler(count, step)
    parts = []
    wrong = 0
    for root in roots:
        parity = 0
        bound = isqrt(PREFIX)
        first = (root+bound) % (2*scale)-bound
        for i in range(first, bound+1, 2*scale):
            exponent = pentagonal(i)
            if exponent <= top-shift:
                pos = target-exponent//scale
                parity ^= (filtered >> pos) & 1
                wrong ^= (wrong_filter >> pos) & 1
        parts.append(parity)
    stats["sections"] += 1
    stats["missing branch"] += parts[1]
    stats["old spacing"] += wrong != (parts[0] ^ parts[1])
    return parts[0] ^ parts[1]


def dense_blocks(full, shells):
    stats = Counter()
    for d, loss in ((5, 1), (6, 2), (7, 2)):
        depth = 2**d
        base = 2**(2*(d+loss))
        size = 2**(d+2*loss-3)
        first = (base+3*depth-16)//24
        stride = depth//4
        assert first+stride*(size-1) < PREFIX
        bits = []
        for x in range(size):
            label = base+depth*(3+6*x)+1
            assert label == 24*(first+stride*x)+17
            divisors = prod(e+1 for _, e in fmpz(label).factor())
            bits.append((divisors//2) & 1)
        for w in range(size.bit_length()):
            n = 2**w
            low = size//n
            step = stride*low
            for anchor in range(low):
                bottom = first+stride*anchor
                top = bottom+(n-1)*step
                mask = geometric_bits(n, step)
                expected = sum(bits[anchor::low]) % 2
                assert ((full >> bottom) & mask).bit_count() % 2 == expected
                stats["blocks"] += 1
                stats["low omission"] += bits[anchor]
                stats["high omission"] += bits[anchor+(n-1)*low]
                if n > 1:
                    assert expected == (sum(bits[anchor::2*low]) ^ sum(bits[anchor+low::2*low])) & 1
                for j, shell in shells.items():
                    shift, scale = layer(j)
                    if top >= shift and step % scale == 0 and scale <= 256:
                        got = section_parity(top, step, n, j, stats)
                        assert got == ((shell >> bottom) & mask).bit_count() % 2
    assert all(stats.values())
    print("geometric", dict(stats))


def annuli():
    tests = 0
    for d, loss in ((5, 2), (7, 3), (9, 3), (10, 4)):
        depth = 2**d
        radius = depth*2**loss
        base = radius**2
        size = base//(8*depth)
        counts = Counter()
        for b in range(4, isqrt(7*base//4)+1, 4):
            if b % 3 == 0:
                continue
            j = (b & -b).bit_length()-3
            lo = isqrt(max(0, base-b*b))
            hi = isqrt(7*base//4-b*b-1)
            for a in range(lo+1+(lo % 2), hi+1, 2):
                if a % 3 and (a*a+b*b-1) % (2*depth) == depth:
                    x, rem = divmod(a*a+b*b-base-3*depth-1, 6*depth)
                    assert not rem and 0 <= x < size
                    counts[j] += 1
        for cutoff in range(8):
            spacing = 4*2**cutoff
            total = sum(c for j, c in counts.items() if j >= cutoff)
            ideal = pi/3*size/2**cutoff
            error = 8*radius/(3*depth)+4*(radius/spacing+1)
            assert abs(total-ideal) <= error
            tests += 1
    print("annulus tests, final valuation counts", tests, sorted(counts.items()))


def descend(mask, n, wrong=False):
    address, step = 0, 1
    while step < n:
        child = geometric_bits(n//(2*step), 2*step) << address
        if (mask & child).bit_count() % 2 == 0:
            address += step
        step *= 2
    if wrong:
        return int(f"{address:0{n.bit_length()-1}b}"[::-1], 2)
    return address


def decoder():
    stats = Counter()
    for n in (1, 2, 4, 8):
        selected = [descend(m, n) if m.bit_count() % 2 else None for m in range(1 << n)]
        for mask, leaf in enumerate(selected):
            if leaf is not None:
                assert mask >> leaf & 1
                stats["wrong order"] += not (mask >> descend(mask, n, True) & 1)
        for word in product(range(3), repeat=n):
            mask = sum((v != 0) << i for i, v in enumerate(word))
            c, f = word.count(1), word.count(2)
            leaf = selected[mask]
            good = leaf is not None and word[leaf] == 1
            bad = leaf is not None and not good
            assert good >= c-c*(c-1)-c*f and bad <= f
            stats["words"] += 1
            for new, pos in enumerate(selected):
                # For larger Hamming distances the cost bound of two is automatic.
                distance = (new ^ mask).bit_count()
                if distance > 1:
                    continue
                loss = good and (pos is None or word[pos] != 1)
                gain = not bad and pos is not None and word[pos] != 1
                assert loss+gain <= distance
                stats["neighbors"] += 1
    assert stats["wrong order"]
    print("descent", dict(stats))


def pair_bound():
    log_w = 10_240
    assert WHEEL.bit_length() <= log_w
    log_z = (G-22)//2-200
    assert G-22-200-2*log_z >= 200
    gamma = PI_UPPER**2/9
    for p in SMALL:
        gamma *= 1+1/D(p*p*(p-1))
    gamma *= (D(1)/1024**2).exp()
    leading = 18*(1+D(2)**-190)/(((log_z-log_w)*LN2*GRH_RATE)**2)
    leading *= (D(1)/1024).exp()
    bound = leading*gamma+(D(2)**-100+D(2)**-171)/GRH_RATE**2
    assert bound < PAIR
    print("pair, f product, combined", float(leading), float(gamma), float(bound))
    tests = Counter()
    for n in (8, 16, 32, 64, 128, 256):
        for d in range(1, n+1):
            weight = sum(n-h for h in range(d, n, d))
            assert 2*d*weight <= n*(n-1)
            tests["weighted gaps"] += 1
        average = 0
        for h in range(1, n):
            factor = prod(p*(p-(1 if h % p == 0 else 2))/(p-1)**2 for p in SMALL)
            average += (n-h)*factor
        assert average*2 <= n*(n-1)
    for p in SMALL[:7]:
        for h in range(1, 40):
            for f in (1, 5, 7, 11, 25, 35, 143):
                # The second form is divided by f² after imposing its root.
                if gcd(h, f) % p == 0:
                    assert all((f*f*t-h) % p == 0 for t in range(p))
                    tests["impossible"] += 1
                    continue
                roots = {t for t in range(p) if t*(f*f*t-h) % p == 0}
                assert len(roots) == (1 if h*f % p == 0 else 2)
                tests["local roots"] += 1
    print("sieve", dict(tests))


def wheel_bounds():
    assert WHEEL.bit_length() == 1417 and 4 < BOOST < 5
    fraction = D(WHEEL)/2**WHEEL.bit_length()
    failures = [(2*p-1 if p % 4 == 1 else 1)/D(p*p) for p in SMALL]
    survival = prod(1-x for x in failures)
    upper = survival+sum(failures)**17/factorial(17)
    terms = sum(comb(len(SMALL), j)*2**j for j in range(17))
    assert terms < 2**92
    # The vertical discrepancy is bounded by two periods of each summand.
    assert EXPONENT > 530
    assert D(terms)*(128*D(2)**-500+8*D(2)**-LAMBDA) < D(2)**-68
    area = PI_UPPER/3*upper+D(2)**-65
    alpha = PI_UPPER**2/9*prod(1-1/D(p*p) for p in SMALL)-1
    alpha = alpha*D("1.000001")+D(2)**-32
    log_z = (G-22-WHEEL.bit_length())//2-200
    pair = 18*(1+D(2)**-190)/((log_z*LN2*GRH_RATE)**2)
    pair *= ((2+D(1)/1024)/1024).exp()
    pair += (D(2)**-100+D(2)**-170)/GRH_RATE**2
    assert pair < D("32.064") and alpha < D(".00013")
    assert (1-1/(2*BOOST))**512 < D(2)**-90
    assert G-WHEEL.bit_length()-22 > 0
    print("wheel bits, fraction, boost, alpha, pair", WHEEL.bit_length(),
          float(fraction), float(BOOST), float(alpha), float(pair))
    print("wheel survival, sum, upper, rounded area, terms", float(survival),
          float(sum(failures)), float(upper), float(area), terms)
    return area


def wheel_toys():
    stats = Counter()
    for wheel in (5, 35):
        d, loss = 7, 2
        base = 2**(2*(d+loss))
        g = d+2*loss-3
        depth = 2**d
        span = 2**(g-wheel.bit_length())
        labels = [base+depth*(3+6*x)+1 for x in range(span*wheel)]
        keep = {i for i, label in enumerate(labels) if gcd(label, wheel) == 1}
        assert all(i in keep or not fmpz(label).is_prime() for i, label in enumerate(labels))
        bits = [(prod(e+1 for _, e in fmpz(label).factor())//2) & 1 for label in labels]
        for w in range(span.bit_length()):
            count = 2**w
            width = span//count
            seen = set()
            for c in sorted(i for i in keep if i < wheel):
                for y in range(width):
                    start, step = c+wheel*y, wheel*width
                    positions = range(start, len(labels), step)
                    assert len(positions) == count
                    seen.update(positions)
                    mask = sum(bits[x] << j for j, x in enumerate(positions))
                    if mask.bit_count() % 2:
                        assert bits[start+step*descend(mask, count)]
                        stats["odd"] += 1
                    stats["blocks"] += 1
            assert seen == keep
            stats["bands"] += 1
    print("wheel toys", dict(stats))


def address_controls():
    # Keep only a short initial piece of the j=0 section. Its addresses
    # exceed the entire range of later layers, even at their upper edge.
    stats = Counter()
    for r, wheel in ((11, 1), (14, 5), (16, 35)):
        depth = 2**(r-2)
        g = r-1
        bits = wheel.bit_length() if wheel > 1 else 0
        for width in (1, 2, 3):
            low = 2**(g-width-bits)
            start = next(c for c in range(wheel)
                         if gcd(2**(2*r)+depth*(3+6*c)+1, wheel) == 1)
            block = [(2**(2*r)+depth*(3+6*(start+wheel*low*i))-16)//24
                     for i in range(2**width)]
            assert 2*r-5-width-bits >= r+1
            early = set()
            partition = set()
            for target in block:
                for i in range(2**(r-4)):
                    value, rem = divmod(target-pentagonal(i), 16)
                    if not rem:
                        assert value > max(block)//64 and value not in early
                        early.add(value)
                k = 0
                while 3*k*(k+1) <= target:
                    value = target-3*k*(k+1)
                    assert value not in partition
                    partition.add(value)
                    k += 1
            assert len(early) == len(block)*2**(r-8)
            stats["j=0 private"] += len(early)
            stats["partition"] += len(partition)
    print("addresses", dict(stats))


def schedule(w, cutoff, constant, wheel=False):
    n = 2**w
    boost = BOOST if wheel else D(1)
    z = n*GRH_RATE*boost
    good = z-(D("32.064") if wheel else PAIR)*z*z
    bad = (D(".00013") if wheel else ALPHA)*z
    change = constant*n*boost/2**cutoff if cutoff else D(0)
    if good-change <= bad:
        return None

    def endpoint(b, loss):
        true = good-loss
        odd = true+bad+change-loss
        seed_risk = D(2)**-78 if wheel else D(0)
        return true*(1-(1-odd)**b)/odd-LOSS-DIGIT_LOSS-seed_risk

    def floor(b):
        return min(endpoint(b, D(0)), endpoint(b, change))

    low, high = 0, 4096
    if floor(high) < D(".5"):
        return None
    while high-low > 1:
        mid = (low+high)//2
        if floor(mid) < D(".5"):
            low = mid
        else:
            high = mid
    blocks = high
    slots = n*blocks
    assert (2*boost*slots).ln()-D(2)*2**34/G < -260*LN2
    costs = 4700*blocks+D(".0010003")*slots+1
    remaining = YEAR-75*86400-costs-2*(SQUARES+1)-D(".005")*DIGIT_CAP
    if remaining <= 0:
        return None
    assert floor(low) < D(".5") <= floor(high)
    calls = blocks+w-1
    bits = G-w+511*WHEEL.bit_length() if wheel else G-w
    return (calls, w, blocks, slots, float(floor(low)), float(floor(high)),
            float(remaining), float(remaining/calls), blocks*((bits+7)//8))


def calendar():
    step_bits = 2*EXPONENT-5-22-WHEEL.bit_length()
    assert step_bits > EXPONENT+1 and step_bits > 4+2*29
    assert G == EXPONENT+LAMBDA-3 and HEIGHT == 2*EXPONENT+1
    assert PI_UPPER/3+D(2)**-160 < AREA
    for constant in (AREA, 2*AREA):
        for cutoff in (26, 27, 28, 29, 30, None):
            plans = [schedule(w, cutoff, constant) for w in range(14, 23)]
            feasible = [plan for plan in plans if plan]
            winner = min(feasible) if feasible else None
            print("area, J, winning plan", constant, cutoff, winner)
    area = wheel_bounds()
    for cutoff in (*range(20, 31), None):
        plans = [schedule(w, cutoff, area, True) for w in range(14, 23)]
        winner = min((plan for plan in plans if plan), default=None)
        print("wheel J, winning plan", cutoff, winner)


if __name__ == "__main__":
    pair_bound()
    calendar()
    data, layers = coefficients()
    dense_blocks(data, layers)
    wheel_toys()
    address_controls()
    decoder()
    annuli()
