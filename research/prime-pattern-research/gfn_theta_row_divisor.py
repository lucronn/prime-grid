"""Finite row-sum ranks, with the 40-bit sieve information frozen."""

import sys
from itertools import product
from math import gcd, isqrt, prod

from structure import progression_primes, strong_prime_check


def direct_panels():
    total = positive = reflected = 0
    for power, base, x, ys in ((2, 16, 5, (1, 5, 7, 11)), (4, 4, 5, (1, 5, 7, 11)),
                               (8, 2, 1, (1, 5, 7)), (16, 2, 1, (1,))):
        modulus = 2*power
        t0 = base**power
        for y in ys:
            d = x*y
            c = d**power
            cut = (base*d)**(power//2)
            n = c*t0+1
            circle = sum(isqrt(n-z*z)**2 == n-z*z for z in range(2, cut+1, 2)) % 2
            plain = sum(n % a == 0 for a in range(1, cut+1)) % 2
            restricted = sum(n % a == 0 for a in range(1, cut+1, modulus)) % 2
            assert circle == plain == restricted
            positive += circle
            total += 1
            # A small prefix and the last few intervals before the true index.
            for j in range(1, min(33, t0//(3*modulus)+1)):
                t = t0-3*modulus*j
                value = 1+c*t
                fixed = sum(value % a == 0 for a in range(1, cut+1, modulus))
                moving = sum(value % a == 0 for a in range(1, c*t//cut+1, modulus))
                assert (fixed-moving) % 2 == 0
                reflected += 1
    assert 0 < positive < total
    print("Direct physical, positive, reflected", total, positive, reflected)

    # Exhaust small arguments with and without excluding the square diagonal.
    admitted = failures = 0
    for power, base, d in ((2, 128, 1), (2, 64, 5), (4, 8, 1), (4, 8, 5)):
        modulus = 2*power
        c = d**power
        cut = (base*d)**(power//2)
        for t in range(0, base**power, modulus):
            value = 1+c*t
            fixed = sum(value % a == 0 for a in range(1, cut+1, modulus))
            moving = sum(value % a == 0 for a in range(1, c*t//cut+1, modulus))
            diagonal = isqrt(value)
            bad = diagonal**2 == value and diagonal % modulus == 1
            assert (fixed-moving) % 2 == int(bad)
            if t % 3 == 1:
                assert not bad
                admitted += 1
            failures += bad and t > 0
    assert failures
    print("Nonsquare arguments, positive square failures", admitted, failures)


def ceildiv(a, b):
    return (a+b-1)//b


def interval(ds, power, base, top, wheel):
    half = power//2
    stride = 256*wheel
    residue = pow(base, power, stride)
    lead = max(ds)**half
    scale = base**half
    start = ceildiv(top*scale, lead)
    stop = ceildiv((top+1)*scale, lead)
    cuts = {start, stop}
    for d in ds:
        divisor = d**half
        boundary = (start*divisor//scale)+1
        hit = ceildiv(boundary*scale, divisor)
        if hit < stop:
            cuts.add(hit)
    bounds = sorted(cuts)
    first, end = max(zip(bounds, bounds[1:]), key=lambda pair: pair[1]-pair[0])
    lower, upper = (ceildiv(t-residue, stride) for t in (first, end))
    assert 0 <= lower < upper and residue+stride*(upper-1) < base**power
    return lower, upper, stride, residue, scale


def impulses(ds, power, top, wheel, bounds, filtered):
    lower, upper, stride, residue, scale = bounds
    terms = set()
    for d in ds:
        c = d**power
        cutoff = (residue+stride*lower)*d**(power//2)//scale
        assert cutoff == (residue+stride*(upper-1))*d**(power//2)//scale
        assert (cutoff == top) == (d == max(ds))
        for a in range(1, cutoff+1, 2*power):
            if filtered and a > 1:
                # At these small cutoffs every allowed factor is above 17.
                if a <= 17 or any(a % k == 0 for k in range(2, isqrt(a)+1)):
                    continue
            z = gcd(stride*c, a)
            if (1+residue*c) % z:
                continue
            period = a//z
            r = -(1+residue*c)//z * pow(stride*c//z, -1, period) % period
            terms.symmetric_difference_update({(period, r)})
    return terms


def rank(rows):
    pivots = {}
    for value in rows:
        while value:
            index = value.bit_length()
            if index not in pivots:
                pivots[index] = value
                break
            value ^= pivots[index]
    return len(pivots)


def panel(ds, power, base, top, wheel, filtered):
    bounds = interval(ds, power, base, top, wheel)
    low, high, stride, residue, scale = bounds
    terms = impulses(ds, power, top, wheel, bounds, filtered)
    assert sum(period == top for period, _ in terms) == 1
    degree = sum(range(1, top+1, 2*power))
    width = 1 << (degree-1).bit_length()
    origin = ceildiv(low, width)*width
    assert origin+width*width <= high
    length = width*width
    bits = 0
    for period, offset in terms:
        phase = (offset-origin) % period
        copies = ceildiv(length-phase, period)
        bits ^= (((1 << (copies*period))-1)//((1 << period)-1)) << phase
    assert bits.bit_length() <= length
    for pos in (0, 1, width, length//2, length-2, length-1):
        t = residue+stride*(origin+pos)
        if not filtered:
            parity = sum((t*d**power+1) % a == 0 for d in ds
                         for a in range(1, (t*d**(power//2))//scale+1, 2*power))
            assert parity % 2 == ((bits >> pos) & 1)
    mask = (1 << width)-1
    binary = [(bits >> (j*width)) & mask for j in range(width)]
    consecutive = [(bits >> j) & mask for j in range(width)]
    actual = rank(binary)
    assert actual == rank(consecutive) and actual >= top-1
    # Read the same matrix with the raw bit cut. Only positions within
    # a common carry class give a genuine low-by-high Cartesian array.
    groups = {}
    for i in range(width):
        raw = residue + stride*(origin+i)
        group, rem = divmod(raw, width*256)
        groups[group] = groups.get(group, 0) | (1 << i)
        assert (raw + stride*width*(width-1)) % (width*256) == rem
    assert len(groups) <= wheel
    separated = max(rank(value & group for value in binary) for group in groups.values())
    assert separated*wheel >= actual
    assert not impulses(ds+ds, power, top, wheel, bounds, filtered)
    altered = interval(ds, power, base, top, wheel*top)
    nonunits = impulses(ds, power, top, wheel*top, altered, filtered)
    assert not any(period == top for period, _ in nonunits)
    return actual, separated


def finite_panels():
    ys = (5, 7, 11, 13)
    for power, shift, prime in ((2, 52, 41), (4, 32, 41), (8, 22, 97), (16, 15, 97)):
        assert strong_prime_check(prime) and (prime-1) % (2*power) == 0
        results = []
        for xs, wheel, filtered in product(((19,), (19, 23)), (3, 3*17**2), (False, True)):
            ds = [x*y for x in xs for y in ys]
            results.append(panel(ds, power, 1 << shift, prime, wheel, filtered))
        print("L, primitive floor, actual/raw ranks", power, prime-1, results)


def physical():
    primes = progression_primes(1 << 23, (1 << 43)-1)
    old = [p for p in primes if p < 1 << 40]
    eligible = [p for p in primes if p >= 1 << 40]
    assert len(old) == 9748 and len(eligible) >= 45000
    # The six-base checker used on the small controls ends below
    # 2^42. A minus-one witness suffices here since 2^23 > sqrt(p).
    for p in eligible[:45000:503] + [eligible[44999]]:
        assert any(pow(a, (p-1)//2, p) == p-1 for a in range(2, 257))
    wheel_bits = 2+80*len(old)
    half = 1 << 21
    assert 444557*104803 < 2**36 and 2766**2 < 2**23
    span = 8*half-23-wheel_bits-8000000
    for beta in (1990000, 43*45000):
        assert span >= 4*beta+3
        assert beta+44*half < 44*2*half
    print("Wheel primes, higher primes, d last", len(old), len(eligible), eligible[44999])
    print("Wheel charged bits, interval exponent, spare", wheel_bits, span, span-4*1990000)
    print("Binary and raw rank bit exponents", 2*1990000-80, 2*1990000-80-wheel_bits,
          40*45000, 40*45000-wheel_bits)
    assert 3*(1 << 23)*444557*104803 < 2**61
    assert len(old)*500 < 1 << 23


def lattice_keys():
    u = 282601092121
    ys = [u+6+30*j for j in range(2970)]
    keys = [pow(y, 1 << 21, 1 << 37) for y in ys]
    assert len(set(keys)) == len(ys) and keys[0] ^ keys[1295] == 1 << 36
    end = 2052+2969
    bound = 2052*(1+5*2969)
    modulus = 1 << 37
    inv = pow(45, -1, modulus)
    for sign in (-1, 1):
        possible = []
        floor = -bound if sign < 0 else 0
        for s in range((1 if sign < 0 else 2)*end+1):
            high = (1+sign)*u*(u+6)+30*u*s
            if high % 4:
                continue
            c = floor+(-high//4*inv-floor) % modulus
            if c > floor+2*bound or (s == c == 0):
                continue
            possible.append((s, c))
        print("Lattice sign, possible high and low", sign, possible)
        if sign < 0:
            assert possible == [(3310, -16265013)]
            assert (end-3310)*(1+5*(end-3310)) < 16265013
        else:
            assert possible == [(221, 6901115), (8229, 50595279)]
            for s, c in possible:
                x = min(s, end)
                assert 4*s+5*(x*x+(s-x)**2) < 4*c
    a = 5*(u+30*1547)*ys[2825]
    b = 5*(u+30*365)*ys[3]
    assert pow(a, 1 << 21, 1 << 60) ^ pow(b, 1 << 21, 1 << 60) == 1 << 59


def inverse_panels():
    # The fixed-y lookup only uses the normalized low bits as a shortlist.
    ys = [y for y in range(96509, 104804, 2) if y % 3]
    keys = [pow(y, 1 << 22, 1 << 39) for y in ys]
    assert all(k % (1 << 24) == 1 for k in keys)
    assert len(set(keys)) == len(ys) == 2766
    assert keys[0] ^ keys[ys.index(100099)] == 1 << 38
    print("Y distinct at 38 and 39", len({k % (1 << 38) for k in keys}), len(set(keys)))
    missed_low = overcount = mixed = repeated = 0
    for power, base, ds in ((2, 1024, (95, 115, 133, 161)),
                            (2, 16, (5, 7)), (2, 64, (5, 7, 11, 13)),
                            (4, 22, (5, 7)),
                            (8, 8, (1, 2))):
        modulus = base**power
        powers = {d**power: d for d in ds}
        norms = [1+modulus*d**power for d in ds]
        large = max(powers)
        assert large < isqrt(min(norms)) and isqrt(max(norms)) < modulus
        direct = {(d, n//b, b) for d, n in zip(ds, norms)
                  for b in range(1, isqrt(n)+1) if n % b == 0}
        assert len({a for d, a, b in direct}) == len(direct)
        repeated += sum(b > 1 for _, _, b in direct)-len({b for _, _, b in direct if b > 1})
        recovered = set()
        for b in range(1, isqrt(max(norms))+1, 2*power):
            if gcd(b, modulus) != 1:
                continue
            a = pow(b, -1, modulus)
            r = (a*b-1)//modulus
            if b <= large:
                for u, d in powers.items():
                    j, rem = divmod(u-r, b)
                    if rem == 0:
                        assert j >= 0 and a+j*modulus > b
                        recovered.add((d, a+j*modulus, b))
                        missed_low += j > 0
            elif r in powers:
                if a > b:
                    recovered.add((powers[r], a, b))
                else:
                    overcount += 1
        assert recovered == direct
        full_product = prod(norms)
        candidates = {b for _, _, b in direct if b > 1}
        for f, g in product(candidates, repeat=2):
            a = f*g
            if (isqrt(max(norms)) < a <= max(norms) and full_product % a == 0
                    and all(n % a for n in norms)):
                mixed += 1
        print("Inverse power, base, pairs, central", power, base, len(direct),
              sum(b > large for _, _, b in direct))
    print("Missing lifts, extra orientation, mixed products, repeated nontrivial b", missed_low,
          overcount, mixed, repeated)
    assert missed_low and overcount and mixed and repeated


if __name__ == "__main__" and sys.argv[1:] == ["--inverse"]:
    inverse_panels()
elif __name__ == "__main__" and sys.argv[1:] == ["--lattice"]:
    lattice_keys()
elif __name__ == "__main__":
    direct_panels()
    finite_panels()
    physical()
