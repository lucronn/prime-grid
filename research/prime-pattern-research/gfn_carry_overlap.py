"""Bound consecutive-field copies when both positions use one midpoint table."""

from collections import Counter
from itertools import product
from math import prod

from gmpy2 import mpz, powmod

from gfn_axis_convolution import DRAW, N, fields, multiply
from gfn_grid_t4 import CASES, divisor, top_bits


def allowed(numerator, denominator, bins, error):
    """Return the exclusive zero endpoint and inclusive one start for midpoint indices."""
    top, bottom = error
    center = (2*bins*numerator+denominator)*bottom
    drift = 2*bins*denominator*top
    divisor = 2*denominator*bottom
    return bins-(center-drift)//divisor, bins-(center+drift)//divisor


def literal(numerator, denominator, bins, error, index):
    top, bottom = error
    value = bottom*(2*bins*numerator+(2*index+1)*denominator)
    drift = 2*bins*denominator*top
    scale = 2*bins*denominator*bottom
    return range((value-drift)//scale, (value+drift)//scale+1)


def joint(left, right):
    a, b = left
    c, d = right
    # Counts for the two binary marginals as nested initial/final intervals.
    return min(a, c), max(0, a-d), max(0, c-b), max(b, d)


def envelope(r, s, modulus, bins, error):
    p, q, u, end = joint(allowed(r, modulus, bins, error), allowed(s, modulus, bins, error))
    return max(p, q)+max(u, bins-end)


def thresholds():
    count = 0
    failures = 0
    for bins, denominator, error in ((4, 40, (1, 10)), (16, 64, (1, 64))):
        for r, s in product(range(denominator), repeat=2):
            rows = Counter()
            for j in range(bins):
                rows.update(product(literal(r, denominator, bins, error, j),
                                    literal(s, denominator, bins, error, j)))
            a, b, c, d = joint(allowed(r, denominator, bins, error),
                               allowed(s, denominator, bins, error))
            assert (a, b, c, bins-d) == tuple(rows[k] for k in product(range(2), repeat=2))
            raw = envelope(r, s, denominator, bins, error)
            gap = min(abs(r-s), s, denominator-s)
            assert raw*denominator <= (bins+3)*denominator-bins*gap
            failures += raw*denominator > bins*(denominator-gap)
            count += 1
    assert failures
    print("Grid pairs, failures dropping discretization and ambiguity", count, failures)


def digits(nums, modulus, radix, bits):
    residual = [r-bit*modulus for r, bit in zip(nums, bits, strict=True)]
    values = [radix*x-(residual[i-1] if i else -residual[-1]) for i, x in enumerate(residual)]
    assert all(v % modulus == 0 for v in values)
    return tuple(v//modulus for v in values)


def toy():
    n, radix, scale, q, bins, error = 4, 6, 5, 17, 4, (1, 10)
    modulus = radix**n+1
    roots = [x for x in range(q) if pow(x, n, q) == q-1]
    assert len(roots) == n and radix not in roots
    bits = list(product(range(2), repeat=n))

    def transform(values):
        return tuple(sum(d*root**i for i, d in enumerate(values)) % q for root in roots)

    checks = ties = full = almost = damaged = 0
    for z, multiplier in product((0, 1, 2, 3, 8, 14, 149, 512), (1, 3)):
        x = scale*z % modulus
        y = scale*multiplier*z*z % modulus
        r = [x*radix**i % modulus for i in reversed(range(n))]
        s = [y*radix**i % modulus for i in reversed(range(n))]
        budget = prod(envelope(a, b, modulus, bins, error) for a, b in zip(r, s, strict=True))
        images = {v: transform(digits(s, modulus, radix, v)) for v in bits}
        assert len(set(images.values())) == len(bits)
        for omit in range(n):
            frequency = Counter(row[:omit]+row[omit+1:] for row in images.values())
            assert max(frequency.values()) <= 2
        matches, changed = {}, {}
        for u in bits:
            incoming = digits(r, modulus, radix, u)
            direct = multiply(incoming, incoming, -1, q)
            assert transform(direct) == tuple(t*t % q for t in transform(incoming))
            target = tuple(t*multiplier*pow(scale, -1, q) % q for t in transform(direct))
            wrong = ((target[0]+1) % q,)+target[1:]
            for v in bits:
                matches[u, v] = sum(a != b for a, b in zip(images[v], target, strict=True))
                changed[u, v] = sum(a != b for a, b in zip(images[v], wrong, strict=True))
        hits, mutations = Counter(), Counter()
        for table in product(range(bins), repeat=n):
            left = [literal(a, modulus, bins, error, j) for a, j in zip(r, table, strict=True)]
            right = [literal(b, modulus, bins, error, j) for b, j in zip(s, table, strict=True)]
            ties += int(any(len(row) > 1 for row in left+right))
            pairs = [(u, v) for u in product(*left) for v in product(*right)]
            hits[min(matches[p] for p in pairs)] += 1
            mutations[min(changed[p] for p in pairs)] += 1
            checks += 1
        for row in (hits, mutations):
            assert row[0] <= budget and row[0]+row[1] <= 2*n*budget
        full += hits[0]
        almost += hits[1]
        damaged += mutations[1]
    # At r=s=1/2, equal bits are forced. Independent draws would give 2^-n.
    same = sum(literal(1, 2, bins, error, i) == literal(1, 2, bins, error, j)
               for i, j in product(range(bins), repeat=2))
    assert same == bins*bins//2 and envelope(1, 1, 2, bins, error) == bins
    assert full and ties and damaged
    print("Toy tables, ambiguous tables, full, distance one, damaged distance one",
          checks, ties, full, almost, damaged)


def profile(x, y, radix, modulus, n):
    r, s, total = x, y, mpz(0)
    for _ in range(n):
        total += min(abs(r-s), s, modulus-s)
        r, s = r*radix % modulus, s*radix % modulus
    assert r == -x % modulus and s == -y % modulus
    return total


def low_digits(value, powers):
    """Unpack a short radix-power remainder with balanced exact divisions."""
    def unpack(block, depth):
        if not depth:
            yield block
            return
        high, low = divmod(block, powers[depth-1])
        yield from unpack(low, depth-1)
        yield from unpack(high, depth-1)
    return list(unpack(value, len(powers)-1))


def lower_bound(left, right, radix):
    return sum(max(0, min(abs(y-x), y, radix-y)-1) for x, y in zip(left, right, strict=True))


def physical(scale):
    # Compare against every actual intervening rational fraction on a small panel.
    checked = 0
    for radix in (6, 10, 16):
        n = 8
        powers = [radix**(1 << j) for j in range(4)]
        modulus = powers[-1]+1
        for x, y in product(range(1, 60, 2), repeat=2):
            left, right = low_digits(x, powers), low_digits(y, powers)
            assert lower_bound(left, right, radix)*modulus <= profile(x, y, radix, modulus, n)*radix
            checked += 1
    print("Low-digit lower bound checks", checked)
    for point in ("four", "one"):
        shift, d, _ = CASES[point]
        radix = mpz(d << shift)**4
        powers = [radix]
        for _ in range(12):
            powers.append(powers[-1]**2)
        small = powers[-1]
        assert 2**156 < radix and scale < 2**186 and 2**28+186 < 156*N
        head = top_bits(point) >> (3197-27)
        assert head.bit_length() == 27
        first = head >> 8
        z = powmod(3, first, small)
        prev = low_digits(z*scale % small, powers)
        totals, tripled = [], 0
        for bit in bin(head)[2+19:]:
            tripled += bit == "1"
            z = (3 if bit == "1" else 1)*z*z % small
            curr = low_digits(z*scale % small, powers)
            totals.append(lower_bound(prev, curr, radix))
            prev = curr
        assert len(totals) == 8 and z == powmod(3, head, small)
        print("Physical shift, tripled, lower bounds rounded down",
              shift, tripled, [int(t//radix) for t in totals])
        assert min(totals) >= 512*radix


def scaled(scale):
    for point in ("four", "one"):
        shift, d, _ = CASES[point]
        radix = mpz(d << shift)**4
        w = divisor(point)
        for n in (64, 128, 256, 512):
            modulus = radix**n+1
            exponent, rem = divmod(mpz(d)**(4*n), w)
            assert not rem
            # The first two mathematical powers are sparse before modular reduction.
            initial = profile(3*scale, 9*scale, radix, modulus, n)
            assert 32*initial < n*modulus
            z, first, pairs = mpz(1), None, []
            for pos, bit in enumerate(exponent.digits(2), 1):
                a = 3 if bit == "1" else 1
                raw = a*z*z
                result = raw % modulus
                if first is None and raw >= modulus:
                    first = pos
                elif first is not None:
                    total = profile(scale*z % modulus, scale*result % modulus, radix, modulus, n)
                    pairs.append((pos, a, total))
                z = result
                if len(pairs) == 12:
                    break
            assert len(pairs) == 12
            assert powmod(3, exponent >> (exponent.bit_length()-pos), modulus) == z
            missed = [p for p, _, g in pairs if 32*g < n*modulus]
            worst = min(g for _, _, g in pairs)
            print("Axis, n, reduction, tripled, minimum G/n, failures", shift, n, first,
                  sum(a == 3 for _, a, _ in pairs), round(float(worst/(n*modulus)), 7), missed)


def campaign(primes):
    slots = 1_578_221*333_192_839 + 3_143_905*2**20
    assert slots < 2**51 and len(primes[6:]) == 5
    assert all((q-1) % (2*N) for q in primes[6:])
    assert 3*N == 384*DRAW
    # ln 2 < .7 by the first five terms of exp(.7). Also e < 4.
    assert 240000+168000+58800+13720+2401 > 2*240000
    for minimum, repairs in ((512, 0), (N//32, N//256)):
        union = 51+64+3+11*repairs
        power = (minimum-384)*10//7-union
        assert power >= (60 if repairs == 0 else 2000)
        print("Minimum G, repairs, log2 union, saving bits", minimum, repairs, union, power)
    for total, work in ((112524.879600, 107220.353782), (113642.206628, 108304.9971)):
        print("Percent coverage for 1% net at all step time or one eleventh", total/work, 11*total/work)


if __name__ == "__main__":
    q_list = fields()
    thresholds()
    toy()
    campaign(q_list)
    scale_factor = mpz(prod(q_list[:6]))
    scaled(scale_factor)
    physical(scale_factor)
