"""Separate forward address weights with the phase jump outside the unary image."""

from collections import Counter
from math import gcd, isqrt

from prime_norm_half_jump import positive
from prime_norm_half_lottery_guard import DEPTH, PERIOD
from prime_norm_half_lottery_hasse import pascal
from prime_norm_half_lottery_merge import unary
from theta_decode import Field


def phase(order, primary, step, gap, cut):
    """Inputs may be signed. Only the residues mod order*primary are needed."""
    assert step % primary == 0
    scale = 2*pow(step//primary, -1, order) % order
    inverse = pow(gap, -1, primary)

    def value(x):
        position = (x-cut)*inverse % primary
        quotient = (x-cut-position*gap)//primary
        return (position+scale*quotient) % order

    return value


def physical():
    stats = Counter()
    p, q = 47, 178481
    assert p*q == PERIOD
    assert all(pow(19, (prime-1)//2, prime) == prime-1 for prime in (p, q))
    for i, j in ((0, 0), (1, 0), (0, 1), (4, 2), (11, 3)):
        primary = p**(i+1)*q**(j+1)
        modulus = primary*PERIOD
        # Preserve the full primary part and use a synthetic coprime cofactor.
        gap = pow(2, DEPTH, modulus)
        step = 11*pow(2, 117_521_797, modulus)*primary % modulus
        assert modulus.bit_length() <= 160
        full = phase(PERIOD, primary, step, gap, 3)
        pieces = [(prime, phase(prime, part, step, gap, 3))
                  for prime, part in ((p, p**(i+1)), (q, q**(j+1)))]
        for u in (-289, -11, -1, 0, 1, 3, 5, 113, 1777):
            a = 2*u*(3*u-1)
            assert (1+6*a) == (6*u-1)**2
            assert full(a+modulus) == full(a)
            for row in (0, 1, 2**21-1, 2**22-1):
                for height in (0, 1):
                    x = a-row*step-height*gap
                    index = 2*row+height
                    assert (full(a)-full(x)) % PERIOD == index % PERIOD
                    for prime, part in pieces:
                        assert (part(a)-part(x)) % prime == index % prime
                        stats["individual differences"] += 1
                        stats["individual weight differs"] += full(x) % prime != part(x)
                    stats["address differences"] += 1
        assert (full(3)-full(3-gap)) % PERIOD != 1
    assert stats["individual weight differs"]
    assert 2**66*(p**12+q**4)*2**128 < (2**128-2**66)*p**12*q**4
    print("phase endpoints", dict(stats))


def planes(field, items, size):
    tape = [0]*field.degree
    for position, value in items:
        for i in range(field.degree):
            if value >> i & 1:
                tape[i] ^= 1 << (position % size)
    return [pascal(bitplane, size) for bitplane in tape]


def coefficient(field, left, right, size, target):
    lhs = planes(field, left, size)
    rhs = planes(field, right, size)
    word = 0
    for j, plane in enumerate(rhs):
        clipped = plane & ((1 << (target+1))-1)
        reverse = int(format(clipped, f"0{target+1}b")[::-1], 2)
        for i, other in enumerate(lhs):
            if (reverse & other).bit_count() % 2:
                word ^= field.mul(1 << i, 1 << j)
    return word


def read(field, left, right, h, gap, unit, origin, divisor, wrap=False):
    size = gap//divisor
    target = size-1-3*(4//divisor)
    shift = target-unit*(origin//divisor)
    lhs = [(unit*(a//divisor)+shift, field.power(2, h(a))) for a in left]
    rhs = []
    for b in right:
        argument = (origin-b) % gap if wrap else origin-b
        rhs.append((unit*(b//divisor), field.power(2, -h(argument))))
    return coefficient(field, lhs, rhs, size, target)


def normalized(right, limit):
    upper = (limit-1)//4
    bound = isqrt(upper)+1
    signed = [4*(8*t*t+3*t)+1 for t in range(-bound, bound+1) if 8*t*t+3*t <= upper]
    assert sorted(signed) == [b for b in right if b % 4 == 1]
    return signed


def small():
    field = Field(3)
    assert field.generator() == 2
    stats = Counter()
    for gap, step, primary in ((8192, 700, 7), (16384, 2100, 7), (32768, 4900, 49)):
        h = phase(7, primary, step, gap, 2)
        bad = phase(7, primary, step, gap, 0)
        period = 7*primary
        for x in range(period):
            assert h(x) == h(x-period)
            assert (h(x+step)-h(x)) % 7 == 2
            exceptional = (x+gap-2) % primary == 0
            assert ((h(x+gap)-h(x)) % 7 != 1) == exceptional
            stats["phase classes"] += 1
            stats["jumps"] += exceptional
        for m in range(1, period):
            assert m//gcd(m, step) % 7
            assert any(h(x+m) != h(x) for x in range(period))
            stats["short periods rejected"] += 1
        if primary > 7:
            assert step//7 % 7 == 0
            stats["first power failures"] += 1

        direct = positive(24*3*gap+7)
        unit = pow(step//4, -1, gap//4)
        origins = [e for e in range(1, 512, 4) if (24*(e+2*gap)+7) % 25 in (5, 10, 15, 20)]
        assert len(origins) >= 8
        for origin in origins[:8]:
            limit = origin+3*step+gap
            assert 2*limit < 3*gap
            first, second = unary(limit)
            left = [a for _, a in first]
            right = [b for _, b in second]
            reduced = normalized(right, limit)
            expected = 0
            for i in range(4):
                e = origin+i*step
                assert direct[24*(e+2*gap)+7] == 0
                for j in (0, 1):
                    if direct[24*(e+j*gap)+7] % 2:
                        expected ^= field.power(2, 2*i+j)
                    stats["labels"] += 1
            assert read(field, left, right, h, gap, unit, origin, 1) == expected
            assert read(field, left, reduced, h, gap, unit, origin, 4) == expected
            stats["words"] += 1
            stats["bad cut"] += read(field, left, reduced, bad, gap, unit, origin, 4) != expected
            stats["wrong reduction"] += read(field, left, reduced, h, gap, unit, origin, 4,
                                            wrap=True) != expected
            stats["triangular terms"] += len(right)
            stats["signed terms"] += len(reduced)

        # The Pascal dual of the four-address interval has largest index size-4.
        size = gap//4
        mask = 15
        dual = int(format(pascal(mask << (size-4), size), f"0{size}b")[::-1], 2)
        assert dual.bit_length()-1 == size-4
        stats["dual orders"] += 1
    assert stats["bad cut"] and stats["wrong reduction"]
    print("toy", dict(stats))


if __name__ == "__main__":
    physical()
    small()
