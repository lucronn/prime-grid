"""Test carry-correct register phases, wheel projections and two scalar ranks."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt

from prime_moment_row import monomial
from prime_norm_half_jump import positive, rank
from prime_norm_half_lottery_window import window
from primitive import divide, multiply


TOY = 127
PERIOD = 2**23 - 1
PHYSICAL = 0x20820CD24A0C145433


def prime_part(value, primes):
    reduced = value
    for prime in primes:
        while reduced % prime == 0:
            reduced //= prime
    return value // reduced, reduced


def character(value, prime):
    result = pow(value, (prime - 1) // 2, prime)
    return -1 if result == prime - 1 else result


def projected_classes(prime, exponent, target):
    axes = (2 + character(target, prime) + character(3 * target, prime)) // 2
    regular = (prime - character(-3, prime) - 2 * axes) // 4
    square_zero_lifts = 1 + sum(
        (prime - 1) * prime**(exponent - 2 * i - 1) // 2
        for i in range(1, (exponent - 1) // 2 + 1)
    )
    return regular * prime**(exponent - 1) + axes * square_zero_lifts


def projections():
    panels = 0
    for prime in (5, 7, 11):
        for exponent in (1, 2, 3):
            modulus = prime**exponent
            first = {4 * x * x % modulus for x in range(modulus)}
            second = {3 * y * y % modulus for y in range(modulus)}
            for target in range(modulus):
                if target % prime:
                    count = sum((target - x) % modulus in second for x in first)
                    assert count == projected_classes(prime, exponent, target)
                    panels += 1
    print("unit projection checks", panels)


def phases():
    assert 47 * 178481 == PERIOD
    assert monomial(PERIOD, PHYSICAL) == 1
    for prime in (47, 178481):
        assert monomial(PERIOD // prime, PHYSICAL) != 1
    counts = [projected_classes(prime, 1, 1) for prime in (47, 178481)]
    assert counts == [13, 44621]
    extra = 47**11 * 178481**3
    assert PERIOD**2 * extra < 2**160
    tail = Fraction(1, 47**12) + Fraction(1, 178481**4) + Fraction(2, 2**100)
    assert tail < Fraction(1, 2**66)
    for delta in (1, 47, 178481, 2 * PERIOD, extra):
        part, high = prime_part(delta, (47, 178481))
        assert part * high == delta
        twist = -pow(high, -1, PERIOD) % PERIOD
        assert monomial(twist * high, PHYSICAL) == monomial(PERIOD - 1, PHYSICAL)
        if part > 1:
            assert gcd(delta, PERIOD) > 1
    for gap in (7, 49):
        orders = [8**r - 1 for r in range(1, gap + 1)]
        works = [order // gcd(gap, order) % 7 == 0 for order in orders]
        assert works == [False] * (gap - 1) + [True]
    print("physical local counts, phase bits, tail upper", counts,
          (PERIOD**2 * extra).bit_length(), float(tail))


def unary_pairs():
    n = 11
    stats = Counter()
    powers = [monomial(j, TOY) for j in range(7)]
    for delta in (1, 2, 7, 14, 49):
        gap = 28 * delta
        part, high = prime_part(delta, (7,))
        low = 28 * part
        twist = -pow(high, -1, 7) % 7
        first = {2 * u * (3 * u - 1) % low for u in range(low)}
        second = {v * (v + 1) // 2 % low for v in range(2 * low)}
        counts = positive(24 * n * gap + 7)
        for anchor in range(delta):
            origin = 5 + 28 * anchor
            top, residue = divmod(origin, low)
            label = 24 * origin + 7
            compatible = sum((residue - x) % low in second for x in first)
            assert compatible == projected_classes(7, {1: 1, 7: 2, 49: 3}[part], label)
            limit = origin + (n - 1) * gap
            control = 0
            for j in range(n):
                if counts[label + 24 * j * gap] % 2:
                    control ^= powers[(n - 1 - j) % 7]
            right = defaultdict(list)
            for v in range(isqrt(2 * limit) + 1):
                b = v * (v + 1) // 2
                if b <= limit:
                    q, r = divmod(b, low)
                    right[r].append((q, powers[twist * q % 7]))
                    stats["right"] += 1
            exact = carryless = folded = 0
            for u in range(-isqrt(limit), isqrt(limit) + 1):
                a = 2 * u * (3 * u - 1)
                if a > limit:
                    continue
                stats["left"] += 1
                q, r = divmod(a, low)
                carry = int(r > residue)
                phase = n - 1 + twist * (q + carry - top)
                for other, weight in right[(residue - r) % low]:
                    stats["low pairs"] += 1
                    slot, remainder = divmod(q + carry + other - top, high)
                    if remainder:
                        continue
                    assert slot >= 0
                    term = divide(multiply(powers[phase % 7], weight), TOY)[1]
                    assert term == powers[(n - 1 - slot) % 7]
                    folded ^= term
                    if slot >= n:
                        stats["high pairs"] += 1
                        continue
                    stats["retained pairs"] += 1
                    exact ^= term
                    carryless ^= divide(multiply(powers[(phase - twist * carry) % 7], weight), TOY)[1]
            assert exact == control
            stats["wrong carry"] += carryless != control
            stats["wrong clip"] += folded != control
            stats["panels"] += 1
    assert stats["wrong carry"] and stats["wrong clip"]
    print("ordinary panels", dict(stats))


def ranks():
    n = 14
    stats = Counter()
    for seed in (1, 11, 13, 32):
        word = window(seed, TOY, n)
        delay = (word & -word).bit_length() - 1
        live = 3 if seed in (11, 13) else 6
        for gap in (7, 14, 21, 28):
            for origin in range(gap):
                mask = sum(((word >> (n - 1 - j)) & 1) << (origin + j * gap)
                           for j in range(n))
                for residues in (range(gap), [r for r in range(gap) if r % 7 < 2]):
                    for height in (6, n):
                        clip = (1 << (height * gap)) - 1
                        rows = ((mask >> (i * gap + r)) & clip
                                for i in range(height) for r in residues)
                        if height == 6:
                            expected = live * len(residues)
                            stats["core"] += 1
                        else:
                            expected = sum(n - delay - (r > origin) for r in residues)
                            stats["clipped"] += 1
                        assert rank(rows) == expected
    print("ranks", dict(stats))


def fixed_unary():
    n = 11
    origin = 5
    for low, high in ((28, 2048), (196, 8192)):
        gap = low * high
        bound = isqrt(n * gap)
        first = {2 * u * (3 * u - 1) for u in range(-bound, bound + 1)}
        second = {v * (v + 1) // 2 for v in range(isqrt(2 * n * gap) + 1)}
        for fixed, residue in ((first, 4), (second, 1)):
            for seed in (1, 32):
                word = window(seed, TOY, n)
                live = [origin + (n - 1 - j) * gap for j in range(n) if word >> j & 1]
                run = longest = ones = 0
                for i in range(high - 1, -1, -1):
                    degree = residue + low * i
                    impulse = live[0] - degree
                    response = sum(target - impulse in fixed for target in live) % 2
                    assert response == (degree in fixed)
                    if response:
                        ones += 1
                        longest = max(longest, run)
                        run = 0
                    else:
                        run += 1
                assert ones and (ones * low)**2 <= 2**8 * gap
                assert ((longest + 1) * 2**5)**2 > gap
                print("low, residue, seed, live, zero run", low, residue, seed, ones, longest)


if __name__ == "__main__":
    phases()
    projections()
    unary_pairs()
    ranks()
    fixed_unary()
