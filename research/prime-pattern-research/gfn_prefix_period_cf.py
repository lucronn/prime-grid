"""Certify short prefix-pair differences from small moduli at the timing point."""

from math import gcd, isqrt, prod

from flint import arb, ctx

from gfn_prefix_lcm import first_power
from gfn_window_locator import floor_sum


def center(base, squarings):
    """Compute floor(log2(base^(2^squarings))) by outward rounding."""
    lower = upper = base
    shift = 0
    for _ in range(squarings):
        lower, upper = lower**2, upper**2
        drop = max(0, upper.bit_length() - 96)
        lower >>= drop
        upper = -(-upper >> drop)
        shift = 2 * shift + drop
    assert lower.bit_length() == upper.bit_length()
    return shift + lower.bit_length() - 1


def convergent(slope, modulus, bound):
    """Find a residue with signed coefficient of magnitude at least twice bound."""
    prior, value = modulus, slope
    left, coefficient = 0, 1
    while value and abs(coefficient) < 2 * bound:
        quotient, remainder = divmod(prior, value)
        prior, value = value, remainder
        left, coefficient = coefficient, left - quotient * coefficient
    return coefficient, value


def certifies(slope, modulus, bound, coefficient, residue):
    multiple, rem = divmod(residue - coefficient * slope, modulus)
    return (rem == 0 and gcd(coefficient, multiple) == 1
            and abs(coefficient) >= bound
            and (abs(coefficient) + abs(residue)) * bound < modulus)


def count(slope, modulus, bound):
    """Count 1 <= r < bound with slope*r within bound-1 of a multiple."""
    assert 2 * bound < modulus
    high = floor_sum(bound - 1, modulus, slope, slope + bound - 1)
    low = floor_sum(bound - 1, modulus, slope, slope - bound)
    return high - low


def small_moduli():
    total = nonempty = proved = 0
    for modulus in range(9, 128, 2):
        for slope in range(1, modulus):
            if gcd(slope, modulus) != 1:
                continue
            for bound in range(2, min(8, (modulus + 1) // 2)):
                exact = sum(min(r * slope % modulus, -r * slope % modulus) < bound
                            for r in range(1, bound))
                assert exact == count(slope, modulus, bound)
                pair = convergent(slope, modulus, bound)
                if certifies(slope, modulus, bound, *pair):
                    assert exact == 0
                    proved += 1
                total += 1
                nonempty += exact != 0
    assert proved and nonempty
    print("Small moduli cases, nonempty, proved", total, nonempty, proved)


def small_prefixes():
    total = reached = 0
    for h in range(3, 1024, 2):
        length = h.bit_length()
        for dyadic in (4, 6):
            group = h << dyadic
            origin = (group.bit_length() - 1) // 2 - 1
            for unread in range(2, length):
                for gap in range(1, min(unread, 5)):
                    total += 1
                    difference = (h >> (unread - gap)) - (h >> unread)
                    index = 4 * gcd(difference, group // 4)
                    if index**2 < group:
                        continue
                    reached += 1
                    odd = gcd(difference, h)
                    twos = (difference & -difference).bit_length() - 1
                    r = difference // (odd << twos)
                    delta = ((1 << gap) - 1) * h - (difference << unread)
                    assert 0 < abs(delta) < (1 << unread) and delta % odd == 0
                    exponent = unread + twos
                    assert exponent >= origin
                    numerator = r << (exponent - origin)
                    error = delta // odd
                    assert 0 < max(numerator, abs(error)) < (1 << (gap + 3))
                    assert (numerator << origin) + error == ((1 << gap) - 1) * (h // odd)
    assert reached
    print("Small prefix pairs, large indices", total, reached)


def physical():
    primes = (11, 13, 17, 101, 271, 839)
    core = prod(primes)
    assert core == 55_826_137_939
    assert all(all(q % j for j in range(2, isqrt(q) + 1)) for q in primes)
    sides = [first_power(q, 37) for q in primes]
    assert prod(sides).bit_length() == 236 and prod(sides[1:]).bit_length() == 198
    base = core << 4
    top = center(base, 22)
    with ctx.workprec(128):
        direct = (arb(base).log() / arb(2).log() * (1 << 22)).floor().unique_fmpz()
        assert direct is not None and int(direct) == top
    origin = top - 264
    bound = 1 << 2358
    print("Physical center, origin, bound exponent", top, origin, bound.bit_length() - 1)
    for q in primes:
        modulus = first_power(q, 4850)
        slope = pow(2, origin, modulus)
        coefficient, residue = convergent(slope, modulus, bound)
        assert certifies(slope, modulus, bound, coefficient, residue)
        solutions = count(slope, modulus, bound)
        assert solutions == 0
        print("Prime, modulus/coefficient/residue bits, solutions",
              q, modulus.bit_length(), abs(coefficient).bit_length(),
              residue.bit_length(), solutions)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    small_moduli()
    small_prefixes()
    physical()
