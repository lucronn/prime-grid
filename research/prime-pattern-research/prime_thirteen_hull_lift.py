"""Prove the size and screen of an affine 100-million-digit junction grid."""

from math import prod

import gmpy2 as g
from flint import arb, ctx, fmpz

from prime_thirteen_hulls import GRID, value
from prime_thirteen_magic_wheel import block_product, enclose, prime_blocks
from structure import primes_through


SHIFT = 10**17
BOUND = DIGITS = 100_000_000
EXPONENT = 187_940_951
TAIL = 10**24
SCALE = 10**46


def coefficient(point):
    return SHIFT + value(point)


def control():
    """Proth's test and independent FLINT decisions on all 2,366 smaller numbers."""
    wheel = int(g.primorial(97))//6
    assert wheel == prod(primes_through(97)[2:])
    winners = []
    for point in sorted(GRID):
        odd = coefficient(point)*wheel
        assert odd % 2 == 1 and odd < 2**255
        number = 1 + (odd << 255)
        assert number % 12 == 5 and 10**129 <= number < 10**130
        assert 1 + (odd << 253) < 10**129 and (1 + (odd << 254)) % 3 == 0
        passed = g.powmod(3, number//2, number) == number-1
        assert passed == bool(fmpz(number).is_prime())
        if passed:
            winners.append(point)
    overlap = sum(bool(fmpz(value(p)).is_prime()) for p in winners)
    assert overlap == 8
    print("Control wheel, wins, also prime on seed board", wheel, len(winners), overlap)
    print("Corner (7, 6, 5)", 1 + (coefficient((7, 6, 5))*wheel << 255))
    assert (7, 6, 5) in winners and len(winners) == 53


def directed_slope(wheel):
    """Use opposite roundings on numerator and denominator for each ratio."""
    numerators = []
    denominators = []
    modes = (g.RoundDown, g.RoundUp)
    for mode in modes:
        with g.context(precision=384, round=mode):
            numerators.append(g.mul_2exp(g.mpfr(wheel), EXPONENT))
            denominators.append(g.mpfr(10)**(DIGITS-70))
    floors = []
    for i, mode in enumerate(modes):
        with g.context(precision=384, round=mode):
            floors.append(int(g.floor(numerators[i]/denominators[1-i])))
    assert floors[0] == floors[1]
    return floors[0]


def independent_slope(head, tail):
    """Rebuild the leading interval and exact residue from a segmented sieve."""
    interval = arb(1)
    residue = 1
    count = 2
    modulus = 12*TAIL
    for block in prime_blocks():
        if block[0] > BOUND:
            break
        primes = [q for q in block if 5 <= q <= BOUND]
        if not primes:
            continue
        count += len(primes)
        part = block_product(primes)
        interval *= enclose(part)
        residue = int(residue*part % modulus)
    assert count == 5_761_455 and residue % 3 == 1
    assert (residue*pow(2, EXPONENT, modulus)) % TAIL == tail
    scaled = interval * arb(2)**EXPONENT / arb(10)**(DIGITS-70)
    assert head < scaled < head+1
    print("Prime count including 2 and 3", count)
    return scaled


def main():
    control()
    wheel = g.primorial(BOUND)//6
    assert wheel.bit_length() == 144_251_800 and wheel % 6 == 1
    head = directed_slope(wheel)
    tail = int((wheel % TAIL)*pow(2, EXPONENT, TAIL) % TAIL)
    print("Scaled slope floor and final 24 digits", head, tail)
    with ctx.workprec(384):
        scale = independent_slope(head, tail)
        seeds = sorted(map(coefficient, GRID))
        assert len(set(seeds)) == len(GRID) == 2366
        assert seeds[-1].bit_length() + wheel.bit_length() <= EXPONENT
        assert all(n % 6 == 5 for n in seeds)
        # One fewer doubling leaves at least the smallest entry too short.
        assert scale*seeds[0]/2 + 1 < 10**69
        for extra in range(3):
            factor = 2**extra
            mod12 = int((wheel % 12) * pow(2, EXPONENT+extra, 12) % 12)
            prefixes = []
            for n in seeds:
                assert (1 + n*mod12) % 12 == (5, 9, 5)[extra]
                prefix = head*n*factor//SCALE
                # One unit at this scale exceeds the contribution of +1.
                assert prefix == ((head+1)*n*factor+1)//SCALE
                assert 10**23 <= prefix < 10**24
                exact = scale*n*factor/SCALE
                assert prefix < exact and exact + arb(1)/SCALE < prefix+1
                prefixes.append(prefix)
            print("Exponent, lowest and highest prefix", EXPONENT+extra, prefixes[0], prefixes[-1])
            n = coefficient((7, 9, 6))
            print("Midpoint", head*n*factor//SCALE, f"{(1+tail*n*factor)%TAIL:024d}")


if __name__ == "__main__":
    main()
