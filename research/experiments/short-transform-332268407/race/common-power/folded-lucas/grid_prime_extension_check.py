"""Bound a fixed menu of pairwise prime extensions and replay toy certificates."""
from itertools import combinations
from math import comb, gcd, isqrt
from random import Random

from flint import arb, ctx, fmpz
from gmpy2 import primorial

from grid_circle_certified import discriminant_allows_prime
from grid_order_new_theta36_screenyield import wheel_ratio
from grid_strip_holdout import small_primes


def menu_bound():
    exponent = 136_279_841
    donor_log = 49_553_701
    cutoff = 1 << 26
    wheel_bits = primorial(cutoff).bit_length()
    assert wheel_bits == 96_805_570
    lower = exponent - 1 + wheel_bits - 1 + 2 * donor_log
    upper = exponent + wheel_bits + 26 + 2 * (donor_log + 1)
    log_two = arb(2).log()
    assert 100_000_000 * arb(10).log() < lower * log_two
    assert upper < 3 * (exponent - 1)
    print("Power-of-two exponents bracketing N, cofactor width", lower, upper, upper - exponent)

    _, ratio = wheel_ratio(cutoff)
    assert ratio < arb("32.09838475883")
    level_log = donor_log // 2 - 128
    log_z = level_log * log_two
    log_t = donor_log * log_two
    # Count prime pairs and prime inputs per integer in [T,2T).
    boundary = arb(2)**(2 * level_log - donor_log) * (1 + log_z)**2
    pairs = 2 * ratio / log_z**2 + boundary
    donors = (1 - arb("0.15") / log_t**2) / (log_t + log_two)
    chance = pairs / donors
    assert chance < arb("0.00000747612")
    for size in (1, 45, 731):
        print("Menu size and probability ceiling", size, (size * chance).str(16))
    needed = int((arb("0.5") / chance).ceil().unique_fmpz())
    slots = (1 + isqrt(1 + 8 * needed)) // 2
    if comb(slots, 2) < needed:
        slots += 1
    assert needed == 66_880 and slots == 367
    assert 2 * (needed - 1) * chance < 1
    assert comb(slots - 1, 2) < needed <= comb(slots, 2)
    print("Minimum menu size and minimum donor slots for one coefficient per pair", needed, slots)


def reduced():
    exponent = 19
    known = (1 << exponent) - 1
    assert fmpz(known).is_prime()
    pool = [int(p) for p in small_primes((1 << 16) - 1) if p >= 1 << 15]
    assert len(pool) == 3030 and all(fmpz(p).is_prime() for p in pool)
    rng = Random(529456)
    total = hits = empty = 0
    for _ in range(256):
        donors = rng.choices(pool, k=10)
        found = 0
        for x, y in combinations(donors, 2):
            k = 6 * x * y
            n = 1 + k * known
            assert n < known**3
            u = pow(2, k, n)
            check = u
            for _ in range(exponent):
                check = check * check % n
            accepted = (check == u and gcd(n, u * (u - 1)) == 1
                        and discriminant_allows_prime(k, known))
            prime = bool(fmpz(n).is_prime())
            assert accepted == prime  # The fixed base happened to succeed at every toy prime.
            found += accepted
            total += 1
        if not found:
            if not empty:
                print("First empty ten-input menu", donors)
            empty += 1
        hits += found
    assert (total, hits, empty) == (11_520, 885, 6)
    print("Toy positions, certificates, empty menus", total, hits, empty)


if __name__ == "__main__":
    ctx.prec = 160
    menu_bound()
    reduced()
