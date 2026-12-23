"""Random affine prime grids with a finite cutoff in the even coordinate."""

from dataclasses import dataclass
from fractions import Fraction
from math import factorial, isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import primorial

from proth_diffusion_filter import PROOF, SETUP, YEAR
from proth_diffusion_pascalcode import alphabet, archive_buckets, tags
from proth_diffusion_pascalrank import packed
from proth_diffusion_scalar import down, monomials, multiply
from proth_diffusion_slope import direct
from proth_diffusion_weightsections import in_delta
from proth_eta import EXPONENT, pentagonal
from proth_eta_paths import substitute

S = 117_000_001
LIMIT = 1 << 25
WIDTH = 1 << 22
LEVELS = 24
K = 22


def wheel():
    """Bound both local products with directed rounding and a separate odd sieve."""
    start = process_time()
    product = primorial(LIMIT) // 6
    assert product.bit_length() == 48_402_918 and product % 3 == 1
    assert product > 17 << (48_402_917 - 4)
    elapsed = process_time() - start
    # Only the bit length and the residue modulo three are needed below.
    del product
    count, dlo, dhi, clo, chi = wheel_products(LIMIT)
    assert count == 2_063_687
    assert arb("0.032396") < dlo < dhi < arb("0.032401")
    assert arb(".954") < clo < chi < arb(".955")
    print(
        "Wheel primes, build CPU, incl. sieve and local bounds",
        count,
        round(elapsed, 5),
        round(process_time() - start, 5),
    )
    print("Density and circle intervals", *(str(v) for v in (dlo, dhi, clo, chi)))


def wheel_products(limit):
    """Enclose the unit density and the signed circle product for an even cutoff."""
    assert limit >= 8192 and limit % 2 == 0
    possible = np.ones(limit // 2, dtype=bool)
    possible[0] = False
    for p in range(3, isqrt(limit) + 1, 2):
        if possible[p // 2]:
            possible[p * p // 2 :: p] = False
    primes = 2 * np.flatnonzero(possible)[1:] + 1
    assert primes[0] == 5
    density = arb(1) / 3
    circle = arb(1)
    large = np.searchsorted(primes, 8192)
    for raw in primes[:large]:
        p = int(raw)
        density *= 1 - arb(1) / p
        circle *= 1 - arb(2 - p % 4) / p
    scale = 1 << 40
    plain = signed = 0
    for i in range(large, len(primes), 32768):
        block = primes[i : i + 32768]
        inverse = scale // block
        plain += int(inverse.sum())
        signed += int(((2 - block % 4) * inverse).sum())
    rounding = arb(len(primes) - int(large)) / scale
    remainder = arb(1) / 8191
    dlo = density * (-arb(plain) / scale - rounding - remainder).exp()
    dhi = density * (-arb(plain) / scale).exp()
    clo = circle * (-arb(signed) / scale - rounding - remainder).exp()
    chi = circle * (-arb(signed) / scale + rounding).exp()
    return len(primes), dlo, dhi, clo, chi


def model():
    """Check endpoint budgets, omitted points, one decoding attempt per batch."""
    m = EXPONENT
    ell = m + 1 - S - 48_402_917
    assert ell == 166_789_890 and ell % 2 == 0
    assert S % 2 and (4 * pow(2, ell, 3) + 1) * pow(2, S, 3) % 3 == 1
    assert (3 * WIDTH * 17).bit_length() < ell
    log2 = arb(2).log()
    assert (m + 3) * log2 > 100_000_000 * arb(10).log()
    ratio = 5 + 3 * arb(WIDTH) * (1 + arb(1) / 1024)
    assert ratio < 2**24
    bits = m + 26
    assert 3 * S - 1 > bits
    # Combined endpoint errors per progression have fewer than radius_bits+30 bits.
    radius_bits = (bits + 1) // 2
    assert S + 48_402_918 + 25 < radius_bits
    assert radius_bits + 30 + 24 + 45 + 1000 < ell
    slack = arb(2) ** -1000
    lo = 1 / (arb(".032401") * bits * log2) - slack
    hi = 1 / (arb(".032396") * (m + 3) * log2) + slack
    pair = hi**2 + slack
    base = WIDTH * lo - WIDTH * (WIDTH - 1) * pair / 2
    # An unwanted p*w^2 with w>LIMIT. Use GRH to 2^50, then count all w^2.
    short_rate = 1 / (arb(".032396") * (m + 3 - 100) * log2)
    false = WIDTH * (short_rate / LIMIT + arb(2) ** -50) + slack
    assert false < arb("2.1e-8")

    # Inclusion-exclusion at the extra analytic sieve. No large sieve is run.
    sieve_bits = 8192
    order = 80
    assert S + 48_402_918 + 3 + order * sieve_bits + 32 + 1000 < (m + 3) // 2
    mass = 4 * (arb(1) / 25 + (arb(sieve_bits) / 25).log())
    assert mass < 24
    local = (arb(4) / 9) * 3 * arb(".032396") * arb(".954")
    extra = (
        4 / (arb.pi() * (sieve_bits * log2 - 4) * local)
        + mass ** (order + 1) / factorial(order + 1)
        + slack
    )
    assert extra < arb(".0055")
    print(
        "Marginal, factorial pair charge, clean lower bound, false marks",
        lo,
        hi,
        WIDTH * (WIDTH - 1) * pair / 2,
        base,
        false,
    )
    print("Extra sieve density bound", extra)
    for height in (23, 24, 25, 26):
        omitted = arb.pi() * ratio * arb(".955") / (9 * 2**height) + slack
        prime_omitted = omitted * extra + slack
        mixed = (WIDTH - 1) * hi * (omitted + false) / 2 + slack
        chance = base - prime_omitted - mixed
        both = 1 - (1 - chance) ** 2
        print(
            "Height, tail, prime tail, mixed loss, one and two draws",
            height,
            omitted,
            prime_omitted,
            mixed,
            chance,
            both,
        )
        if height == LEVELS:
            assert both > arb(".54")
            one_label_tail = arb.pi() * arb(".955") / (3 * 2**height)
            singleton = (
                lo
                - (WIDTH - 1) * pair
                - one_label_tail * extra
                - hi * (omitted + false)
                - slack
            )
            assert singleton > arb("2.47e-8")
            print("Specified singleton, arbitrary fixed label", singleton)
        if height == LEVELS - 1:
            assert both < arb(".5")
    print("Shared odd sections", S - 3 - 2 * LEVELS)
    print(
        "Two-batch acquisition budget at 3x and 4x proof costs",
        [YEAR - SETUP - 3 * factor * PROOF for factor in (3, 4)],
    )


@dataclass(frozen=True)
class Grid:
    s: int
    wheel: int
    length: int
    width: int
    slopes: int

    @property
    def h(self):
        return (
            4 * self.length + (pow(self.wheel << self.s, -1, 3) - 4 * self.length) % 3
        )

    def indices(self, u, v):
        first = self.wheel * (self.h + 3 * u)
        stride = 3 * self.wheel * (self.length + v)
        return range(first, first + stride * self.width, stride)


def certificate(number, s):
    """Base-three half-power, followed by the short-factor discriminant check."""
    modulus = 1 << s
    assert (
        number % 24 == 17 and (number - 1) % modulus == 0 and number < modulus**3 // 2
    )
    if pow(3, number // 2, number) != number - 1:
        return False
    product, total = divmod((number - 1) // modulus, modulus)
    disc = total**2 - 4 * product
    return not product or disc < 0 or isqrt(disc) ** 2 != disc


def odd_twice(bits):
    return down(down(bits >> 1) >> 1)


def chains(precision, max_s):
    """After the first 2H sections every retained level has the same odd suffix."""
    triangle = sum(
        1 << (n * (n + 1) // 2)
        for n in range(isqrt(2 * precision) + 1)
        if n * (n + 1) // 2 < precision
    )
    g = in_delta(triangle, precision)
    r = 0
    tables = {}
    for i in range(1, max_s - 2, 2):
        g = down(g)
        r = odd_twice(r) ^ down(g >> 1)
        g = down(g)
        state = r
        for p in range(i + 1, max_s - 2, 2):
            tables[p + 3, (i + 1) // 2] = state << 1
            state = odd_twice(state)
    return tables


def euler_row(size, height):
    """E^17 sum Delta^e_a = sum z^e_a E^(1 + 16*4^a)."""
    euler = sum(1 << i for i, c in enumerate(pentagonal(1, size)) if c)
    result = 0
    for a in range(height):
        shift = 2 * (4**a - 1) // 3
        if shift >= size:
            break
        stride = 16 * 4**a
        sparse = sum(
            1 << (stride * i) for i in monomials(euler) if stride * i < size - shift
        )
        result ^= multiply(euler, sparse, size - shift) << shift
    return result


def weighted(row, offsets, alpha):
    """Extract the coefficient with the finite geometric multiplier."""
    result = alpha * 0
    for i in reversed(offsets):
        result *= alpha
        if (row >> i) & 1:
            result += 1
    return result


def expected_win(field, lookup, word, primes):
    roots = tags(field, K, word)
    labels = tuple(lookup.get(packed(root.to_list())) for root in roots)
    if not labels or None in labels:
        return Fraction(0)
    return Fraction(sum(primes[i] for i in labels), len(labels))


def controls():
    start = process_time()
    field = alphabet(K)
    alpha = field.gen()
    grids = [Grid(7, 5, 8, 8, 4), Grid(9, 5, 4, 4, 3), Grid(11, 1, 4, 4, 3)]
    precision = 1 << 15
    tables = chains(precision, max(g.s for g in grids))
    made = process_time()
    comparisons = checked = carries = omissions = failures = extra_hits = 0
    certificate_cpu = direct_cpu = euler_cpu = 0
    batches = 0
    for grid in grids:
        s = grid.s
        high = (s - 3) // 2
        labels = grid.indices(grid.length - 1, grid.slopes - 1)
        assert labels[-1] < (precision >> (s - 3))
        length = labels[-1] + 1
        restore = {a: substitute(tables[s, a], length) for a in range(1, high + 1)}
        last = ((labels[-1] << s) - 16) // 24
        before = process_time()
        independent = {a: euler_row(last + 1, a) for a in range(1, high + 1)}
        euler_cpu += process_time() - before
        lookup = {packed((alpha**i).to_list()): i for i in range(grid.width)}
        for v in range(grid.slopes):
            claimed = set()
            for u in range(grid.length):
                row = grid.indices(u, v)
                nums = [1 + (b << s) for b in row]
                assert not claimed.intersection(nums)
                claimed.update(nums)
                locations = [(n - 17) // 24 for n in nums]
                primes = [bool(fmpz(n).is_prime()) for n in nums]
                before = process_time()
                assert primes == [certificate(n, s) for n in nums]
                certificate_cpu += process_time() - before
                before = process_time()
                points = [direct(n) for n in nums]
                direct_cpu += process_time() - before
                checked += len(nums)
                for a in range(1, high + 1):
                    batches += 1
                    counts = [
                        sum(y % (1 << (a + 2)) != 0 for x, y in pairs)
                        for pairs in points
                    ]
                    bits = [c % 2 for c in counts]
                    word = sum(
                        (alpha**i for i, bit in enumerate(bits) if bit), field.zero()
                    )
                    assert word == weighted(restore[a], row, alpha)
                    assert word == weighted(independent[a], locations, alpha)
                    assert bits == [(restore[a] >> j) & 1 for j in row]
                    assert bits == [(independent[a] >> j) & 1 for j in locations]
                    comparisons += len(bits)
                    # An infinite geometric multiplier can include earlier labels.
                    prev = locations[0] - (locations[1] - locations[0])
                    if prev >= 0 and (independent[a] >> prev) & 1:
                        carries += 1
                    actual = expected_win(field, lookup, word, primes)
                    if sum(bits) <= 2:
                        assert set(tags(field, K, word)) == {
                            alpha**i for i, bit in enumerate(bits) if bit
                        }
                    z = sum(primes)
                    missed = sum(
                        prime and not bit
                        for bit, prime in zip(bits, primes, strict=True)
                    )
                    unwanted = sum(
                        bit and not prime
                        for bit, prime in zip(bits, primes, strict=True)
                    )
                    guaranteed = (
                        z
                        - Fraction(z * (z - 1), 2)
                        - missed
                        - Fraction(z * unwanted, 2)
                    )
                    assert actual >= guaranteed
                    omissions += missed
                    extra_hits += unwanted
                    failures += int(z > 0 and actual == 0)
    assert min(carries, omissions, failures, extra_hits) > 0
    print(
        "Chain CPU, full controls CPU",
        round(made - start, 5),
        round(process_time() - start, 5),
    )
    print(
        "Batches, Euler builds, direct squares, direct certificate CPU",
        batches,
        euler_cpu,
        direct_cpu,
        certificate_cpu,
    )
    print(
        "Labels, two-route bits, earlier hits, omitted primes, extra hits, zero successes",
        checked,
        comparisons,
        carries,
        omissions,
        extra_hits,
        failures,
    )
    pseudoprime = 51_540_459_521
    assert pseudoprime == (1 + 8 * 8192) * (1 + 96 * 8192)
    assert pow(3, pseudoprime // 2, pseudoprime) == pseudoprime - 1
    assert not certificate(pseudoprime, 13)

    wanted = [(), (0,), (WIDTH - 1,), (15, WIDTH - 2), (0, WIDTH - 1)]
    words = [sum((alpha**j for j in group), field.zero()) for group in wanted]
    before = process_time()
    assert archive_buckets(field, K, words) == wanted
    print(
        "Full-width tag checks and CPU", len(words), round(process_time() - before, 5)
    )


def circle_checks():
    """Count all residue pairs and the signed dyadic lifts independently."""
    checks = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73):
        norms = [0] * p
        for x in range(p):
            for y in range(p):
                norms[(x * x + y * y) % p] += 1
        sign = 2 - p % 4
        assert norms[1:] == [p - sign] * (p - 1)
        assert norms[0] == p * p - (p - 1) * (p - sign)
        checks += p
    for s in range(5, 13):
        period = 1 << (s - 1)
        counts = [0] * (2 * period)
        for x in range(1, period, 4):
            counts[x * x % (2 * period)] += 1
        for y in range(0, period, 4):
            assert counts[(1 - y * y) % (2 * period)] == 1
            checks += 1
    print("Circle and signed root checks", checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    ctx.threads = 1
    ctx.prec = 140
    started = process_time()
    wheel()
    model()
    circle_checks()
    controls()
    print("Total Python CPU", round(process_time() - started, 5))
