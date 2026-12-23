"""Short exponents that match external readings of the dense terminal product."""

from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import lcm as big_lcm
from gmpy2 import mpz, powmod

from grid_parallel_pelldiskmiddense import SIZE, Q
from grid_radial_chirp import geometric_blocks, unscale
from suffix import schedule

BOUND = 1_000_000
SPECIAL = (65537, 999983, 998244353, 665765279, 2**61 - 1, 2**127 - 1)


def odd_part(n):
    return n // (n & -n)


def substitute(q, depth, period):
    """Smallest positive odd lift multiplied by 2^depth, kept in factored form."""
    assert 0 <= depth < q - 1 and period % 2
    value = powmod(2, q - 1 - depth, period)
    if value % 2 == 0:
        value += period
    assert 0 < value < 2 * period and value % 2 == 1
    return value


def direct(x, modulus, length):
    term = x
    step = pow(x, 30, modulus)
    answer = 1
    for _ in range(length):
        answer = answer * (1 + term) % modulus
        term = term * step % modulus
    return answer


def rectangle(x, modulus, width, height, audit=False):
    """Apply the existing geometric convolution to the entire odd progression."""
    step = pow(x, 30, modulus)
    terms = [x]
    for _ in range(width - 1):
        terms.append(terms[-1] * step % modulus)
    rows, scale = geometric_blocks(
        terms, pow(step, width, modulus), modulus, height, audit
    )
    return unscale(rows, scale, modulus)


def periodic(x, p, length):
    """Divide out full odd-order periods, leaving one short product."""
    order = odd_part(p - 1)
    assert pow(x, order, p) == 1
    bound = order // gcd(order, 30)
    # A multiple of the actual period requires care if the root is imprimitive.
    ratio = pow(x, 30, p)
    block = 1
    power = ratio
    while power != 1:
        power = power * ratio % p
        block += 1
    assert bound % block == 0
    times, tail = divmod(length, block)
    value = pow(1 + pow(x, block, p), times, p)
    return block, tail, value * direct(x, p, tail) % p


def checks():
    total = hits = shared = aliases = words = 0
    for q in (16, 20, 24, 28, 32, 36, 40, 44):
        labels = [1 + ((1 + 30 * j) << q) for j in range(128)]
        modulus = prod(labels)
        primes = [n for n in labels if fmpz(n).is_prime()]
        assert all((pow(3, (n - 1) // 2, n) == n - 1) == (n in primes) for n in labels)
        total += len(labels)
        hits += len(primes)
        shared += int(lcm(*labels) < modulus)
        s = (labels[-1].bit_length() + 1) // 2
        assert (1 + (1 << s)) ** 2 > labels[-1] and s < q
        period = lcm(*(odd_part(j) for j in range(1, 257)))
        exponent = 1 << (q - 1)
        mimic = int(substitute(q, s - 1, period)) << (s - 1)
        for m in range(2, 257):
            assert pow(6, exponent, m) == pow(6, mimic, m)
            words += 1
        for e, expected in ((exponent, prod(primes)), (mimic, 1)):
            x = pow(6, e, modulus)
            value = rectangle(x, modulus, 8, 16, True)
            assert value == direct(x, modulus, 128)
            assert gcd(value, modulus) == expected
            assert all(gcd(value, n) == (n if expected % n == 0 else 1) for n in labels)
        aliases += bool(primes)
    print(
        "Labels, primes, shared rows, changed answers, equal images",
        total,
        hits,
        shared,
        aliases,
        words,
    )


def packed_probes():
    """Check every short probe below the square boundary."""
    comparisons = changes = 0
    for q in (4, 5, 6):
        base = 1 << q
        true = pow(6, base // 2)
        # This exponent is a multiple of the odd part of every unit-group order below the bound.
        limit = (base + 1) ** 2 - 1
        period = lcm(*(odd_part(j) for j in range(1, limit + 1)))
        for m in range(2, limit + 1):
            other = pow(6, (base // 2) * (1 + period), m)
            different = true % m != other
            cofactor = 1 + (m - 1) % base
            possible = False
            if m > cofactor and m % cofactor == 0:
                p = m // cofactor
                exponent = (base // 2) * odd_part(p - 1)
                possible = bool(
                    p % base == 1 and fmpz(p).is_prime() and pow(6, exponent, p) != 1
                )
            assert possible == different
            comparisons += 1
            changes += different
    print("Packed probes checked, changed", comparisons, changes)


def full():
    assert SIZE == 8192 * 16384
    s, _ = schedule(Q, 32)
    assert s == 83_066_437
    # Odd part of lcm(1,...,BOUND), built from the largest power of each odd prime.
    flags = bytearray([1]) * (BOUND + 1)
    for p in range(2, 1001):
        if flags[p]:
            first = p * p
            flags[first::p] = bytes(1 + (BOUND - first) // p)
    powers = []
    for p in range(3, BOUND + 1, 2):
        if flags[p]:
            power = p
            while power <= BOUND // p:
                power *= p
            powers.append(mpz(power))
    while len(powers) > 1:
        level = [a * b for a, b in zip(powers[::2], powers[1::2], strict=False)]
        if len(powers) % 2:
            level.append(powers[-1])
        powers = level
    period = powers[0]
    for p in SPECIAL:
        assert fmpz(p).is_prime()
        period = big_lcm(period, odd_part(p - 1))
    depth = s - 1
    odd = substitute(Q, depth, period)
    assert depth + odd.bit_length() < Q - 1
    print(
        "Odd period bits, new exponent bits, original bits",
        period.bit_length(),
        depth + odd.bit_length(),
        Q,
    )
    for p in SPECIAL:
        actual = pow(6, pow(2, Q - 1, p - 1), p)
        reduced = pow(6, pow(2, depth, p - 1) * int(odd % (p - 1)), p)
        assert actual == reduced
        start = process_time()
        value = rectangle(actual, p, 8192, 16384)
        duration = process_time() - start
        assert value
        if odd_part(p - 1) < 1_000_000:
            block, tail, expected = periodic(actual, p, SIZE)
            assert value == expected
            print(
                "p, product, block, tail, convolution CPU seconds",
                p,
                value,
                block,
                tail,
                duration,
            )
        else:
            print("p, product, convolution CPU seconds", p, value, duration)
    p = 665_765_279
    assert (1 + 301 * pow(2, Q, p)) % p == 0


if __name__ == "__main__":
    ctx.threads = 1
    checks()
    packed_probes()
    full()
