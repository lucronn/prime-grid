"""An exact test using ordinary two-square counts and small primes only."""

import resource
from math import isqrt, prod

from flint import arb, ctx, fmpz

from grid_inspector_cube_directions import END
from grid_inspector_prune import prime_list

TOP = 332_436_920
LIMIT = 12_011
PRIMES = prime_list(LIMIT)
MODULUS = prod(PRIMES)


def product_ceiling(budget, length):
    # For fixed sum, balancing two positive factors increases their product.
    base, extra = divmod(budget, length)
    return (1 + base) ** (length - extra) * (2 + base) ** extra


def prime_cap(p, modulus, height):
    """First impossible multiplicity of p in 1 + modulus*h, 1 <= h <= height."""
    power = p
    order = 1
    while power <= height:
        order += 1
        power *= p
    while pow(-modulus, -1, power) <= height:
        order += 1
        power *= p
    return order - 1


def cost_lower_bound(length, height, primes, modulus, budget):
    needed = length
    cost = 0
    for p in primes:
        # A lower bound suffices when the tail alone makes the cost too high.
        if cost + needed * (p - 1) > budget + 20_000:
            return cost + needed * (p - 1)
        count = min(needed, prime_cap(p, modulus, height))
        cost += count * (p - 1)
        needed -= count
        if not needed:
            return cost
    raise AssertionError("Insufficient prime range for certification")


def certify():
    exponent = TOP * arb(2).log() / arb(END).log()
    assert 15_740_353 < exponent < 15_740_354
    budget = 15_740_352
    primes = prime_list(40_000)
    assert primes[: len(PRIMES)] == PRIMES and len(PRIMES) == 1440
    assert MODULUS.bit_length() == 17_110
    upper = MODULUS
    for t in primes[len(PRIMES) :]:
        if (t - 1) * arb(upper).log() > budget * arb(t).log():
            break
        upper *= t
    assert t == 12_263 and upper.bit_length() == 17_449
    print("Simple size bound, first omitted prime and bits", t, upper.bit_length())
    remaining = primes[len(PRIMES) :]
    assert remaining[0] == 12_037
    max_length = budget // (remaining[0] - 1)
    margins = []
    for length in range(1, max_length + 1):
        height = (product_ceiling(budget, length) - 1) // MODULUS
        if height:
            cost = cost_lower_bound(length, height, remaining, MODULUS, budget)
            assert cost > budget
            margins.append((cost - budget, length))
    assert max_length == 1307 and len(margins) == 51
    assert min(margins) == (19_272, 1284)
    print(
        "Lengths, positive heights, minimum (margin, length)",
        max_length,
        len(margins),
        min(margins),
    )


def small_audit():
    # Check the multiplicity bound against every admissible height, including
    # instances where the first integer ceiling on the power is too weak.
    comparisons = 0
    for modulus in (2, 6, 30, 210):
        for p in (11, 13, 17):
            for height in (1, 5, 10, 50, 100, 256):
                best = 0
                for h in range(1, height + 1):
                    a, v = modulus * h + 1, 0
                    while a % p == 0:
                        a //= p
                        v += 1
                    best = max(best, v)
                assert prime_cap(p, modulus, height) == best
                comparisons += 1
    # 1+16n^2 has every prime divisor 1 modulo four, even for n not a square.
    # Count x^2+y^2 directly without using its prime divisors.
    hits = [0, 0, 0, 0]
    for n in range(2, 2049, 2):
        label = 1 + 16 * n * n
        count = 0
        for u in range(-n // 2, n // 2):
            val = n * n - u - 4 * u * u
            count += isqrt(val) ** 2 == val
        assert count > 0
        prime = bool(fmpz(label).is_prime())
        assert (count % MODULUS == 1) == prime
        if count % 2 == 1:
            hits[0] += 1
        if count % 6 == 1:
            hits[1] += 1
        if count % 30 == 1:
            hits[2] += 1
        hits[3] += prime
    print("Multiplicity controls", comparisons, "passes mod 2, 6, 30 and primes", hits)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    ctx.threads = 1
    ctx.prec = 128
    certify()
    small_audit()
