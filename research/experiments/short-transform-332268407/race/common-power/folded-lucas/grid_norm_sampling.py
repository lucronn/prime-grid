"""Check unbiased split-prime descent and count simultaneous norm witnesses in Prime Grid."""
from collections import Counter
from math import isqrt, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpq, fmpz

from grid_seven_pixels import pixels
from mersenne_grid_selection import LAST, WIDTH


def split_prime(n):
    """Odd primes splitting in Q(i) and Q(sqrt(-2)) are exactly 1 modulo 8."""
    return n % 8 == 1 and n > 1 and bool(fmpz(n).is_prime())


def sample(limit, rng):
    """Uniform n in (1, limit] with every prime divisor 1 mod 8, by Kalai descent."""
    if limit < 17:
        raise ValueError("The smallest eligible integer is 17")
    chains = 0
    while True:
        chains += 1
        product = 1
        current = limit
        while current != 1:
            current = rng.randrange(1, current + 1)
            if split_prime(current):
                product *= current
                if product > limit:
                    break
        if 1 < product <= limit and rng.randrange(limit) < product:
            return product, chains


def exact_law(limit):
    """Solve the descending-chain transitions exactly, retaining only products <= limit."""
    # The prefix sums all first-step outcomes below the current ceiling.
    prefix = {1: fmpq(1)}
    for m in range(2, limit + 1):
        if split_prime(m):
            # Each self-loop contributes a new factor m and probability 1/m.
            law = {}
            for value, mass in prefix.items():
                while value <= limit:
                    mass /= m
                    law[value] = law.get(value, 0) + mass
                    value *= m
            for value, mass in law.items():
                if value * m <= limit:
                    prefix[value * m] = prefix.get(value * m, 0) + mass
        else:
            # A self-loop leaves the product unchanged, so condition on leaving m.
            law = {value: mass / (m - 1) for value, mass in prefix.items()}
            for value, mass in law.items():
                prefix[value] += mass
    return {n: mass * n / limit for n, mass in law.items() if n > 1}


def representations(n, coefficient, even):
    """List primitive n = a² + coefficient*b² with a positive odd and b positive even."""
    b = even[:isqrt(n // coefficient) // 2]
    rest = n - coefficient * b**2
    a = np.sqrt(rest).astype(np.int64)
    indexes = np.flatnonzero(a**2 == rest)
    indexes = indexes[np.gcd(a[indexes], b[indexes]) == 1]
    return [(int(a[i]), int(b[i])) for i in indexes]


def small_law():
    limit = 1023
    law = exact_law(limit)
    constant = prod(fmpq(p - 1, p) for p in range(2, limit + 1) if split_prime(p))
    even = np.arange(2, isqrt(limit) + 1, 2)
    for n in range(3, limit + 1, 2):
        tuples = prod(sum((a*a + d) % n == 0 for a in range(n)) for d in (1, 2))
        witnesses = prod(len(representations(n, d, even)) for d in (1, 2))
        assert tuples == 4 * witnesses
        assert law.get(n, 0) == (constant / limit if tuples else 0)
    assert all(n % 8 == 1 for n in law)
    assert 17**2 in law and 17 * 41 in law
    rng = Random(17)
    attempts = 0
    for _ in range(256):
        n, used = sample(limit, rng)
        assert n in law
        attempts += used
    print("exact labels, expected chains, actual chains per 256 outputs",
          len(law), float(1 / sum(law.values())), attempts)


def viewer_check():
    even = np.arange(2, isqrt(2**29) + 1, 2, dtype=np.int64)
    census = Counter()
    seen = set()
    sectors = Counter()
    for e in range(7, 30, 2):
        xs, values, flags = pixels(e)
        for x, n, prime in zip(xs.tolist(), values.tolist(), flags.tolist(), strict=True):
            assert n not in seen and n % 8 == 1
            seen.add(n)
            first = representations(n, 1, even)
            second = representations(n, 2, even)
            weight = len(first) * len(second)
            # Independent validation on the tiny displayed values only.
            factors = fmpz(n).factor()
            split = all(q % 8 == 1 for q, _ in factors)
            assert weight == (4**(len(factors) - 1) if split else 0)
            census[prime, weight] += 1
            sectors[prime] += sum(a > b and c*c > 2*d*d
                                  for a, b in first for c, d in second)
            if n == 533567129:
                row, column = divmod(LAST - n, WIDTH)
                print("example e, x, pixel", e, x, column, row)
                print("first and second pairs", first, second)
    assert census == {(False, 0): 2360, (True, 1): 444, (False, 4): 101, (False, 16): 3}
    assert sectors == {True: 120, False: 116}
    print("viewer values", len(seen), "prime flag and witness multiplicity", census)
    print("sector witness counts by prime flag", sectors)


def fixed_panel_bounds():
    ctx.prec = 128
    conductor_bound = 8 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23
    log_x = 100_000_000 * arb(10).log()
    bound = 128 * (log_x - arb(conductor_bound).log())
    assert 29_473_086_552 < bound < 29_473_086_553
    delta = arb(1) / 256
    leading = (arb.const_euler() * delta).exp() * delta.gamma() * log_x
    print("first-prime chain lower bound", bound)
    print("uniform output leading term at log X = 10^8 log(10)", leading)


if __name__ == "__main__":
    started = process_time()
    small_law()
    viewer_check()
    fixed_panel_bounds()
    print("CPU seconds", round(process_time() - started, 3))
