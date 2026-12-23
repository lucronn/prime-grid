"""Scalar replay of the matched two-by-two prime-neighbor experiment."""

from hashlib import sha256
from math import prod

from flint import ctx, fmpz
from gmpy2 import gcd, mpz, next_prime, powmod
import numpy as np

from prime_thirteen_survival_check import OFFSETS, products


MULTIPLIERS = (502, 538)
PANELS = (
    (8, (17, 41, 73, 89), 1_000_000, 14_000_000),
    (16, (97, 113, 137, 193), 15_000_000, 32_000_000),
)


def select_rows(power, a, low, high, screen):
    rows = []
    x = int(next_prime(low - 1))
    while x < high:
        if x % 8 == 1:
            assert fmpz(x).is_prime()
            s = mpz(a * x)
            if all(gcd((d * s)**power + 1, screen) == 1 for d in MULTIPLIERS):
                rows.append(x)
                if len(rows) == 32_768:
                    break
        x = int(next_prime(x))
    rows = rows[:len(rows) // 256 * 256]
    assert rows and rows == sorted(set(rows))
    return rows


def choose(scores, random):
    choices = random.copy()
    for i in range(len(choices)):
        top, bottom = scores[2*i:2*i+2]
        diagonal = top[0] + bottom[1]
        cross = top[1] + bottom[0]
        if diagonal != cross:
            choices[i] = int(cross > diagonal)
    return choices


def freeze(power, factors, low, high, screens):
    assert all(fmpz(p).is_prime() for p in factors)
    a = prod(factors)
    rows = select_rows(power, a, low, high, screens[4096])
    masks = np.empty((len(rows), 2), dtype="<u2")
    deep = np.empty(masks.shape, dtype=np.uint8)
    for i, x in enumerate(rows):
        for j, d in enumerate(MULTIPLIERS):
            base = d * a * x
            masks[i, j] = sum(1 << k for k, offset in enumerate(OFFSETS)
                              if fmpz(base // 2 + offset).is_prime())
            deep[i, j] = gcd(mpz(base)**power + 1, screens[16384]) == 1
    rng = np.random.default_rng(202612233000 + power)
    random = rng.integers(0, 2, size=len(rows)//2, dtype=np.uint8)
    choices = {
        "random": random,
        "dense": choose(np.bitwise_count(masks), random),
        "direct": choose(deep, random),
    }
    print(power, "rows", len(rows), "deep passes", int(deep.sum()))
    samples = {"x": np.asarray(rows, dtype="<u8"), "masks": masks, "deep": deep}
    for name, sample in (samples | choices).items():
        print(power, name, sha256(sample.tobytes()).hexdigest(), flush=True)
    return power, factors, rows, choices, deep


def prime(n, power, x, p):
    """Pocklington with just the x and largest fixed prime powers."""
    known = mpz(x * p)**power
    assert (n - 1) % known == 0 and known**2 > n
    # A common witness forces every prime divisor to be 1 modulo known.
    # A failed Fermat test or a proper divisor proves compositeness.
    for base in range(2, 65):
        t = powmod(base, (n - 1) // x, n)
        if powmod(t, x, n) != 1:
            return False
        if t == 1:
            continue
        if gcd(t - 1, n) != 1:
            return False
        u = powmod(base, (n - 1) // p, n)
        if u != 1:
            return gcd(u - 1, n) == 1
    raise ArithmeticError(f"No joint order witness for x={x}, L={power}, n={n}")


def verify(power, factors, rows, choices, deep):
    a = prod(factors)
    flags = np.empty_like(deep)
    for i, x in enumerate(rows):
        for j, d in enumerate(MULTIPLIERS):
            n = mpz(d * a * x)**power + 1
            flags[i, j] = prime(n, power, x, max(factors))
    assert np.all(flags <= deep)
    print(power, "proved", int(flags.sum()), sha256(flags.tobytes()).hexdigest())
    for name, orientations in choices.items():
        hits = 0
        for i, side in enumerate(orientations):
            hits += int(flags[2*i, side]) + int(flags[2*i+1, 1-side])
        print(power, name, "hits", hits, flush=True)


def main():
    ctx.threads = 1
    assert all(d % 2 == 0 and fmpz(d // 2).is_prime() for d in MULTIPLIERS)
    screens = products((4096, 16384))
    frozen = [freeze(*panel, screens) for panel in PANELS]
    for panel in frozen:
        verify(*panel)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
