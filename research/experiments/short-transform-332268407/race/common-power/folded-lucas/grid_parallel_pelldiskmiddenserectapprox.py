"""One-sided, low-precision group exclusion from two circles of E4 values."""

from itertools import combinations
from math import comb, gcd, isqrt, prod
from time import process_time

from flint import acb, arb, ctx, fmpz


def coefficient(m, cutoff):
    """Independent coefficient check from ordered integer pairs."""
    total = 0
    for d in range(cutoff + 1, isqrt(m) + 1):
        e, remainder = divmod(m, d)
        if remainder == 0:
            total += d**3
            if d != e:
                total += e**3
    return total


def one_circle(n, bits, cutoff):
    """Average F_B on n points with radius 2^(-bits/n), using conjugacy."""
    assert n % 2 and cutoff >= 1
    two_pi = 2 * arb.pi()
    height = arb(2).log() * bits / two_pi
    total = arb(0)
    for j in range((n + 1) // 2):
        tau = acb(j, height) / n
        q = (tau * acb(0, two_pi)).exp()
        _, a, b, c = acb(0).modular_theta(tau)
        e4 = (a**8 + b**8 + c**8) / 2
        value = (e4 - 1) / 240
        power = q
        for d in range(1, cutoff + 1):
            value -= power * (1 + 4 * power + power**2) / (1 - power) ** 4
            value -= d**3 * power ** (cutoff + 1) / (1 - power)
            power *= q
        total += value.real * (1 if j == 0 else 2)
    return total * 2**bits / n**4


def lower(readings):
    inner, outer = zip(*readings, strict=True)
    result = (len(readings) + 1) * prod(inner)
    for i, value in enumerate(outer):
        result -= value * prod(inner[:i] + inner[i + 1 :])
    return result


def probes():
    labels = (433, 1729, 3889, 15553, 248833)
    bits = 20
    readings = {}
    prime = {n: bool(fmpz(n).is_prime()) for n in labels}
    for n, cutoff in [(n, 1) for n in labels] + [(15553, 8)]:
        start = process_time()
        pair = one_circle(n, bits, cutoff), one_circle(n, bits - 1, cutoff)
        elapsed = process_time() - start
        bound = lower([pair])
        exact = arb(coefficient(n, cutoff)) / n**3
        assert 0 < exact - bound < arb(80) / 2 ** (2 * bits)
        if prime[n]:
            assert bound < 0
        else:
            assert bound > 0
        if cutoff == 1:
            readings[n] = pair
        print(n, cutoff, "lower", bound.str(11), "CPU s", round(elapsed, 4))

    tested = empty = 0
    for size in range(1, len(labels) + 1):
        for group in combinations(labels, size):
            result = lower([readings[n] for n in group])
            if any(prime[n] for n in group):
                assert result < 0
            else:
                assert result > 0
                empty += 1
            if group == (15553, 248833):
                print("Grid pair lower", result.str(11))
            tested += 1
    print("Groups, certified prime-free", tested, empty)


def shift_controls(n, primes):
    """Build a constant-weight shift set and verify every ordered difference."""
    cutoff = 3
    modulus = prod(primes)
    assert gcd(modulus, n) == 1 and modulus < n // 2
    units = [n * (modulus // p) * pow(modulus // p, -1, p) for p in primes]
    shifts = {sum(group) % modulus for group in combinations(units, len(units) // 2)}
    assert len(shifts) == comb(len(primes), len(primes) // 2)
    neighbors = []
    for s in shifts:
        for t in shifts:
            if s == t:
                continue
            m = n + s - t
            assert any(m % p == 0 for p in primes)
            value = coefficient(m, cutoff)
            assert value * (2 * max(primes)) ** 3 > n**3
            neighbors.append(value)
    diagonal = coefficient(n, cutoff)
    print(
        n,
        "shifts, pairs, target, smallest neighbor",
        len(shifts),
        len(neighbors),
        diagonal,
        min(neighbors),
    )


def full_width():
    cutoff = 2**28
    top = 2**32
    k = 10_000_000
    # Prime counts by Rosser and Schoenfeld. Omit primes dividing the label.
    available = top / arb(top).log() - arb("1.25506") * cutoff / arb(cutoff).log()
    assert available - arb(332277508) / 28 > k
    assert 32 * k + 3 < 332192809
    assert k + 1 < 2**24
    # m > 7n/8 gives A_n/A_m < 2^40 for distinct shifts.
    assert (8 * top) ** 3 < 2**40 * 2 * cutoff**2 * 7**3
    print("Single-coordinate rank exceeds 2 to the power", k - 24 - 41)


if __name__ == "__main__":
    ctx.prec = 80
    ctx.threads = 1
    full_width()
    shift_controls(15553, (5, 7, 11, 13))
    shift_controls(248833, (5, 7, 11, 17))
    probes()
