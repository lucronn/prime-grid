"""A mixed quadratic/cubic restriction for the prime family X^2 - X + 1."""

from math import gcd, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly
from gmpy2 import is_prime, powmod


def powers(values, exponent, p):
    """Vectorized modular powers with exact, bounded uint64 products."""
    assert p < 2**32 and int(values.max()) < p
    result = np.ones_like(values)
    while exponent:
        if exponent & 1:
            result = result * values % p
        exponent >>= 1
        if exponent:
            values = values * values % p
    return result


def bits(flags):
    return int.from_bytes(np.packbits(flags, bitorder="little").tobytes(), "little")


def eligible(degree, limit):
    step = 6 * degree
    for k in range(1, (limit - 1) // step + 1):
        p = step * k + 1
        if fmpz(p).is_prime():
            yield p, k


def initial_pairs(values, witness, shifts):
    positive = powers(values % witness, (witness - 1) // 2, witness) == 1
    masks = {sign: bits(positive == sign) for sign in (False, True)}
    for i, factor in enumerate(values):
        for shift in shifts:
            fixed = int(factor) << shift
            require_positive = pow(fixed, (witness - 1) // 2, witness) != 1
            mask = masks[require_positive] & ((1 << i) - 1)
            if mask:
                yield i, shift, mask


def filter_pairs(values, active, p, k):
    """For each first factor, exclude all its forbidden partners in one AND."""
    residues = values % p
    assert not np.any(residues == 0)
    sixth = powers(residues, (p - 1) // 6, p)
    cubes = sixth * sixth % p
    signs = cubes * sixth % p == 1
    two_sign = pow(2, (p - 1) // 2, p) == 1
    two_cube = pow(2, (p - 1) // 3, p)
    masks = {}
    for i, shift, old in active:
        sign = bool(signs[i]) ^ (not two_sign and shift % 2 == 1)
        cube = int(cubes[i]) * pow(two_cube, shift, p) % p
        key = (sign, cube)
        if key not in masks:
            quadratic = signs == (sign ^ bool(k % 2))
            cubic = (cubes == pow(cube, -1, p)) == (k % 3 == 0)
            masks[key] = bits(~(quadratic & cubic))
        kept = old & masks[key]
        if kept:
            yield i, shift, kept


def coefficient(values, i, shift, j):
    return int(values[i]) * int(values[j]) << shift


def design(degree, witness, lower, upper, shifts):
    values = np.array(
        [v for v in range(lower, upper) if fmpz(v).is_prime()], dtype=np.uint64
    )
    assert witness < lower and (witness - 1) // 2 == (degree & -degree)
    active = list(initial_pairs(values, witness, shifts))
    size = sum(mask.bit_count() for _, _, mask in active)
    controls = []
    for index, (p, k) in enumerate(eligible(degree, 2**32 - 1)):
        new = list(filter_pairs(values, active, p, k))
        if not new:
            i, shift, mask = active[0]
            j = (mask & -mask).bit_length() - 1
            a = coefficient(values, i, shift, j)
            print(
                "design",
                degree,
                len(values),
                size,
                "blocked",
                index,
                "first open",
                p,
                k,
                "factors",
                shift,
                values[i],
                values[j],
                "coefficient",
                a,
            )
            return a, p, controls
        active = new
        if index == 0 and degree == 2:
            # Match the strongest single obstruction before optimizing the rest.
            choices = [
                coefficient(values, i, shift, j)
                for i, shift, mask in active
                for j in range(i)
                if (mask >> j) & 1
            ]
            controls = Random(257).sample(choices, 4)
    raise AssertionError("increase the search interval")


def root_count(a, degree, p, k):
    """Independent calculation by the common roots in the X-coordinate."""
    assert p == 6 * degree * k + 1
    if a % p == 0:
        return 0
    x = nmod_poly([0, 1], p)
    relation = x ** (k % 6) - pow(a, degree * k, p)
    return 6 * degree * (x * x - x + 1).gcd(relation).degree()


def full_scale():
    degree = 128 * 3**8
    a, first, _ = design(degree, 257, 259, 2**16, (1, 2, 3))
    assert (a, first) == (385_871_302, 1_894_606_849)
    assert pow(a, 128, 257) == 256
    lower = 310_333_934
    upper = lower + 2**24 - 1
    count = 2**24 - upper // 257 + (lower - 1) // 257

    for v in (lower - 1, lower, upper):
        log10 = arb(10).log()
        main = 2 * degree * arb(a * v**6).log() / log10
        assert main > 2_000
        # Correction from X^2 down to X^2-X+1 has magnitude below 10^-500.
        assert (main - arb("1e-500")).floor() == main.floor()
        print(
            "endpoint", v, main.str(20), "digits", int(main.floor().unique_fmpz()) + 1
        )
    print("population", count)
    rows = list(eligible(degree, 2**33))
    assert rows == [
        (6 * degree * k + 1, k)
        for k in range(1, (2**33 - 1) // (6 * degree) + 1)
        if is_prime(6 * degree * k + 1)
    ]
    roots = [(p, root_count(a, degree, p, k)) for p, k in rows]
    assert next(p for p, n in roots if n) == first
    example = 310_334_510
    assert lower <= example <= upper and example % 257 != 0
    x = pow(a * example**6, degree, first)
    assert x == 863_931_839 and (x * x - x + 1) % first == 0
    blocked_before = [(p, k) for p, k in rows if p < first]
    assert len(blocked_before) == 55
    binary = sum(pow(a, (p - 1) // 2, p) != (-1) ** k % p for p, k in blocked_before)
    print("quadratic blocks", binary, "additional cubic", 55 - binary)
    for stop in (first - 1, 2**31, 2**32, 2**33):
        conditions = [(p, n) for p, n in roots if p <= stop]
        print(
            "profile",
            stop,
            len(conditions),
            sum(n > 0 for p, n in conditions),
            prod(1 - n / p for p, n in conditions),
        )
    probability = (
        arb.const_euler().exp() * arb(first - 1).log() / (arb(10).log() * 10**8)
    )
    print(
        "modeled chance",
        probability.str(8),
        "median tests",
        int((-arb(2).log() / (1 - probability).log()).ceil().unique_fmpz()),
    )


def certify(b, x, n):
    """Check the forced sign and Pocklington witnesses for every prime of B."""
    if powmod(5, (n - 1) // 2, n) != n - 1:
        return False
    assert x * x > n and x == b * b and (n - 1) % x == 0
    for prime, _ in fmpz(b).factor():
        q = int(prime)
        if q == 2:
            continue
        for base in range(5, 100):
            value = powmod(base, (n - 1) // q, n)
            if powmod(value, q, n) != 1:
                return False
            if gcd(value - 1, n) == 1:
                break
        else:
            raise AssertionError("witness search inconclusive")
    return True


def panel(c, primes, start, stop):
    total = screened = hits = 0
    for v in range(start, stop):
        if v % 5 == 0:
            continue
        b = c * v**6
        x = b * b
        n = x * x - x + 1
        kept = all(n % p for p, _ in primes)
        prime = certify(b, x, n)
        assert prime == bool(fmpz(n).is_prime())
        assert kept or not prime
        total += 1
        screened += kept
        hits += prime
    print(c, total, screened, hits)


def reduced():
    a, first, controls = design(2, 5, 4099, 6144, (1,))
    assert first < 4099 and a not in controls
    primes = list(eligible(2, first - 1))
    for c in [a, *controls]:
        assert pow(c, 2, 5) == 4
        for p, k in primes:
            predicted = root_count(c, 2, p, k)
            observed = sum(
                (x * x - x + 1) % p == 0
                for v in range(p)
                for x in [pow(c * pow(v, 6, p), 2, p)]
            )
            assert predicted == observed
            if c == a:
                assert predicted == 0
    for start, stop in ((512, 1536), (1536, 5632)):
        print("panel", start, stop)
        for c in [a, *controls]:
            panel(c, primes, start, stop)


if __name__ == "__main__":
    ctx.prec = 160
    started = process_time()
    full_scale()
    print("full cpu", process_time() - started)
    reduced()
    print("total cpu", process_time() - started)
