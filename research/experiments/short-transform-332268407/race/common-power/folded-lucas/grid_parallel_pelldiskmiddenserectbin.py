"""A uniform ternary order cutoff and a finite-field determinant for prime labels."""

from collections import Counter
from functools import partial
from math import prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz_mod_poly_ctx, fq_default_ctx, nmod_mat
from gmpy2 import f_mod_2exp, gcd, mpz, powmod

from grid_parallel_pelldiskmiddenserectangle import (
    SIDE,
    A,
    B,
    corners,
    direct,
    expected,
)


def long_run(word, width):
    """A run of 40 bits of either kind has 39 consecutive equal neighbors."""
    equal = ~(word ^ (word >> 1)) & ((1 << (width - 1)) - 1)
    for shift in (1, 2, 4, 8, 16):
        equal &= equal >> shift
    return bool(equal & (equal >> 7))


def certify():
    start = process_time()
    v = 69_881_265
    step = 4 * (SIDE - 1)
    log3 = arb(3).log() / arb(2).log()
    margin = (3 * v - B - step) * log3 - A - step
    assert margin > 47 and v * log3 > 48 and v < B
    assert ((v - 1) * log3).floor() == 110_759_182
    precision = 11 * (SIDE - 1) + 48
    width = step + 40
    assert 2 * v > B and 16 * 81 < 2**11
    x = f_mod_2exp((mpz(1) << (A + precision)) // mpz(3) ** (2 * v - B), precision)
    for _ in range(SIDE):
        assert not long_run(int(x >> (precision - width)), width)
        x = f_mod_2exp(81 * x, precision)
    print(
        "Grid positions, precision, margin, CPU s",
        SIDE**2,
        precision,
        margin,
        round(process_time() - start, 4),
    )


def cutoff(labels, b):
    for v in range(1, b, 2):
        u = 3**v
        if all((n - 1) // u % u > (n - 1) // (u * u) + 1 for n in labels):
            return v
    return None


def endpoints(a, b, width, height, labels, v):
    """The caller must certify the proper-divisor exclusion at v beforehand."""
    assert v < b and v % 2
    p = prod(labels, start=mpz(1))
    z = powmod(5, 3 ** (v - 1) << (a + 4 * (width - 1)), p)
    end = powmod(z, 3 ** (b + 4 * (height - 1) - v + 1), p)
    quotient, remainder = divmod(gcd(end - 1, p), gcd(z - 1, p))
    assert remainder == 0
    return quotient


def cycle_determinant(n, step, gamma):
    seen = bytearray(n)
    lengths = Counter()
    for start in range(n):
        if seen[start]:
            continue
        position = start
        length = 0
        while not seen[position]:
            seen[position] = 1
            position = position * step % n
            length += 1
        assert position == start
        lengths[length] += 1
    value = prod(
        (1 - gamma ** (length % 21)) ** count for length, count in lengths.items()
    )
    assert value != 0
    if n == 433:
        matrix = nmod_mat(n, n, 5)
        for i in range(n):
            matrix[i * step % n, i] = 1
        # Reversing the characteristic polynomial gives det(I - z M).
        check = 0
        for coefficient in matrix.charpoly():
            check = check * gamma + int(coefficient)
        assert value == check
    return value


def field_tests():
    f = fmpz_mod_poly_ctx(5)([1, 0, 2, 2, 2, 0, 1])
    gamma = fq_default_ctx(p=5, modulus=f, var="w").gen()
    assert gamma**21 == 1 and gamma**7 != 1 and gamma**3 != 1
    for k in range(3, 22, 3):
        if k % 7:
            t = gamma**k
            assert ((1 - t**3) / (1 - t) ** 3) ** 31 == 3
    total = 0
    product = 1
    result = 1
    for a, b, v in [(4, 3, 1), (4, 7, 5), (8, 7, 5), (16, 3, 1)]:
        (n,), answer, count = expected(a, b, 1, 1)
        # On these tiny examples verify the exclusion by enumeration too.
        u = 3**v
        assert all(n % d for d in range(1 + u, n, u))
        step = pow(5, u // 3, n)
        numerator = cycle_determinant(n, step, gamma)
        denominator = cycle_determinant(n, pow(step, 3, n), gamma)
        residue = (numerator / denominator) ** 31
        assert residue == answer % 5
        result *= residue
        product *= answer
        total += n
        print("Walk n, v, prime, residue", n, v, count, residue)
    assert result == product % 5
    print("States per permutation, combined residue", total, result)


def reduced():
    grids = labels_checked = hits = multi = 0
    for a in range(4, 38, 2):
        for b in range(3, 34, 2):
            if (a // 2 + b // 2) % 2 != 1:
                continue
            for w, h in [(1, 1), (1, 2), (2, 1), (2, 2), (3, 4), (4, 3)]:
                params = a, b, w, h
                labels, answer, size = expected(*params)
                v = cutoff(labels, b)
                if v is None:
                    continue
                assert endpoints(*params, labels, v) == direct(labels) == answer
                grids += 1
                labels_checked += len(labels)
                hits += size
                multi += size > 1
    print(
        "Reduced grids, entries, prime occurrences, multi-hit",
        grids,
        labels_checked,
        hits,
        multi,
    )


def timings():
    for side in (4, 8, 12):
        params = 132, 95, side, side
        labels, answer, size = expected(*params)
        v = cutoff(labels, params[1])
        assert v is not None
        trials = [
            partial(corners, *params, labels),
            partial(endpoints, *params, labels, v),
            partial(direct, labels),
        ]
        samples = [[], [], []]
        for shift in range(6):
            for i in range(3):
                index = (i + shift) % 3
                start = process_time()
                assert trials[index]() == answer
                samples[index].append(1000 * (process_time() - start))
        print(
            "Side, v, hits, four / two / individual ms",
            side,
            v,
            size,
            *(round(median(group), 4) for group in samples),
        )


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    for i in range(41):
        word = ((1 << i) - 1) << 1
        assert long_run(word, 42) == (i >= 40 or i <= 1)
    field_tests()
    reduced()
    timings()
    certify()
