"""A common Pell exponent, measured order cancellation, and deterministic sharing bounds."""

from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz, nmod_poly

import grid_pell_normbands as wheel
from grid_pell_six import FIRST, S, WIDTH, forms, primes_through, value


def batch_test():
    """Compare a single common exponent with individual Euler tests."""
    s = 80
    shift = 2 * s + 1
    us = [1 + 10 * i for i in range(256)]
    assert 12 * (11 * us[-1] ** 2) ** 6 < 1 << (shift + 1)
    labels = [fmpz(value(u << s)) for u in us]
    expected = [i for i, n in enumerate(labels) if n.is_prime()]
    start = process_time()
    individual = [i for i, n in enumerate(labels) if pow(fmpz(5), (n - 1) // 2, n) == n - 1]
    assert individual == expected
    print("Individual tests, prime indices and CPU seconds", expected, process_time() - start)
    for size in (2, 4, 8):
        start = process_time()
        length = 0
        for first in range(0, len(labels), size):
            block = labels[first:first + size]
            odd = lcm(*(int(n - 1) >> (shift + 1) for n in block))
            assert odd % 2
            exponent = odd << shift
            length += exponent.bit_length()
            modulus = prod(block)
            common = (pow(fmpz(5), exponent, modulus) + 1).gcd(modulus)
            assert common == prod(labels[i] for i in expected if first <= i < first + size)
        print("Block size, mean exponent bits and CPU seconds",
              size, length * size / len(labels), process_time() - start)


def order_test():
    """Measure exact odd orders on a separate set of reduced prime labels."""
    for s in (4, 8, 12):
        full = five = ratio = 1
        primes = sixteenth = dropped = 0
        for i in range(2048):
            u = 1 + 10 * i
            a = 22 * (u << s) ** 2
            n = 1 + 2 * a * (a - 1) * (a + 1)
            v = (a - 1) * pow(a + 1, -1, n) % n
            assert v == pow(2 * a - 1, 2, n) == pow((a - 1) * pow(a, -1, n), 4, n)
            if not fmpz(n).is_prime():
                continue
            primes += 1
            assert pow(v, (n - 1) // 8, n) == 1
            sixteenth += pow(v, (n - 1) // 16, n) == 1
            odd = 11 * u * u * (a - 1) * (a + 1)
            assert n - 1 == odd << (2 * s + 2)
            divisors = {int(q) for r in (11 * u, a - 1, a + 1) for q, _ in fmpz(r).factor()}
            full = lcm(full, odd)
            for number, base in enumerate((5, v)):
                witness = pow(base, 1 << (2 * s + 2), n)
                order = odd
                for q in divisors:
                    while order % q == 0 and pow(witness, order // q, n) == 1:
                        order //= q
                assert pow(witness, order, n) == 1
                assert all(pow(witness, order // q, n) != 1 for q in divisors if order % q == 0)
                dropped += any((odd // order) % factor == 0 for factor in (a - 1, a + 1))
                if number == 0:
                    five = lcm(five, order)
                else:
                    ratio = lcm(ratio, order)
        print("s, primes, sixteenth powers, full sign cancellations, LCM bits (all, five, ratio)",
              s, primes, sixteenth, dropped, full.bit_length(), five.bit_length(), ratio.bit_length())


def check_powers(primes, s, offset, step, exponent=None):
    """Rule out all high powers of each small prime in the two sign factors."""
    lifted = 0
    for p in primes:
        if p == 2:
            continue
        if step % p == 0:
            modulus = 27 if p == 3 else p
            first = offset if exponent is None else offset + pow(2, exponent, modulus)
            a = 22 * pow(2, 2 * s, modulus) * pow(first, 2, modulus) % modulus
            assert step % modulus == 0 and (a * a - 1) % modulus
            continue
        if p == 11:
            continue
        modulus = p
        while modulus < 1 << 48:
            modulus *= p
        first = offset if exponent is None else offset + pow(2, exponent, modulus)
        start, stride = first % modulus, step % modulus
        scale = 22 * pow(2, 2 * s, modulus) % modulus
        for sign in (-1, 1):
            roots = nmod_poly([sign, 0, scale % p], p).roots()
            assert len(roots) == (2 if pow(-sign * scale, (p - 1) // 2, p) == 1 else 0)
            for root, multiplicity in roots:
                assert multiplicity == 1
                r = int(root)
                precision = p
                while precision < modulus:
                    precision = min(precision * precision, modulus)
                    r = (r - (scale * r * r + sign) * pow(2 * scale * r, -1, precision)) % precision
                assert (scale * r * r + sign) % modulus == 0
                assert (r - start) * pow(stride, -1, modulus) % modulus >= WIDTH
                lifted += 1
    print("Lifted roots avoiding every index", lifted)


def bounds():
    primes = primes_through(wheel.WHEEL)
    represented = forms(wheel.WHEEL)
    base, step = wheel.wheel(primes, represented)
    assert 22 * FIRST ** 2 > 1 << 64 and 2 * S + 64 == 110730936
    assert 22 * (FIRST + 10 * (WIDTH - 1)) ** 2 < 1 << 66
    assert 15 * wheel.B + 6 == 110730936
    assert 2 * (FIRST + 10 * (WIDTH - 1)) < 1 << 32
    assert (base + step * (WIDTH - 1)).bit_length() < wheel.B - 2
    assert 88 * 5 ** 2 < 256 * 4 ** 2
    small = [p for p in primes if p <= 65536]
    assert len(small) == 6542
    check_powers(small, S, FIRST, 10)
    wheel_primes = small + [p for p in primes if p > 65536 and p in represented]
    check_powers(wheel_primes, wheel.S, base, step, wheel.B)
    free = (1 << 33) + 48 * len(small)
    for name, count, sum_bits in [("original", 8357520, 32), ("wheel", 27462784, wheel.B + 2)]:
        loss = 2 * (WIDTH - 1) * 25 + (2 * WIDTH - 3) * sum_bits
        # At 3 the wheel has a repeated factor 9 in one sign.
        bits = 110730936 if name == "original" else 110730932
        bound = count * bits - loss - free
        per_position = 2 * (bound - 332192812) // count
        print(name, "shared lower bits, per input, cancellation bits per input",
              bound, bound // count, per_position)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    start = process_time()
    bounds()
    batch_test()
    order_test()
    print("Total CPU seconds", process_time() - start)
