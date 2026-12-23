"""A primorial Proth row and a limit on local filters of the direct y sweep."""

import ctypes
from fractions import Fraction
from math import gcd, isqrt, prod
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import arb, ctx, fmpz, fq_default_ctx

from grid_parallel_pelldisk import prime_segments
from grid_parallel_pelldiskmiddensealign import blocks, native_sweep
from grid_parallel_pelldiskmidpowers import readings, recover
from sieve import prime_stats

Q = 166_096_406
H = 2**24 - 1
B = 115_140_299


def progression(radius, width, wheel):
    """Use one-based labels. The constant is chosen at the lower threshold."""
    assert 120 * width * wheel < radius
    start = (radius // 4 + wheel - 1) // wheel
    start += (19 * pow(int(wheel % 30), -1, 30) - start) % 30
    first = wheel * start
    step = 30 * wheel
    last = first + step * (width - 1)
    assert radius // 4 <= first < radius // 4 + step
    assert last < radius // 2 and first % 30 == 19 and radius % 120 == 64
    return int(start), first, last


def correction(p):
    """Twice the allowed y count minus p. Both characters have period dividing 60."""
    return 1 + gmp.kronecker(12, p) - gmp.kronecker(-60, p)


def densities():
    """Enclose log2 of the two products without multiplying millions of fractions."""
    cutoff = 4096
    unit = 1 << 50
    lookup = np.array([correction(i) for i in range(60)], dtype=np.int64)
    count = total = large = 0
    exact = [arb(1), arb(1)]
    scaled = [0, 0]
    for segment in prime_segments(5, B):
        count += len(segment)
        total += int(segment.sum())
        for p in segment[segment < cutoff].tolist():
            exact[0] *= arb(p + correction(p)) / p
            exact[1] *= arb(p - 3) / p
        primes = segment[segment >= cutoff]
        large += len(primes)
        for i, a in enumerate((lookup[primes % 60], -3)):
            linear = (unit * a) // primes
            quadratic = ((unit // 2) * a * a) // (primes * primes)
            scaled[i] += int((linear - quadratic).sum())
    assert (count + 3, total + 10) == prime_stats(B)
    # Two directed truncations per term. For |u| <= 3/cutoff the
    # log remainder is bounded by 2|u|^3. Sum over all integers.
    error = arb(2 * large) / unit + arb(27) / (cutoff - 1) ** 2
    result = [
        (part.log() + arb(approx) / unit + arb(0, error)) / arb(2).log() - count
        for part, approx in zip(exact, scaled, strict=True)
    ]
    print("Prime count and sum excluding 2,3,5", count, total)
    print("Log2 density and universal local product through B", *result)
    return result


def actual():
    radius = gmp.mpz(1) << Q
    wheel = gmp.primorial(B) // 30
    p = int(gmp.next_prime(B))
    following = int(gmp.next_prime(p))
    assert fmpz(B).is_prime() and fmpz(p).is_prime() and fmpz(following).is_prime()
    assert 120 * wheel * H < radius < 30 * wheel * p * (H - 1)
    assert 30 * wheel * p * following > radius
    start, _, last = progression(radius, H, wheel)
    print("Wheel bits, next primes, a", wheel.bit_length(), p, following, start)
    squares = last.bit_length() - 1 + 2 * (Q - 1)
    print("Combined squares, maximum triplings", squares, last.bit_length() - 1)
    log10_two = arb(2).log() / arb(10).log()
    assert (2 * Q - 2) * log10_two > 100_000_000
    assert (2 * Q - 1) * log10_two < 100_000_001
    # Even the exact 100-million-digit threshold gives Y > radius / 30.
    assert (2 * Q * arb(2).log() - 99_999_999 * arb(10).log()).exp() < 74
    density, lower = densities()
    # Scale the largest y by radius and enclose only the top 128 bits.
    high = int(last >> (Q - 128))
    ratio = arb(high, 1) / 2**128
    scaled_y = ((ratio - arb(0, arb(2) ** -190)) / 12).sqrt()
    upper_period = arb(1) / (120 * H)
    # This interval contains the ordinary count and the filtered
    # count divided by its density. Each class adds at most one error.
    normalized = Q + (scaled_y / 5 + arb(0, upper_period)).log() / arb(2).log()
    filtered = normalized + density
    # The first extra prime may fit on a shorter row. Two extras force
    # the radius up by more than the savings from their local tests.
    universal = Q + lower + (arb(2) / 5 / 450 * (p - 3) / (2 * p)).log() / arb(2).log()
    assert universal > 159_516_151 and filtered < 159_516_171
    assert filtered - universal < 19
    print("Log2 unrestricted and filtered lifts", normalized, filtered)
    print("Log2 lower bound and worst log2 gap", universal, filtered - universal)


def local_tables(primes):
    tables = {}
    for p in primes:
        squares = {(5 * x * x) % p for x in range(p)}
        allowed = [(1 - 12 * (1 + 10 * v) ** 2) % p in squares for v in range(p)]
        assert 2 * sum(allowed) == p + correction(p)
        tables[p] = np.array(allowed, dtype=np.bool_)
    return tables


def sweep(native, q, width, first, step, primes):
    begin = process_time()
    classes = np.concatenate(list(blocks(local_tables(primes))))
    mask = np.zeros((width + 7) // 8, dtype=np.uint8)
    hits = ctypes.c_uint64()
    rows = native(
        q,
        first,
        step,
        width,
        prod(primes),
        len(classes),
        classes,
        mask,
        ctypes.byref(hits),
    )
    seconds = process_time() - begin
    marks = np.flatnonzero(np.unpackbits(mask, bitorder="little")) + 1
    return rows, hits.value, marks.tolist(), seconds


def literal_count(n):
    count = 0
    for y in range(1, isqrt((n - 5) // 12) + 1, 2):
        remainder = n - 12 * y * y
        count += 5 * isqrt(remainder // 5) ** 2 == remainder
    return count


def local_checks():
    """Exhaust local prime powers at small moduli, including singular x."""
    checked = 0
    for p, modulus in ((2, 64), (3, 81), (5, 125), (7, 49), (11, 121), (13, 169)):
        squares = {(5 * x * x) % modulus for x in range(modulus)}
        vertical = [(12 * (1 + 10 * v) ** 2) % modulus for v in range(modulus)]
        for n in range(modulus):
            if n % p == 0 or (n - 17) % gcd(modulus, 120):
                continue
            allowed = sum((n - y) % modulus in squares for y in vertical)
            if p in (2, 3):
                assert allowed == modulus
            elif p == 5:
                assert 5 * allowed >= 2 * modulus
            else:
                assert 2 * p * allowed >= (p - 3) * modulus
            checked += 1
    print("Local prime-power tests", checked)


def reduced():
    field = fq_default_ctx(2, 24, "a")
    for length in range(7):
        sample = [1, 2, 3, 2**12, H - 1, H][:length]
        assert recover(readings(sample, field, 6), field) == sample
    with TemporaryDirectory() as folder:
        native = native_sweep(folder)
        for q, width in ((14, 15), (18, 15), (22, 15), (26, 15), (30, 15), (30, 255)):
            radius = 1 << q
            primes = []
            wheel = 1
            p = 7
            while 120 * wheel * p * width < radius:
                wheel *= p
                primes.append(p)
                p = int(gmp.next_prime(p))
            _, first, last = progression(radius, width, wheel)
            step = 30 * wheel
            plain = sweep(native, q, width, first, step, [])
            filtered = sweep(native, q, width, first, step, primes)
            assert plain[1:3] == filtered[1:3]
            rows, hits, marks, seconds = filtered
            labels = [1 + k * radius for k in range(first, last + 1, step)]
            assert len(labels) == width
            if q <= 22:
                counts = [literal_count(n) for n in labels]
                assert sum(counts) == hits
                assert [j for j, c in enumerate(counts, 1) if c % 2] == marks
            prime_labels = []
            for j, n in enumerate(labels, 1):
                assert n % 120 == 17 and n % wheel == 1
                witness = pow(3, (n - 1) // 2, n)
                assert (witness == n - 1) == bool(fmpz(n).is_prime())
                if witness == n - 1:
                    prime_labels.append(j)
                    assert j in marks
            if len(marks) <= 6:
                assert recover(readings(marks, field, 6), field) == marks
            print(
                "q,H,W,rows before/after,hits,marks,primes,ms before/after",
                q,
                width,
                wheel,
                plain[0],
                rows,
                hits,
                len(marks),
                len(prime_labels),
                round(1e3 * plain[3], 3),
                round(1e3 * seconds, 3),
            )


def selection_model():
    for x in range(8):
        for f in range(8):
            credit = Fraction(x, x + f) if 1 <= x + f <= 6 else 0
            assert credit >= Fraction(x * (7 - x), 12) - Fraction(f, 2)
    # Larger x or f make the lower polynomial nonpositive.
    for per_billion in (110, 180):
        mean = Fraction(H * per_billion, 10**9)
        loss = Fraction(7644 * H, 2 * 10**13)
        bound = mean / 2 - Fraction(13, 120) * mean**2 - loss
        assert bound > Fraction(1, 2)
        print("Conditional lower bound at mean", float(mean), float(bound))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    selection_model()
    local_checks()
    reduced()
    actual()
