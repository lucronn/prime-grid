"""Fold central-binomial prefixes at a known split prime."""

from hashlib import sha256
from math import comb
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx

P = 420_778_751
J = 166_096_435


def leading_digits(b, p):
    """Certified leading base-p digits of 2^b, stopping at the first carry."""
    exponent = int((b * arb(2).log() / arb(p).log()).floor().unique_fmpz())
    x = arb(2)**b / arb(p)**exponent
    digits = []
    for position in range(exponent, -1, -1):
        digit = int((x.floor() if position else x).unique_fmpz())
        assert 0 <= digit < p
        digits.append(digit)
        if digit > p // 2:
            break
        x = (x - digit) * p
    return digits


def block(ring, factor, lo, hi, shift=1):
    """Transfer for (current coefficient, accumulated sum) with a common denominator."""
    if hi == lo + 1:
        a = ring([factor * (2 * lo + shift), 2 * factor])
        d = ring([2 * (lo + 1), 2])
        return a, d, d
    center = (lo + hi) // 2
    a, b, d = block(ring, factor, lo, center, shift)
    x, y, z = block(ring, factor, center, hi, shift)
    return x * a, y * a + z * b, z * d


def entries(digits, p, factor, width, shift=1):
    """Prefix sums with ratio factor*(2k+shift)/(2k+2). Denominators must be units."""
    end = max(digits)
    assert end < p
    coeff = denom = 1
    total = 0
    boundaries = [(coeff, total, denom)]
    if end >= width:
        points = list(range(0, end - width + 1, width))
        polys = block(fmpz_mod_poly_ctx(p), factor, 0, width, shift)
        rows = [poly.multipoint_evaluate(points) for poly in polys]
        for a, b, d in zip(*rows):
            total = (int(b) * coeff + int(d) * total) % p
            coeff = int(a) * coeff % p
            denom = int(d) * denom % p
            boundaries.append((coeff, total, denom))
    result = {}
    for digit in digits:
        index = digit // width
        coeff, total, denom = boundaries[index]
        for i in range(index * width, digit):
            d = 2 * (i + 1)
            total = d * (total + coeff) % p
            coeff = factor * (2 * i + shift) * coeff % p
            denom = d * denom % p
        scale = pow(denom, -1, p)
        result[digit] = coeff * scale % p, total * scale % p
    return result


def fold(digits, table, p):
    coeff, total = 1, 0
    for digit in digits:
        if digit > p // 2:
            return (total + coeff) % p
        c, s = table[digit]
        total = (total + coeff * s) % p
        coeff = coeff * c % p
    return total


def small_checks():
    primes = checks = 0
    for p in range(3, 200, 2):
        if not fmpz(p).is_prime() or pow(-58, p // 2, p) != 1:
            continue
        primes += 1
        table = entries(range(p // 2 + 1), p, 59, 7)
        total = 0
        x = 59 * pow(4, -1, p) % p
        for j in range(514):
            term = comb(2 * j, j) * pow(x, j, p) % p
            if j <= p // 2:
                assert table[j] == (term, total)
            if j and j & (j - 1) == 0:
                digits = leading_digits(j.bit_length() - 1, p)
                assert fold(digits, table, p) == total
                checks += 1
            total = (total + term) % p
    print("small split primes, power-of-two checks", primes, checks)


def newton():
    """Test the exact truncation and evaluation without truncation."""
    ring = fmpz_mod_poly_ctx(P)
    x = ring([0, 1])
    coeff = 1
    terms = [coeff]
    for i in range(2048):
        coeff = coeff * (2 * i + 1) * pow(2 * i + 2, -1, P) % P
        terms.append(coeff)
    misses = 0
    for b in range(11):
        h = 1 << b
        series = ring(terms[:h])
        step = (3 - (1 - x) * series**2) * series * pow(2, -1, P)
        target = ring(terms[:2 * h])
        assert step.truncate(2 * h) == target
        misses += step(59) != target(59)
    print("Newton truncations, scalar failures", b + 1, misses)


def full():
    s = 3073 + 6 * 10_988_687
    assert fmpz(P).is_prime() and (1 + 29 * s * s * pow(2, 332_192_807, P)) % P == 0
    m = P // 2
    assert pow(-58, m, P) == 1
    shifts = [0] + [1 << b for b in range(28)]
    rows = [leading_digits(J - r, P) for r in shifts]
    assert rows[0] == [47488, 222221792]
    assert all(row[-1] > m for row in rows)
    digits = {d for row in rows for d in row if d <= m}
    start = process_time()
    table = entries(digits, P, 59, 8192)
    values = [fold(row, table, P) for row in rows]
    print("forward CPU", process_time() - start)
    start = process_time()
    reverse = entries({m - d + 1 for d in digits}, P, pow(59, -1, P), 12288)
    sign = pow(-59, m, P)
    for d, (coeff, total) in table.items():
        last, tail = reverse[m - d + 1]
        assert (total + sign * tail) % P == 1
        assert d > 0
        assert (coeff * (2 * (m - d) + 1) - sign * last * 118 * (m - d + 1)) % P == 0
    print("complement CPU", process_time() - start)
    print("prefixes, digits, longest, distinct small digits",
          len(rows), sum(map(len, rows)), max(map(len, rows)), len(digits))
    print("values", values)
    print("digest", sha256(b"".join(v.to_bytes(4, "little") for v in values)).hexdigest())


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 768
    start = process_time()
    small_checks()
    newton()
    full()
    print("CPU", process_time() - start)
