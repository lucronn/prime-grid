"""Simultaneous congruence classes from shared powers of two and three."""

from hashlib import sha256
from math import gcd, lcm, prod
from random import Random
from time import process_time

from flint import ctx, fmpz
from gmpy2 import gcd as mp_gcd
from gmpy2 import mpz, powmod

from grid_parallel_pelldiskmiddenserectangle import (
    CUTOFF,
    SIDE,
    A,
    B,
    algebraic,
    prime_range,
    strike_masks,
)


def common_modulus(period, old):
    h = int(mp_gcd((mpz(1) << period) - 1, mpz(3) ** period - 1))
    while (overlap := gcd(h, old)) > 1:
        h //= overlap
    assert h.bit_length() < A
    return h


def directions(h, period, prime, power):
    """Enumerate the two charts (x, 1) and (1, p*x) at a prime power."""
    u = pow(2, period // power, h)
    v = pow(3, period // power, h)
    previous, modulus = 1, 1
    lines = []
    while modulus <= power:
        current = gcd(h, pow(u, modulus, h) - 1, pow(v, modulus, h) - 1)
        part = current // previous
        assert gcd(part, previous) == 1
        previous = current
        if part > 1:
            if modulus == 1:
                if prime != 2:
                    lines.append((part, 0, 0, 1))
            else:
                sign = -1 if prime == 2 else 1
                for x in range(modulus):
                    if prime == 2 and x % min(4, modulus) != 2 % min(4, modulus):
                        continue
                    common = gcd(part, pow(u, x, part) * v - sign)
                    if common > 1:
                        lines.append((common, 1, -x, modulus))
                if prime != 2:
                    for y in range(0, modulus, prime):
                        common = gcd(part, pow(v, y, part) * u - 1)
                        if common > 1:
                            lines.append((common, -y, 1, modulus))
        modulus *= prime
    assert previous == h
    covered = prod(line[0] for line in lines)
    assert h % covered == 0 and (prime == 2 or h == covered)
    return lines


def combine(h, powers):
    """Intersect local conditions without enumerating residue pairs modulo M."""
    period = prod(powers.values())
    lines = [(h, 0, 0, 1)]
    for prime, power in powers.items():
        local = directions(h, period, prime, power)
        joined = []
        for g, a, b, m in lines:
            for component, c, d, n in local:
                common = gcd(g, component)
                if common > 1:
                    joined.append((common, a * n + c * m, b * n + d * m, m * n))
        lines = joined
    return lines


def build():
    """Cover all m with m / gcd(m, lcm(1,...,j)) below the j-th limit."""
    periods = set()
    for j in range(2, 11, 2):
        limit = 2 ** (12 - j // 2)
        common = lcm(*range(1, j + 1))
        periods.update(common * k for k in range(limit // 2 + 1, limit + 1))
    old = prod(prime_range(2, CUTOFF))
    lines = []
    modulus = 1
    for period in sorted(periods, reverse=True):
        h = common_modulus(period, old)
        if h == 1:
            continue
        old *= h
        modulus *= h
        powers = {int(p): int(p) ** e for p, e in fmpz(period).factor()}
        lines.extend(combine(h, powers))
    assert len(periods) == 1963 and (min(periods), max(periods)) == (2050, 322560)
    assert modulus.bit_length() == 18018 and len(lines) == 422
    return lines, mpz(modulus)


def strike(rows, lines):
    """Solve the linear congruence in i at each permitted j."""
    removed = 0
    useful = []
    for component, a, b, m in lines:
        step = gcd(4 * a, m)
        spacing = m // step
        inverse = pow(4 * a // step, -1, spacing)
        multiple = 1
        if spacing < SIDE:
            copies = (SIDE - 1) // spacing + 1
            multiple = ((1 << (copies * spacing)) - 1) // ((1 << spacing) - 1)
        hits = 0
        for j in range(SIDE):
            rhs = -a * A - b * (B + 4 * j)
            if rhs % step:
                continue
            i = (rhs // step * inverse) % spacing
            if i >= SIDE:
                continue
            marked = rows[j] & (multiple << i)
            if marked:
                rows[j] ^= marked
                hits += marked.bit_count()
                ternary = pow(3, B + 4 * j, component)
                while marked:
                    bit = marked & -marked
                    column = bit.bit_length() - 1
                    binary = pow(2, A + 4 * column, component)
                    assert (binary * ternary + 1) % component == 0
                    marked ^= bit
        if hits:
            useful.append((hits, component, m, a % m, b % m))
            removed += hits
    return removed, useful


def period_screen(rows):
    """Modify the rectangle's exponent-screened row masks and return the hit count."""
    lines, _ = build()
    removed, _ = strike(rows, lines)
    return removed


def digest(rows):
    return sha256(
        b"".join(row.to_bytes(SIDE // 8, "little") for row in rows)
    ).hexdigest()


def audit(original, rows, modulus):
    """Compare with a direct common-modulus gcd on samples from both groups."""
    rng = Random(175321)
    for removed in (True, False):
        for j in rng.sample(range(SIDE), 32):
            bits = original[j] ^ rows[j] if removed else rows[j]
            assert bits
            choices = []
            while bits:
                bit = bits & -bits
                choices.append(bit.bit_length() - 1)
                bits ^= bit
            i = rng.choice(choices)
            residue = powmod(2, A + 4 * i, modulus) * powmod(3, B + 4 * j, modulus)
            assert (mp_gcd(residue + 1, modulus) > 1) == removed


def run():
    rows, _ = strike_masks()
    algebraic(rows)
    assert (
        digest(rows)
        == "a49a5cec3dfa6e32cba5dc28a1eef90765d3fb065fedf00a070aa43a0eb55ca9"
    )
    original = rows.copy()
    start = process_time()
    lines, modulus = build()
    removed, useful = strike(rows, lines)
    assert len(useful) == 191 and removed == 1_055_859
    assert (
        digest(rows)
        == "0f30250ab9b4844b6008b5aafd321afdbe2d8055382d8c44fc018f6538fbfe95"
    )
    for divisor, period, shift, start_i, slope in (
        (11617, 1452, 762, 97, 36),
        (1422061, 2740, 2686, 481, 631),
    ):
        assert pow(2, period, divisor) == 1
        assert (3 * pow(2, shift, divisor) + 1) % divisor == 0
        assert (A + 4 * start_i - shift * B) % period == 0
        assert 4 * (slope - shift) % period == 0
    print("Used, removed, seconds", len(useful), removed, process_time() - start)
    print(
        "Top",
        sorted(useful, reverse=True)[:5],
        "largest",
        max(useful, key=lambda t: t[1]),
    )
    print("Remaining, digest", sum(row.bit_count() for row in rows), digest(rows))
    audit(original, rows, modulus)
    print("Direct common-modulus checks", 64)


if __name__ == "__main__":
    ctx.threads = 1
    run()
