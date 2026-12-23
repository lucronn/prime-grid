"""Certify obstructions to covering each off-center slice by shared prime tests."""

from hashlib import sha256
from itertools import combinations
from math import factorial, gcd, isqrt, prod
from struct import pack
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_walk import selected, walk_mask
from proth_eta import COUNT, EXPONENT
from proth_eta_inverse import small_primes


K = (EXPONENT - 1) // 2
MAX_H = 3 * COUNT - 1
TRIAL_LIMIT = 1 << 14


def candidates(mask):
    """Generate (h, p, c, a, b) with p = 2c² − a² and c dividing 1 − ab·2^K."""
    for c in range(3, 1 << 14, 2):
        inverse = pow(2, -K, c)
        for b in range(1, min(isqrt(MAX_H // 17), (1 << 17) // c) + 1):
            if b % 3 == 0 or gcd(b, c) != 1:
                continue
            t = inverse * pow(b, -1, c) % c
            for a in (t, t - c, t + c, t - 2 * c):
                p = 2 * c * c - a * a
                h = p * b * b
                if p <= 0 or p % 24 != 17 or h > MAX_H or not fmpz(p).is_prime():
                    continue
                if not selected(mask, h // 3):
                    continue
                if gcd(c * c, 1 - a * b * pow(2, K, c * c)) == c:
                    yield h, p, c, a, b


def forms(row):
    """The triples encode r and w as affine functions (u + v·2^K)/c."""
    _, p, c, a, b = row
    return (a, p * b, c), (1, -a * b, c)


def residue(form, modulus):
    u, v, c = form
    numerator = (u + v * pow(2, K, modulus * c)) % (modulus * c)
    assert numerator % c == 0
    return numerator // c


def retained(row):
    primes = (2, 3, 5, 7, 11, 13, row[1])
    return all(residue(form, q) for q in primes for form in forms(row))


def overlap(left, right):
    """A common prime of two affine values divides their determinant."""
    for form in forms(left):
        a, b, _ = form
        for other in forms(right):
            d, e, _ = other
            det = abs(a * e - b * d)
            if det == 0:
                return True
            common = gcd(det, residue(form, det))
            if common > 1 and gcd(common, residue(other, common)) > 1:
                return True
    return False


def disjoint_rows(rows):
    graph = {row: set() for row in rows}
    for left, right in combinations(rows, 2):
        if left[0] == right[0] or overlap(left, right):
            graph[left].add(right)
            graph[right].add(left)
    edges = sum(map(len, graph.values())) // 2
    ready = set(rows)
    chosen = []
    while ready:
        row = min(ready, key=lambda v: (len(graph[v] & ready), v))
        chosen.append(row)
        ready.difference_update(graph[row])
        ready.remove(row)
    return edges, chosen


def verify(rows, mask):
    """Check selected rows again using direct congruences for both numerators."""
    assert len({row[0] for row in rows}) == len(rows)
    largest = 0
    for h, p, c, a, b in rows:
        assert h == p * b * b and h % 3 == 2 and selected(mask, h // 3)
        assert p == 2 * c * c - a * a and p % 24 == 17
        assert all(p % q for q in range(3, isqrt(p) + 1, 2))
        assert c % 2 and a % 2 and gcd(c, a) == 1
        assert gcd(c * c, 1 - a * b * pow(2, K, c * c)) == c
        assert min(p * b, abs(a) * b) * (1 << 16) > c + abs(a) + 1 and K >= 16
        for q in (2, 3, 5, 7, 11, 13, p):
            x = b * pow(2, K, c * q)
            assert gcd((a + p * x) * (1 - a * x), c * c * q) == c * c
    for left, right in combinations(rows, 2):
        for a, b, c in forms(left):
            for d, e, f in forms(right):
                det = abs(a * e - b * d)
                assert det > 0
                # A single modular power suffices even at primes of c or f.
                power = pow(2, K, c * f * det)
                u, rem = divmod(a + b * power, c)
                v, other = divmod(d + e * power, f)
                assert rem == other == 0 and gcd(det, u, v) == 1
                largest = max(largest, det)
    return largest.bit_length()


def minimum_product(rows):
    """Bound the product of one distinct hitting prime for each disjoint row."""
    lower = {}
    for q in small_primes(TRIAL_LIMIT):
        power = pow(2, K, q)
        for row in rows:
            _, p, c, a, b = row
            if row in lower or c % q == 0:
                continue
            x = b * power
            if (a + p * x) * (1 - a * x) % q == 0:
                lower[row] = q
    bound = prod(lower.get(row, TRIAL_LIMIT + 1) for row in rows)
    return len(rows) - len(lower), bound.bit_length()


def archive():
    mask = walk_mask()
    raw = list(candidates(mask))
    rows = [row for row in raw if retained(row)]
    edges, chosen = disjoint_rows(rows)
    bits = verify(chosen, mask)
    assert (len(raw), len(rows), edges, len(chosen), bits) == (807, 328, 2619, 135, 41)
    digest = sha256(b"".join(pack("<IIIiI", *row) for row in chosen)).hexdigest()
    assert digest == "b2133a8d7b3b3e7c92c68f83ca1e3bf4b954bfd800acc9acad5206773e63581a"
    unhit, product_bits = minimum_product(chosen)
    assert (unhit, product_bits) == (28, 1346)
    print("Rows, retained, edges, disjoint, determinant bits",
          len(raw), len(rows), edges, len(chosen), bits)
    print("Ordered rows SHA-256", digest)
    print("Rows above trial limit and minimum pool product bits", unhit, product_bits)


def extended():
    """Check numerical inequalities for a separate interval of multipliers."""
    assert pow(2, K, 9) == 5
    assert (17 * 5 - 1) % 9 == 3 and (1 + 5) % 9 == 6
    x = 1 << 200_000
    limit = 1 << 1024
    assert 17 * (1 + 18 * x)**2 < 1 << 400_013 and 400_013 < EXPONENT
    assert EXPONENT * arb(2).log() + arb(17).log() > 100_000_000 * arb(10).log()
    log_limit = arb(limit).log()
    mass = 4 * ((1 + log_limit).log() + 1 + arb(4).log() / log_limit
                - arb(1) / 2 - arb(1) / 3)
    assert mass < 28 and arb(-33).exp() * (1 << 48) > 1
    assert 28**192 * (1 << 192) < factorial(192)
    assert (4 * limit)**192 == 1 << 196_992
    lower = (x >> 48) - (x >> 192) - (4 * limit)**192 - COUNT
    upper = 2 * (x // limit + 1)
    assert lower > 3 * (1 << 199_950) and upper < 3 * (1 << 198_976)
    assert lower > upper * (1 << 974)
    print("Extended family mass ceiling", mass)
    print("Extended family lower bound exceeds 2^974 distinct hitting primes")


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 100
    assert EXPONENT == 2 * K + 1 == 332_192_807 and COUNT == 1 << 26
    start = process_time()
    archive()
    extended()
    print("CPU seconds", round(process_time() - start, 4))
