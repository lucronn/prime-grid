"""Generate joint witnesses before testing primality. Check the population bias."""

from collections import defaultdict
from fractions import Fraction
from math import gcd, isqrt, prod
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as gp
from flint import fmpz

from grid_sphere_aligned import draw
from grid_sphere_overlap import FORMS, GROUP, ODD, signatures
from grid_sphere_overlapcheck import native, read
from proth_diffusion_pascalwheel import certificate


def eligible(n):
    return all(pow(n, (p - 1) // 2, p) == 1 for p in ODD)


def join(first, step, width, allowed):
    """Construct every normalized primitive pair on each retained position."""
    end = 4 * (first + step * (width - 1))
    gap = 4 * step
    by_residue = defaultdict(list)
    for x in range(1, isqrt(end) + 1):
        by_residue[(4 * first - x * x) % gap].append(x)
    live = {i: [] for i in allowed}
    sizes = []
    for d in FORMS:
        pairs = defaultdict(list)
        for y in range(1, isqrt(end // d) + 1):
            term = d * y * y
            for x in by_residue.get(term % gap, ()):
                i = (x * x + term - 4 * first) // gap
                if i not in live or (d == 1 and x % 4 != 2):
                    continue
                if gcd(x, y) <= 2:
                    pairs[i].append((x, y))
        live = {i: [*live[i], row] for i, row in pairs.items()}
        sizes.append(len(live))
    return live, sizes


def reduced(lib):
    # A stress test with a known doubly split composite in the address interval.
    # The generator sees just the progression and admissible quadratic signs.
    draws = iter([0, 1, 1])
    first, step = draw(1, 13, 10, 4, lambda n: next(draws))
    width = 1 << 16
    assert (first, step) == (90113, 122880)
    numbers = [first + step * i for i in range(width)]
    allowed = [i for i, n in enumerate(numbers) if eligible(n)]
    start = process_time()
    live, sizes = join(first, step, width, allowed)
    hash_time = process_time() - start
    start = process_time()
    masks, _, _, terms = read(lib, first, step, width)
    native_time = process_time() - start
    assert set(live) == {i for i in allowed if masks[i] == 255}
    for i, vectors in live.items():
        for d, choices in zip(FORMS, vectors, strict=True):
            for x, y in choices:
                assert x * x + d * y * y == 4 * numbers[i] and gcd(x, y) in (1, 2)
    weights = {i: prod(map(len, rows)) for i, rows in live.items()}
    start = process_time()
    primes = {i for i in allowed if certificate(numbers[i], 13)}
    proof_time = process_time() - start
    assert primes == {i for i in allowed if fmpz(numbers[i]).is_prime()}
    assert primes <= live.keys() and all(weights[i] == 1 for i in primes)
    assert live.keys() - primes == {30863}
    assert numbers[30863] == 2753 * 1377601 and weights[30863] == GROUP
    assert all(len(choices) == 2 for choices in live[30863])
    print(
        "Eligible, successive intersections, primes", len(allowed), sizes, len(primes)
    )
    print(
        "Heap entries, hash, heap, eligible direct proof CPU",
        terms,
        hash_time,
        native_time,
        proof_time,
    )
    print(
        "Prime share by label and by tuple",
        Fraction(len(primes), len(live)),
        Fraction(len(primes), sum(weights.values())),
    )
    rows = defaultdict(list)
    for i in live:
        rows[i // 512].append(i)
    # Worst tie-breaking sends every row with a composite to that composite.
    clean = sum(all(i in primes for i in row) for row in rows.values())
    print(
        "Nonempty blocks, prime-only blocks, worst first-hit chance",
        len(rows),
        clean,
        Fraction(clean, len(rows)),
    )


def prime_pair(p, d):
    """Find one generator of prime norm p by the Euclidean algorithm."""
    root = int(fmpz(p - d).sqrtmod(p))
    # For d = 3 mod 4 both odd lifts can give distinct reductions modulo 4p.
    odd = root if root % 2 else root + p
    for target, start, scale in (
        (p, root, 2),
        (4 * p, odd, 1),
        (4 * p, 2 * p - odd, 1),
    ):
        a, x = target, min(start, target - start)
        while x * x > target:
            a, x = x, a % x
        square, rem = divmod(target - x * x, d)
        y = isqrt(square)
        if not rem and y and y * y == square:
            return scale * x, scale * y
    raise ArithmeticError("Prime representation not found")


def constructive(p, q):
    """Build all choices for the product of two distinct known split primes."""
    assert p < q and fmpz(p).is_prime() and fmpz(q).is_prime()
    for d in FORMS:
        a, b = prime_pair(p, d)
        c, e = prime_pair(q, d)
        pairs = set()
        for sign in (1, -1):
            x = abs(a * c - sign * d * b * e) // 2
            y = abs(a * e + sign * b * c) // 2
            if d == 1 and x % 4 != 2:
                x, y = y, x
            assert x and y and x * x + d * y * y == 4 * p * q and gcd(x, y) <= 2
            pairs.add((x, y))
        assert len(pairs) == 2


def wheel_slice():
    """All possible i=0 positions for a reduced wheel fixing all eight signs."""
    wheel = int(gp.primorial(163)) // 6
    s, h, j = 118, 123, 512
    length = (j // 2) << (h + 3 - s)
    step = 3 * (wheel << s)
    first = 1 + (wheel << s) + step * length
    assert first == draw(wheel, s, h, j, lambda n: 0)[0]
    last = first + step * (length - 1)
    assert first % 24 == 17 and last < 1 << (3 * s - 1)
    # Generate a subset of the composite witnesses with prime cofactors.
    _, split, _ = signatures()
    products = []
    start = process_time()
    for p in split:
        r = -first * pow(step, -1, p) % p
        for i in range(r, length, p):
            q = (first + step * i) // p
            if gp.is_prime(q):
                constructive(p, q)
                products.append(i)
    generated = process_time() - start
    assert len(set(products)) == len(products)
    start = process_time()
    primes = 0
    for i in range(length):
        n = gp.mpz(first + i * step)
        if gp.powmod(3, n // 2, n) == n - 1:
            primes += certificate(n, s)
    elapsed = process_time() - start
    assert all(not certificate(first + step * i, s) for i in products)
    print(
        "Wheel labels, bits, primes, constructed composites",
        length,
        last.bit_length(),
        primes,
        sorted(products),
    )
    print(
        "Global witness prime share ceiling",
        Fraction(primes, primes + GROUP * len(products)),
    )
    print("Product generation and proof scan CPU", generated, elapsed)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        reduced(native(folder))
    wheel_slice()
