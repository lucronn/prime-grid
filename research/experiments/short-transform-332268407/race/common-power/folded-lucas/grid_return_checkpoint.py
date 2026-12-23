"""Check short polynomial comparisons at the last Proth checkpoints."""

from hashlib import sha256
from itertools import product
from math import ceil, gcd, isqrt, log, log1p, prod
from pathlib import Path
from random import Random
from statistics import median
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz, fmpz_poly

from grid_return_rows import apply, axes, compile_join, verify_transpose
from grid_return_supply import BLOCKS, H, M, YEAR, make_grid
from grid_return_window import CUTOFF, EXPECTED, OUTPUT, REMAINING, primes, sorted_mask

DEPTH = 12
D = 1 << (DEPTH-1)
WIDTH = 8
LIMIT = 2*CUTOFF
NEW = Path(__file__).with_suffix(".bits")
LEFT = 9_169_654
DIGEST = "d527b25e4f1b9fcdc5e5d4f234ea049fdd231c3bf342f1cdfd1d145e69176636"
PARTIAL = "d6a4e909c1026a548f2fae8130be0f7ee45eedd6980447edb07967827abea709"


def collision(q, shift, y, degree, width):
    """Assume the entries are units and q > 2*width. Test ratios of pairs."""
    ratios = {i * pow(j, -1, q) % q for i in range(1, width+1) for j in range(1, width+1)}
    ratios.update([q-r for r in ratios])
    if shift in ratios:
        return True
    scales = (1, shift, pow(shift, -1, q))
    forbidden = {r*s % q for r in ratios for s in scales}
    value = y
    for _ in range(1, degree):
        if value in forbidden:
            return True
        value = value * y % q
    return False


def literal(n, shift, y, degree, width):
    terms = [sign*c*u % n for sign in (1, -1) for u in (1, shift)
             for c in range(1, width+1)]
    bag = set()
    z = 1
    for _ in range(degree):
        bag.update(z*v % n for v in terms)
        z = z*y % n
    return len(bag)


def verify_prime(q, expected):
    assert fmpz(q).is_prime()
    z = pow(pow(3, H, q), pow(2, M-DEPTH, q-1), q)
    size = literal(q, pow(2, M//2, q), z, D, WIDTH)
    assert (size == 4*D*WIDTH) == expected
    return size


def separate():
    all_primes = primes(LIMIT)
    trial = [p for p in all_primes if p > CUTOFF]
    probability = 1 / (M*log(2)*prod(1 - 1/p for p in all_primes))
    count = ceil(log(0.5) / log1p(-probability))
    print("Model denominator, 50% count, seconds per test", 1/probability, count, YEAR/count)
    assert len(trial) == 38635
    distinct, rest = [], []
    for p in trial:
        exponent = H * pow(2, M-DEPTH, p-1) % (p-1)
        y = pow(3, exponent, p)
        if collision(p, pow(2, M//2, p), y, D, WIDTH):
            rest.append(p)
        else:
            distinct.append(p)
    print("New trial primes, all entries distinct, remainder", len(trial), len(distinct), len(rest))
    assert (len(distinct), len(rest)) == (13158, 25477)
    for group in (distinct, rest):
        for p in Random(42).sample(group, 12):
            verify_prime(p, group is distinct)
    return distinct, rest


def update(distinct, rest):
    raw = OUTPUT.read_bytes()
    assert sha256(raw).hexdigest() == EXPECTED
    previous = np.frombuffer(raw, dtype=np.uint8).reshape(6144, 1024)
    assert np.bitwise_count(previous).sum() == REMAINING
    parts = axes()
    rows = [a*b for a in parts[0] for b in parts[1]]
    cols = [a*b for a in parts[2] for b in parts[3]]
    mask = np.full_like(previous, 255)
    transpose = np.full((len(cols), len(rows)//8), 255, dtype=np.uint8)
    elapsed = 0.0
    with TemporaryDirectory() as folder:
        join = compile_join(folder)
        for group in (distinct, rest):
            elapsed += apply(join, parts, group, mask)
            elapsed += apply(join, parts[2:] + parts[:2], group, transpose)
            verify_transpose(mask, transpose)
            current = previous & sorted_mask(mask, rows, cols)
            if group is distinct:
                partial = current
            print("Remaining", np.bitwise_count(current).sum(), "SHA-256", sha256(current).hexdigest())
    assert not np.any(current & ~partial)
    print("Two-way sieve CPU seconds", elapsed)
    assert np.bitwise_count(partial).sum() == 9_490_318 and sha256(partial).hexdigest() == PARTIAL
    assert np.bitwise_count(current).sum() == LEFT and sha256(current).hexdigest() == DIGEST
    return previous, partial, current


def verify_cells(previous, partial, current, distinct, rest):
    rows, cols = make_grid()
    # A selection containing any block other than 5 has an odd valuation.
    assert all(isqrt(b)**2 != b for b in BLOCKS)
    for d, q in ((1, 5), (25, 29)):
        i = rows.index(d)
        assert (1 + d*pow(2, M, q)) % q == 0
        assert not previous[i, 0] & 1
    q = 627101
    assert q in distinct and (previous[0, 78] & 1) and not (partial[0, 78] & 1)
    d = rows[0] * cols[624]
    assert (1 + d*pow(2, M, q)) % q == 0
    print("Row 0 column 624, d, q, literal distinct entries", d, q, verify_prime(q, True))

    # Direct evaluation using large sorted labels, without inverse tables.
    rng = Random(771)
    totals = [0, 0, 0]
    powers = {p: pow(2, M, p) for p in distinct+rest}
    while min(totals) < 32:
        i, j = rng.randrange(len(rows)), rng.randrange(len(cols))
        bit, index = 1 << (j % 8), (i, j//8)
        if not previous[index] & bit:
            continue
        status = int(bool(partial[index] & bit)) + int(bool(current[index] & bit))
        if totals[status] == 32:
            continue
        d = rows[i] * cols[j]
        first = any((1 + d*powers[q]) % q == 0 for q in distinct)
        second = any((1 + d*powers[q]) % q == 0 for q in rest)
        assert status == int(not first) + int(not (first or second))
        totals[status] += 1
    print("Direct modular checks by group", totals)


def norm_examples():
    # Small enough to enumerate every signed vector, even zero relations.
    degree = 4
    phi = fmpz_poly([1] + [0]*(degree-1) + [1])
    for m, d, expected in ((4, 7, 56), (6, 7, 8), (10, 13, 0)):
        n = 1 + (d << m)
        assert fmpz(n).is_prime() and H % d == 0
        shift = 1 << (m//2)
        y = pow(3, H << (m-3), n)
        assert pow(y, degree, n) == n-1
        zeroes = count = 0
        for terms in product((-1, 0, 1), repeat=2*degree):
            if not any(terms):
                continue
            a, b = list(terms[:degree]), list(terms[degree:])
            A, B = fmpz_poly(a), fmpz_poly(b)
            norm = abs(int(phi.resultant(d*A*A+B*B)))
            length = d*sum(x*x for x in a) + sum(x*x for x in b)
            assert 0 < norm <= length**degree
            if (A(y) + shift*B(y)) % n == 0:
                assert norm % n == 0 and length**degree >= n
                zeroes += 1
            count += 1
        assert count == 6560 and zeroes == expected
        print("Small prime, signed polynomials, zeroes", n, count, zeroes)


def bounds():
    # Distinct polynomial sums and a direct check of the norm budget.
    a, b = 80919, 81095
    bits = D*(a+b)
    upper = D*((1 << (353+2*a)) + (1 << (2*b)))
    assert upper < 1 << 162203 and 162203*D < M
    assert D*(353+8) < M
    print("Injective bits, checkpoints, unordered comparisons", bits, 4*WIDTH*D,
          (4*WIDTH*D)*(4*WIDTH*D-1)//2)
    # Degree and coefficient growth in a straight-line polynomial comparison.
    for degree, depth, shift, bits in ((2048, 10, False, 158), (1024, 9, True, 139)):
        leaves = 1 << depth
        assert leaves < degree
        if shift:
            budget = degree*(2*leaves*bits + (leaves+1)*353)
        else:
            budget = degree*leaves*bits
        print("Degree threshold, depth, shift, per-leaf bits, upper bits",
              degree, depth, shift, bits, budget)
        assert budget < M


def small_screen():
    # Use a shorter common H and choose m so the norm bound applies.
    cases = []
    short_h = 4095
    degree = 8
    small_primes = prod(primes(257))
    for m in range(160, 250, 2):
        for d in (7, 13, 91):
            n = 1 + (d << m)
            if gcd(n, small_primes) != 1:
                continue
            assert n > (4*WIDTH**2*d)**degree
            shift = 1 << (m//2)
            y = pow(3, short_h << (m-4), n)
            flag = bool(fmpz(n).is_prime())
            assert (pow(y, degree, n) == n-1) == flag
            hit = collision(n, shift, y, degree, WIDTH)
            assert hit == (literal(n, shift, y, degree, WIDTH) < 4*degree*WIDTH)
            assert not (flag and hit)
            cases.append((n, shift, y, flag, hit))
    prime_count = sum(f for _, _, _, f, _ in cases)
    hits = sum(hit for _, _, _, _, hit in cases)
    assert (prime_count, len(cases)-prime_count, hits) == (5, 36, 0)
    print("Small screened primes, composites, early rejections", prime_count, len(cases)-prime_count, hits)

    def full():
        return [pow(y, degree, n) == n-1 for n, _, y, _, _ in cases]

    def early():
        return [collision(n, u, y, degree, WIDTH) for n, u, y, _, _ in cases]

    def direct():
        return [pow(3, (n-1)//2, n) == n-1 for n, *_ in cases]

    times = []
    for method in (full, early, direct):
        samples = []
        for _ in range(7):
            start = process_time()
            result = method()
            samples.append(1000 * (process_time()-start))
            assert result == [case[4 if method is early else 3] for case in cases]
        times.append(median(samples))
    print("Exact suffix, comparison only, full direct CPU ms", *times)


def save(mask):
    data = mask.tobytes()
    assert sha256(data).hexdigest() == DIGEST
    if NEW.exists():
        assert NEW.read_bytes() == data
    else:
        with TemporaryDirectory(dir=NEW.parent) as folder:
            path = Path(folder)/NEW.name
            path.write_bytes(data)
            path.replace(NEW)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks before saving")
    ctx.threads = 1
    bounds()
    norm_examples()
    small_screen()
    distinct, rest = separate()
    previous, partial, current = update(distinct, rest)
    verify_cells(previous, partial, current, distinct, rest)
    save(current)
