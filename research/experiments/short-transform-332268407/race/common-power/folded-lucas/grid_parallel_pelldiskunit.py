"""Recover pairs from a norm-one sum and triples with a projected cubic sum."""

from fractions import Fraction
from itertools import combinations
from math import comb, factorial
from random import Random

from flint import ctx, fmpz, fq_default_ctx, fq_default_poly_ctx, nmod_mat

from grid_parallel_pelldisk import T, heights
from grid_parallel_pelldiskfold import direct_count
from grid_parallel_pelldiskodds import (
    CLEAN,
    HIGH,
    LOW,
    SQUARE_PART,
    large_square_tail,
    translate,
)
from grid_parallel_pellproject import word
from grid_strip_holdout import small_primes

Q = 1 << 27
ORDER = Q + 1
BITS = 22
MISS = Fraction(7, 20)


def trace_basis(field):
    """A basis of the subfield whose low 27 bits form the identity matrix."""
    powers = [field.gen() ** (ORDER * i) for i in range(27)]
    matrix = nmod_mat([[word(z) >> i & 1 for i in range(27)] for z in powers], 2)
    basis = [
        sum((z for z, c in zip(powers, row) if c), field.zero()) for row in matrix.inv().tolist()
    ]
    for i, z in enumerate(basis):
        assert z**Q == z and word(z) % Q == 1 << i
    return basis


def project(value, weight):
    weighted = weight * value
    return word(weighted + weighted**Q) % (1 << BITS)


def tag_groups(field, basis, first, weight=None, check=None):
    """List compatible candidate groups before filtering against public indices."""
    if first == 0:
        return [()]
    poly = fq_default_poly_ctx(field)
    conjugate = first**Q
    norm = first * conjugate
    groups = []
    if norm == 1:
        groups.append((first,))
    pair = poly([first / conjugate, first, 1]).roots(multiplicities=False)
    if len(pair) == 2 and all(z**ORDER == 1 for z in pair):
        groups.append(tuple(pair))
    if weight is None:
        return groups
    groups = [group for group in groups if project(sum(z**3 for z in group), weight) == check]
    if norm == 1:
        return groups

    # Each completion gives the trace and norm of weight * (1 + norm) * u*v*w.
    scale = weight * (1 + norm)
    scale_norm = scale**ORDER
    low = check ^ project(first**3, weight)
    for high in range(1 << (27 - BITS)):
        bits = low | (high << BITS)
        trace = sum((z for i, z in enumerate(basis) if bits >> i & 1), field.zero())
        for value in poly([scale_norm, trace, 1]).roots(multiplicities=False):
            product = value / scale
            if product**ORDER != 1:
                continue
            cubic = poly([product, product * conjugate, first, 1])
            roots = cubic.roots(multiplicities=False)
            if len(roots) == 3 and all(z**ORDER == 1 for z in roots):
                groups.append(tuple(roots))
    return groups


def addresses(groups, step, count, eligible):
    """Stream the public labels, keeping only relevant tags whose indices are in W."""
    wanted = set().union(*groups)
    found = {}
    tag = step**0
    for t in range(count):
        if tag in wanted and eligible(t):
            found[tag] = t
        tag *= step
    return [
        tuple(sorted(found[tag] for tag in group))
        for group in groups
        if all(tag in found for tag in group)
    ]


def choose(groups, clean, rng):
    """Give pairs priority over triples and choose uniformly among ties."""
    if not groups:
        return None
    size = min(map(len, groups))
    group = rng.choice([g for g in groups if len(g) == size])
    return next((t for t in group if t in clean), None)


def bernstein(polynomial, low, high):
    scaled = translate(polynomial, low, high - low)
    return [
        sum(scaled[j] * Fraction(comb(i, j), comb(8, j)) for j in range(i + 1)) for i in range(9)
    ]


def floor(tolerance, pairs_only):
    """Bound ideal selection before the allowance for unscreened squares."""
    if pairs_only:
        x = [0, 1, -1, 0, 2, -5, 9, -14, 0]
        z = [0] * 9
        charge = 1
        start = 8
    else:
        x = [0, 1, -1, 1 - MISS, 2 * MISS - 1, 0, 0, 0, 0]
        z = [(1 - 2 * MISS) * (-1) ** k * comb(k, 4) for k in range(9)]
        charge = MISS
        start = 5
    # All forward differences from start are nonpositive, including order zero.
    for j in range(9):
        assert sum(x[k] * comb(start, k - j) for k in range(j, 9)) <= 0
    for total in range(12):
        for primes in range(total + 1):
            value = sum(x[k] * comb(primes, k) - z[k] * comb(total, k) for k in range(9))
            value -= charge * (total - primes)
            limit = int(primes > 0 and total <= 2)
            if not pairs_only and total == 3 and primes:
                limit = 1 - MISS
            assert value <= limit
    for k in range(2, 9):
        x[k] = (x[k] - tolerance * abs(x[k])) / factorial(k)
        z[k] = (z[k] + tolerance * abs(z[k])) / factorial(k)
    low, high = CLEAN * LOW, CLEAN * HIGH
    extra = (SQUARE_PART - CLEAN) * HIGH
    derivative = [j * z[j] for j in range(1, 9)] + [0]
    assert min(bernstein(derivative, low, high + extra)) >= 0
    success = bernstein(x, low, high)
    penalty = bernstein(z, low + extra, high + extra)
    return min(a - b for a, b in zip(success, penalty)) - charge * extra


def controls(field, alpha, basis, weight):
    """Test every subset through size three, including an explicit triple tie."""
    trials = 0
    for size in range(4):
        for positions in combinations(range(10), size):
            first = sum((alpha**t for t in positions), field.zero())
            third = sum((alpha ** (3 * t) for t in positions), field.zero())
            if size <= 2:
                groups = tag_groups(field, basis, first)
                assert addresses(groups, alpha, 10, lambda t: True) == [positions]
            groups = tag_groups(field, basis, first, weight, project(third, weight))
            assert addresses(groups, alpha, 10, lambda t: True) == [positions]
            trials += 1

    # A subcircle supplies two distinct triples on the actual public index interval.
    stride = ORDER // 513
    assert 513 * stride == ORDER and 269 * stride < T
    step = alpha**stride
    triples = [(0, 234, 243), (1, 2, 15)]
    first, other = (sum(step**t for t in group) for group in triples)
    third, different = (sum(step ** (3 * t) for t in group) for group in triples)
    assert first == other and third != different
    tied_weight = 1 / (third + different)
    assert project(third, tied_weight) == project(different, tied_weight)
    selected = set().union(*triples)
    groups = tag_groups(field, basis, first, tied_weight, project(third, tied_weight))
    assert sorted(addresses(groups, step, 270, selected.__contains__)) == triples
    assert project(third, weight) != project(different, weight)
    groups = tag_groups(field, basis, first, weight, project(third, weight))
    assert addresses(groups, step, 270, selected.__contains__) == [triples[0]]
    print("Small subsets and explicit tied triple pair", trials, triples)


def reduced(field, alpha, basis, weight):
    """Compute both weighted sums from rectangular strips on seven full small disks."""
    q, count, strips = 4096, 5, 8
    width = 512 // strips
    unit = q // 16
    generator = alpha ** pow(unit, -1, ORDER)
    assert generator**unit == alpha
    top = max((i + 1) ** 2 + h * h for i, h in enumerate(heights(strips)))
    assert top * width**2 == 85 * q
    rng = Random(20261219)
    grids = primes = marks = 0
    for k in range(1, q, 240):
        extra = k + (1 + 15 * count) * q
        if not any(p % 4 == 3 and extra % p == 0 and extra % (p * p) for p in small_primes(257)):
            continue
        c = (k + q - 17) // 240
        first = third = field.zero()
        for i, height in enumerate(heights(strips)):
            buckets = {}
            for x in range(1, height * width, 2):
                if x * x % 240 == 1:
                    a = (x * x - 1) // 240
                    buckets.setdefault(a % unit, []).append(generator**a)
            for y in range(i * width, (i + 1) * width, 4):
                if y * y % 240 == 16:
                    b = (y * y - 16) // 240
                    for left in buckets.get((c - b) % unit, ()):
                        tag = left * generator ** ((b - c) % ORDER)
                        first += tag
                        third += tag**3
        labels = [k + (1 + 15 * t) * q for t in range(count)]
        direct = tuple(t for t, n in enumerate(labels) if direct_count(n) % 2)
        prime = {t for t, n in enumerate(labels) if fmpz(n).is_prime()}
        clean = {t for t, n in enumerate(labels) if all(n % p for p in small_primes(257))}
        assert set(direct) & clean == prime and len(direct) <= 3
        assert first == sum((alpha**t for t in direct), field.zero())
        assert third == sum((alpha ** (3 * t) for t in direct), field.zero())
        groups = tag_groups(field, basis, first, weight, project(third, weight))
        decoded = addresses(groups, alpha, count, lambda t: True)
        assert decoded == [direct]
        candidate = choose(decoded, clean, rng)
        assert (candidate in prime) if prime else (candidate is None)
        grids += 1
        primes += len(prime)
        marks += len(direct)
    assert (grids, primes, marks) == (7, 11, 12)
    print("Grids, labels, primes, marks", grids, grids * count, primes, marks)


def main():
    field = fq_default_ctx(2, 54, "a")
    alpha = field.gen() ** (Q - 1)
    assert alpha**ORDER == 1 and ORDER == 3**4 * 19 * 87211
    assert all(fmpz(p).is_prime() and alpha ** (ORDER // p) != 1 for p in (3, 19, 87211))
    assert T < 2 * ORDER // 3 and Q % 3 == 2
    basis = trace_basis(field)
    weight = field.gen()
    controls(field, alpha, basis, weight)
    reduced(field, alpha, basis, weight)
    risk = Fraction(SQUARE_PART // 3 - 1, 2 << BITS) + Fraction(1, 1 << BITS)
    assert risk < MISS
    print("Triple success floor", float(1 - risk))
    tail = large_square_tail()
    for percent in (3, 5, 6, 7):
        tolerance = Fraction(percent, 100)
        pair = floor(tolerance, True) - tail
        triple = floor(tolerance, False) - tail
        print("Tolerance %, 54 bits, 76 bits", percent, float(pair), float(triple))
        if percent == 5:
            assert pair > Fraction(38488, 100000) and triple > Fraction(50293, 100000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.threads = 1
    main()
