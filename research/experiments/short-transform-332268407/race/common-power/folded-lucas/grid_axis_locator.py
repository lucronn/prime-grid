"""One batch of quartic-root counters locating up to two hits in the first occupied shell."""
from functools import cache
from itertools import combinations
from math import comb
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly

from grid_axis_mark import controls
from grid_axis_window import records


def transform(rows, x):
    return sum(((row & x).bit_count() % 2) << i for i, row in enumerate(rows))


def random_map(width, rng):
    """Uniform invertible binary matrix by rejection, its inverse, and a translation."""
    while True:
        rows = tuple(rng.getrandbits(width) for _ in range(width))
        work = [row | (1 << (width+i)) for i, row in enumerate(rows)]
        for i in range(width):
            pivot = next((j for j in range(i, width) if work[j] >> i & 1), None)
            if pivot is None:
                break
            work[i], work[pivot] = work[pivot], work[i]
            for j in range(width):
                if i != j and work[j] >> i & 1:
                    work[j] ^= work[i]
        else:
            inverse = tuple(row >> width for row in work)
            return rows, inverse, rng.getrandbits(width)


@cache
def modulus(m):
    """First monic irreducible of degree m with constant term one."""
    for v in range((1 << m)+1, 2 << m, 2):
        p = nmod_poly([(v >> i) & 1 for i in range(m+1)], 2)
        if p.factor()[1] == [(p, 1)]:
            return v
    raise AssertionError("Missing binary field polynomial")


def multiply(m, x, y):
    result = 0
    poly = modulus(m)
    while y:
        if y & 1:
            result ^= x
        x <<= 1
        if x >> m:
            x ^= poly
        y >>= 1
    return result


@cache
def root_product(m, i, j):
    """Square root of the product of binary basis vectors i and j."""
    product = multiply(m, 1 << i, 1 << j)
    root = product
    for _ in range(m-1):
        root = multiply(m, root, root)
    assert multiply(m, root, root) == product
    return root


def correction(m, x):
    high = 0
    for i, j in combinations((b for b in range(m) if x >> b & 1), 2):
        high ^= root_product(m, i, j)
    return high


def solve_pair(m, total, product):
    """Solve x^2 + total*x = product over the binary field by row reduction."""
    if not total:
        return []
    pivots = {}
    for i in range(m):
        tag = 1 << i
        value = multiply(m, tag, tag ^ total)
        while value:
            b = value.bit_length()-1
            if b not in pivots:
                pivots[b] = value, tag
                break
            row, source = pivots[b]
            value ^= row
            tag ^= source
    root = 0
    while product:
        b = product.bit_length()-1
        if b not in pivots:
            return []
        row, source = pivots[b]
        product ^= row
        root ^= source
    return [root, root ^ total]


def counter_size(width):
    return 1 + width*(width+1)//2


def add_roots(counters, y, roots):
    """Accumulate a label with the indicated multiplicity, using only residues mod 16."""
    r = roots % 16
    if not r:
        return
    if y == 0:
        counters[0] = (counters[0]+r) % 16
        return
    m = y.bit_length()-1
    begin = counter_size(m)
    counters[begin] = (counters[begin]+r) % 16
    x = y ^ (1 << m)
    high = correction(m, x)
    for i in range(m):
        weight = ((x >> i) & 1) + 2*((high >> i) & 1)
        counters[begin+1+i] = (counters[begin+1+i]+r*weight) % 16


def pack(counters):
    if any(v % 4 for v in counters):
        raise ValueError("Incomplete quartic root totals")
    packed = bytearray((len(counters)+3)//4)
    for j, v in enumerate(counters):
        packed[j//4] |= (v//4) << (2*(j % 4))
    return bytes(packed)


def read_shells(packed, width):
    """Read possible y values. Any proposed label still needs independent verification."""
    if len(packed) != (counter_size(width)+3)//4:
        raise ValueError("Incorrect summary length")

    def get(j):
        return (packed[j//4] >> (2*(j % 4))) & 3

    if get(0) == 1:
        return [0]
    for m in range(width):
        begin = counter_size(m)
        count = get(begin)
        if count == 0:
            continue
        if count == 3:
            return []
        digits = [get(begin+1+i) for i in range(m)]
        total = sum((d & 1) << i for i, d in enumerate(digits))
        high = sum((d >> 1) << i for i, d in enumerate(digits))
        root = high ^ correction(m, total)
        if count == 1:
            return [] if root else [(1 << m) + total]
        if m == 0:
            return []
        product = multiply(m, root, root)
        return [(1 << m)+x for x in solve_pair(m, total, product)]
    return []


def trial(width, mapping, counts):
    rows, inverse, offset = mapping
    counters = bytearray(counter_size(width))
    for j, r in counts:
        y = transform(rows, j) ^ offset
        add_roots(counters, y, r)
    packed = pack(counters)
    return [transform(inverse, y ^ offset) for y in read_shells(packed, width)]


def check_pairs(rng):
    cases = 0
    for m in range(23):
        if m <= 7:
            tags = range(1 << m)
        else:
            tags = [0, (1 << m)-1] + rng.sample(range(1, (1 << m)-1), 14)
        for k in (1, 2):
            for selected in combinations(tags, k):
                counters = bytearray(counter_size(m+1))
                expected = {(1 << m)+x for x in selected}
                for y in expected:
                    add_roots(counters, y, 4)
                assert set(read_shells(pack(counters), m+1)) == expected
                cases += 1
    print("Exact singleton and pair checks across all tag widths", cases)
    # Five occupied positions can imitate a singleton outside their set.
    collision = bytearray(counter_size(5))
    for y in (16, 17, 18, 26, 29):
        add_roots(collision, y, 4)
    single = bytearray(counter_size(5))
    add_roots(single, 20, 4)
    assert collision == single and read_shells(pack(collision), 5) == [20]


def small_labels(rng):
    data = sorted(n for n, _ in controls())
    verified = {n for n in data if fmpz(n).is_prime()}
    sample = [n for n in data if n in verified][:6] + [n for n in data if n not in verified][:6]
    roots = [sum(pow(x, 4, n) == 1 for x in range(n)) for n in sample]
    assert all((r % 16) == 4*(n in verified) for r, n in zip(roots, sample))
    hits = successes = guaranteed = rejected = 0
    for mask in range(1 << len(sample)):
        mapping = random_map(4, rng)
        rows, inverse, offset = mapping
        assert all(transform(inverse, transform(rows, i)) == i for i in range(16))
        subset = [(i, r) for i, r in enumerate(roots) if mask >> i & 1]
        winners = [i for i, _ in subset if sample[i] in verified]
        proposal = trial(4, mapping, subset)
        if not winners:
            assert not proposal
            continue
        hits += 1
        first = min((transform(rows, i)^offset).bit_length() for i in winners)
        expected = [i for i in winners if (transform(rows, i)^offset).bit_length() == first]
        if len(expected) <= 2:
            guaranteed += 1
            assert sorted(proposal) == sorted(expected)
        successes += bool(proposal and proposal[0] in winners)
        rejected += bool(proposal and proposal[0] not in winners)
    print("Small labels and literal quartic-root counts", sample, roots)
    print("Subsets, nonempty prime sets, good first shells, verified firsts, rejected firsts",
          1 << len(sample), hits, guaranteed, successes, rejected)


def false_singleton():
    """A fixed invertible map sends five real primes to a false singleton summary."""
    labels = sorted(n for n, _ in controls())[:19]
    roots = [sum(pow(x, 4, n) == 1 for x in range(n)) for n in labels]
    rows = (25, 10, 30, 18, 16)
    inverse = (11, 24, 22, 26, 16)
    offset = 21
    assert all(transform(inverse, transform(rows, j)) == j for j in range(32))
    primes = [n for n in labels if fmpz(n).is_prime()]
    assert primes == [17, 257, 401, 1601, 3137]
    assert [n for n in labels if pow(3, (n-1)//2, n) == n-1] == primes
    proposal = trial(5, (rows, inverse, offset), enumerate(roots))
    assert proposal == [14]
    candidate = labels[proposal[0]]
    assert candidate == 7745 and candidate % 5 == 0
    actual = bytearray(counter_size(5))
    for j, multiplicity in enumerate(roots):
        add_roots(actual, transform(rows, j) ^ offset, multiplicity)
    singleton = bytearray(counter_size(5))
    add_roots(singleton, transform(rows, proposal[0]) ^ offset, 4)
    assert actual == singleton
    residue = pow(3, (candidate-1)//2, candidate)
    assert residue == 4656 and residue != candidate-1
    print("Five real primes, rejected proposal, Euler residue", primes, candidate, residue)


def full_width(rng):
    width = 23
    holes = set(records()[:, 1].tolist())
    remaining = (1 << width)-len(holes)
    assert remaining == 8_388_094
    print("Raw bits, packed bytes, unresolved", 4*counter_size(width),
          len(pack(bytearray(counter_size(width)))), remaining)
    for size in (1, 2, 3, 8, 64, 4096):
        repetitions = 512 if size <= 64 else 16
        # A contiguous power-of-two interval is an affine flat in binary coordinates.
        assert size <= min(holes)
        winners = range(size)
        good = verified = false = 0
        for _ in range(repetitions):
            mapping = random_map(width, rng)
            rows, _, offset = mapping
            proposal = trial(width, mapping, ((i, 4) for i in winners))
            ranks = [(transform(rows, i)^offset).bit_length() for i in winners]
            if ranks.count(min(ranks)) <= 2:
                good += 1
                assert sorted(proposal) == [i for i in winners if ranks[i] == min(ranks)]
            verified += bool(proposal and proposal[0] in winners)
            false += bool(proposal and proposal[0] not in winners)
        print("Planted, maps, good first shells, valid firsts, rejected firsts",
              size, repetitions, good, verified, false)
    return remaining


def recoverable_subsets(width, k):
    """Count k-subsets with one or two hits in the first occupied shell."""
    n = 1 << width
    good = comb(n-1, k-1)  # Address zero is occupied.
    for level in range(width):
        size = 1 << level
        later = n - 2*size
        good += size * comb(later, k-1)
        if k >= 2:
            good += comb(size, 2) * comb(later, k-2)
    return good


def model_check(remaining):
    """Illustrative independent hits on survivors, then a uniform shuffle of all addresses."""
    width = 23
    with ctx.workprec(160):
        rates = [arb(recoverable_subsets(width, k)) / comb(1 << width, k)
                 for k in range(1, 21)]
        half = arb(1)/2
        p_half = 1 - half**(arb(1)/remaining)
        for p, lower, upper in (
            (p_half, "0.49545997", "0.49545999"),
            (arb(1)/11_900_000, "0.50110265", "0.50110266"),
        ):
            empty = (1-p)**remaining
            mass = empty
            success = arb(0)
            covered = empty
            for k, rate in enumerate(rates, 1):
                mass *= (remaining-k+1)*p / (k*(1-p))
                covered += mass
                success += mass*rate
            # Allow any outcome on the omitted tail, including total failure.
            assert 1-covered < arb("1e-22")
            print("Illustrative 1/p, nonempty, guaranteed event, omitted mass",
                  1/p, 1-empty, success, 1-covered)
            assert success > arb(lower)
            assert success + (1-covered) < arb(upper)


def shuffled_checks():
    for d in range(2, 11):
        n = 1 << d
        for k in range(1, n+1):
            good = recoverable_subsets(d, k)
            difference = 7*n*good - (6*n+4)*comb(n, k)
            assert difference >= 0 and (k != 3 or difference == 0)

    # A single forward array stores the index at each y. Count in that order.
    width = 23
    order = np.arange(1 << width, dtype=np.uint32)
    rng = np.random.default_rng(2310)
    started = process_time()
    rng.shuffle(order)
    elapsed = process_time() - started
    print("Shuffled full-width address bytes and CPU seconds", order.nbytes, elapsed)
    for size in (1, 2, 3, 64, 4096):
        positions = np.flatnonzero(order < size).tolist()
        assert len(positions) == size
        counters = bytearray(counter_size(width))
        for y in positions:
            add_roots(counters, y, 4)
        proposed = read_shells(pack(counters), width)
        expected = [y for y in positions if y.bit_length() == positions[0].bit_length()]
        if len(expected) <= 2:
            assert sorted(proposed) == expected
        print("Shuffle planted, first occupied, proposed labels",
              size, len(expected), [int(order[y]) for y in proposed])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    rng = Random(2310)
    started = process_time()
    check_pairs(rng)
    small_labels(rng)
    false_singleton()
    remaining = full_width(rng)
    shuffled_checks()
    model_check(remaining)
    print("CPU seconds after imports", process_time()-started)
