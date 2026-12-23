"""One pass over coprime splits, with a binary three-location decoder."""

from collections import Counter
from functools import lru_cache, reduce
from hashlib import sha256
from itertools import combinations_with_replacement
from math import comb, gcd, isqrt
from operator import xor
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, fq_default_ctx, fq_default_poly_ctx

from proth_diffusion_unitary import CASES, exact_count_term, survivors

WIDTH = 21
MASK = (1 << WIDTH)-1
BUCKET = 5
FIELD = fq_default_ctx(2, WIDTH, "b")
POLYS = fq_default_poly_ctx(FIELD)


def element(x):
    return FIELD([(x >> i) & 1 for i in range(WIDTH)])


def binary(v):
    return sum(int(x) << i for i, x in enumerate(v.to_list()))


@lru_cache(maxsize=4096)
def tag(x):
    """Store odd powers one, three and five as a single XOR word."""
    assert 0 < x <= MASK
    u = element(x)
    return x | (binary(u**3) << WIDTH) | (binary(u**5) << (2*WIDTH))


def locate(word):
    s, cube, fifth = (element((word >> shift) & MASK) for shift in (0, WIDTH, 2*WIDTH))
    delta = cube+s**3
    if delta.is_zero():
        if fifth != s**5:
            return None
        return [] if s.is_zero() else [binary(s)]
    pairs = (fifth+s*s*cube)/delta
    triple = delta+s*pairs
    roots = POLYS([triple, pairs, s, 1]).roots()
    if len(roots) != 3:
        return None
    found = sorted(binary(x) for x, _ in roots if not x.is_zero())
    return found if reduce(xor, map(tag, found), 0) == word else None


def project(m, width, weights):
    """Use only the sieve cutoff and the index-to-word dictionary."""
    result = reduce(xor, weights.values(), 0)
    if not weights:
        return result
    limit = isqrt(1+((2+3*max(weights)) << m))
    # Widths here are even and exclude every factor through width.
    for d in range(width+1, limit+1, 2):
        if d % 3 == 0:
            continue
        i = (-pow(2, -m, d)-2)*pow(3, -1, d) % d
        if i not in weights:
            continue
        n = 1+((2+3*i) << m)
        if d*d < n and gcd(d, n//d) == 1:
            result ^= weights[i]
    return result


def literal(n):
    """Independent count of all small-side unitary divisors, including 1."""
    return sum(1 for a in range(1, isqrt(n)+1)
               if n % a == 0 and gcd(a, n//a) == 1)


def controls():
    print("Field", FIELD.modulus())
    rng = Random(20261217)
    cases = 0
    for k in range(4):
        triples = list(combinations_with_replacement((1, 2, 3, MASK//2, MASK-1, MASK), k))
        if k:
            triples.extend([rng.randrange(1, MASK+1) for _ in range(k)] for _ in range(256))
        for xs in triples:
            word = reduce(xor, map(tag, xs), 0)
            expected = sorted(x for x, count in Counter(xs).items() if count % 2)
            assert locate(word) == expected
            cases += 1
    print("Planted words", cases)
    assert locate(tag(17)^tag(17)) == []
    assert locate(tag(17)^tag(17)^tag(23)) == [23]
    totals = Counter()
    for m, width in CASES:
        live = survivors(m, width)
        positions = list(live)
        primes = {i for i, n in live.items() if pow(3, (n-1)//2, n) == n-1}
        assert primes == {i for i, n in live.items() if fmpz(n).is_prime()}
        assert primes == {i for i, n in live.items() if literal(n) & 1}
        # Eight random XOR masks catch indexing errors even in crowded groups.
        for _ in range(8):
            weights = {i: rng.getrandbits(63) for i in positions}
            assert project(m, width, weights) == reduce(xor, (weights[i] for i in primes), 0)
        for start in range(0, len(positions), 3):
            part = positions[start:start+3]
            weights = {i: tag(i+1) for i in part}
            expected = [i+1 for i in part if i in primes]
            assert locate(project(m, width, weights)) == expected
            totals[len(expected)] += 1
    assert sum(k*v for k, v in totals.items()) == 189
    print("Disjoint lists by number of primes", sorted(totals.items()))


def benchmark():
    times = []
    for _ in range(5):
        scan = direct = 0
        for m, width in CASES:
            live = survivors(m, width)
            weights = {i: tag(1+j//BUCKET) for j, i in enumerate(live)}
            start = process_time()
            actual = project(m, width, weights)
            middle = process_time()
            primes = [i for i, n in live.items() if pow(3, (n-1)//2, n) == n-1]
            finish = process_time()
            assert actual == reduce(xor, (weights[i] for i in primes), 0)
            scan += middle-start
            direct += finish-middle
        times.append((scan*1000, direct*1000, scan/direct))
    print("Median ms scan, ms Proth, ratio", *(round(median(row), 5) for row in zip(*times)))


def scaling():
    for m in (17, 21, 25, 29):
        width = 512
        live = survivors(m, width)
        weights = {i: tag(1+j//BUCKET) for j, i in enumerate(live)}
        start = process_time()
        actual = project(m, width, weights)
        middle = process_time()
        primes = [i for i, n in live.items() if pow(3, (n-1)//2, n) == n-1]
        finish = process_time()
        assert actual == reduce(xor, (weights[i] for i in primes), 0)
        assert primes == [i for i, n in live.items() if fmpz(n).is_prime()]
        print("Scale m, labels, primes, upper d, scan and Proth ms", m, len(live), len(primes),
              isqrt(max(live.values())), round(1000*(middle-start), 4), round(1000*(finish-middle), 4))


def bulk_tag(buckets):
    """Sum all three field powers via 21 masked XORs and Frobenius linearity."""
    import numpy as np

    first = int(np.bitwise_xor.reduce(buckets))
    cube = FIELD.zero()
    fifth = FIELD.zero()
    for j in range(WIDTH):
        column = np.bitwise_xor.reduce(buckets, where=(buckets & (1 << j)) != 0)
        total = element(int(column))
        cube += total*FIELD.gen()**(2*j)
        fifth += total*FIELD.gen()**(4*j)
    return first | (binary(cube) << WIDTH) | (binary(fifth) << (2*WIDTH))


def archive():
    """Evaluate the entire known 31-to-34-bit contribution on the trial prefix."""
    import numpy as np
    from proth_eta_band34 import COUNT, DIGEST, FILE, trial31

    start = process_time()
    raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    indices = (np.frombuffer(raw, dtype="<u8") % COUNT).astype(np.uint32)
    labels, multiplicities = np.unique(indices, return_counts=True)
    mask = np.frombuffer(trial31(), dtype=np.uint8)
    assert ((mask[labels//8] >> (labels%8)) & 1).all()
    prefix = np.cumsum(np.bitwise_count(mask), dtype=np.uint32)
    assert prefix[-1] == 5_263_001
    # Zero-based rank via the count up to the end of this byte.
    ranks = prefix[labels//8]-np.bitwise_count(mask[labels//8] >> (labels%8))
    buckets = 1+ranks//BUCKET
    odd = buckets[multiplicities % 2 == 1]
    assert bulk_tag(buckets[:256]) == reduce(xor, (tag(int(x)) for x in buckets[:256]), 0)
    partial = bulk_tag(odd)
    complete = bulk_tag(buckets)
    assert partial ^ bulk_tag(buckets[multiplicities % 2 == 0]) == complete
    # A second summation works on individual records, with duplicates.
    assert bulk_tag(np.repeat(buckets, multiplicities)) == partial
    histogram = np.bincount(multiplicities).tolist()
    subsets = int(((1 << multiplicities)-1).sum())
    assert histogram == [0, 442821, 20413, 628, 17] and subsets == 508_711
    assert (partial, complete) == (4_670_703_002_546_493_364, 3_294_270_766_419_542_125)
    print("Archive factors, hit labels, multiplicities", len(indices), len(labels), histogram)
    print("Nonempty subsets, prime-only XOR, all subsets XOR, CPU",
          subsets, partial, complete, process_time()-start)


def model():
    total = MASK*BUCKET
    terms = [exact_count_term(total-1057, total, k) for k in (1, 2, 3)]
    # With up to three primes only two in the same bucket can hide every hit.
    lost = MASK*comb(BUCKET, 2)*(arb(167)/10**9)**2
    floor = sum(terms)-lost
    assert floor > arb("0.709")
    print("Positions, conditional lower estimate, within-bucket loss",
          total, floor.str(15), lost.str(8))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    controls()
    benchmark()
    scaling()
    archive()
    model()
