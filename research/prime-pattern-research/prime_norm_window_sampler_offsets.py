"""Conditional transfer of strike records from displaced positions in the grid."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, log1p, prod, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from cf_sieve import prime_quotients
from prime_norm_prefix import H
from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_flip import (
    EARLY, ROWS, SHARED, SLOTS, STRIDE, TRIALS, VISIBLE, WIDTH, density, screen,
)
from prime_norm_window_sampler_occupancy import V_MAX
from prime_norm_window_sampler_panels import progression

# Global, target, and later cutoff exponents, width, truncation, catalog bits.
PLANS = ((25, 32, 64, 16_384, 87_000, 1024),
         (22, 27, 4096, 64, 4000, 1600),
         (22, 27, 131_072, 1, 125, 25))


def side_information():
    counts, sums = prime_quotients(27)
    early = 22*(counts[2**22]-counts[2**20])
    assert early == 4_706_284
    prices = {}
    for cutoff in (25, VISIBLE):
        n = 1 << cutoff
        cost = arb(0)
        for j in range(1, n//2**20):
            a, b = n//(j+1), n//j
            count = counts[b]-counts[a]
            cost += count*(arb(sums[b]-sums[a])/count).log()/arb(2).log()
        prices[cutoff] = cost
    assert prices[25] < 47_000_000 and prices[27] < 192_223_528
    low = sum((j-1)*(counts[2**j]-counts[2**(j-1)]) for j in range(21, 28))
    assert low == 187_936_788 and SHARED < 2**25
    print("costs of global records and quotient lower product bits",
          early, *map(float, prices.values()), low)
    return {25: 47_000_000, 22: early+START_BITS-low+1}


def check(side, base, direct, depth, width, order, catalog, shifted_row=None):
    two = arb(2)
    ln2 = two.log()
    a = base*ln2
    b = depth*ln2
    mu = width*(1+two**-base)*((b+1/(2*b))/(a-1/(2*a))).log()
    tail_log = order*(1+(2*mu/order).log())/ln2+catalog
    # Bound both the truncated expansion and its positive error envelope.
    bits = side[base]+200_000+10+catalog+3
    charge = bits+order*(depth+(1+(arb(2*width)/order).log())/ln2)
    room = START_BITS-H//2-30-charge
    assert tail_log < -128 and room > 100_000
    assert 113_000_000+side[base]+200_000+order*depth < H-34
    assert (2*ROWS+1)*two**(192_223_528+SHARED-START_BITS) < two**-460
    if shifted_row is not None:
        # The replica's other columns can occasionally share the target's root.
        t, hits, collisions = shifted_row
        assert catalog >= 25 and base == 22 and direct == 27 and depth == 64
        mid = direct*ln2
        overlap_mean = width*((b+1/(2*b))/(mid-1/(2*mid))).log()
        assert t < min(order, hits, collisions) and t*depth < START_BITS-200
        exceptional = 2*SLOTS*two**catalog*2*(overlap_mean/(collisions-t))**t
        many = two**catalog*(mu/(hits-t))**t
        assert exceptional < two**-150 and many < two**-128
        print("shifted width, overlap mean, exceptional, hit tail",
              width, *map(float, (overlap_mean, exceptional, many)))
        exponent = hits+collisions
    else:
        exponent = order
    if base == 22 and shifted_row is None:
        assert catalog >= 25*width
    likelihood = (exponent*two**-direct).exp()
    c = likelihood/(density(direct)*(H-34)*ln2)
    # Relative to the fixed-address conditional prime rate with the exact product.
    ratio = likelihood*H/(H-34)*(1+two**-100)
    print("depth, hit mean, log2 tail, spare endpoint bits, coefficient, relative ceiling",
          depth, *map(float, (mu, tail_log, room, c, ratio)))
    print("two proposals, required for half",
          float(2*c+two**-80), int(((arb(".5")-two**-80)/c).ceil().unique_fmpz()))
    assert SLOTS < 2**24 and 2*c+two**-80 < arb("3.45e-7")
    assert ratio < (arb("1.000336") if shifted_row else arb("1.000031"))
    assert (arb(V_MAX)*H*ln2)**-1 > two**-24


def audit_record():
    """Exact finite likelihood comparison, including an adaptive second offset."""
    primes = (7, 11, 13, 17)
    total = prod(primes)
    traces = Counter()
    wins = Counter()
    sequences = 0
    for residues in product(*(range(p) for p in primes)):
        first = tuple((v+1) % p == 0 for v, p in zip(residues, primes))
        move = 2 if any(first) else 4
        second = tuple((v+move) % p == 0 for v, p in zip(residues, primes))
        key = (first, move, second)
        traces[key] += 1
        wins[key] += int(all(residues))
        sequences += 1
    mass = prod(p-1 for p in primes)
    for (first, move, second), n in traces.items():
        occupied = tuple(x or y for x, y in zip(first, second))
        exact = prod(Fraction(p, p-1) if hit else Fraction(p*(p-3), (p-1)*(p-2))
                     for p, hit in zip(primes, occupied))
        ratio = Fraction(wins[first, move, second]*total, n*mass)
        assert ratio == exact <= Fraction(7, 6)**sum(occupied)
    assert sequences == total and sum(wins.values()) == mass
    bad = Fraction(1, 1-Fraction(1, primes[0]))
    assert bad > 1  # Probing the forbidden target residue makes a blank informative.

    # For a fixed, single alternative the missed-hit ratio is a finite product.
    samples = [p for p in range(20, 252)
               if all(p % k for k in range(2, int(p**.5)+1))]
    ratio = prod(1-Fraction(1, (p-1)**2) for p in samples)
    print("adaptive residue assignments, paths, toy no-hit ratio", total, len(traces), float(ratio))


def check_truncation():
    tested = 0
    for n in range(10):
        for k in range(1, 10):
            for mask in range(1 << n):
                # The gate tests whether a designated subset has a hit.
                gate = int(bool(mask))
                m = mask.bit_count()
                truncated = sum((-1)**(j+1)*comb(m, j) for j in range(1, min(m+1, k)))
                assert abs(truncated-gate) <= 2**k*comb(n, k)
                tested += 1
        # A gate with arbitrary inputs, represented by its basis of point masses.
        for k in range(1, 10):
            norm = 0
            for t in range(n+1):
                value = sum((-1)**(j-t)*comb(n-t, j-t) for j in range(t, min(n+1, k)))
                norm += comb(n, t)*abs(value-int(t == n))
            assert norm <= 2**k*comb(n, k)
    print("truncation controls", tested)


def rank_test(depth, bits):
    """New disjoint toy rows. Freeze the likelihood ranking before checking primes."""
    start = process_time()
    rng = np.random.default_rng(219000000+depth)
    size = 512
    step, (origin,) = progression(depth, 5, 1)
    offsets = np.arange(TRIALS*WIDTH, (TRIALS+size)*WIDTH).reshape(size, WIDTH)
    assert offsets.max() < STRIDE and origin+step*(STRIDE << bits) < 3**(3*depth)
    centers = rng.integers(1 << bits, size=(size, 1))
    source = origin+step*(STRIDE*centers+offsets)
    eligible = screen(source, EARLY) == 0
    late = [p for p in range(20, 252) if fmpz(p).is_prime()]
    score = np.zeros(source.shape)
    for p in late:
        score += (source % p == 0)*log1p(1/(p-2))
    permutation = rng.permuted(np.broadcast_to(np.arange(WIDTH), source.shape), axis=1)
    rows = np.arange(size)[:, None]
    ranked = np.where(eligible, score, -1)[rows, permutation]
    leaders = permutation[rows, np.argsort(-ranked, axis=1, kind="stable")[:, :2]]
    random = permutation[rows, np.argsort(ranked < 0, axis=1, kind="stable")[:, :2]]
    assert eligible[rows, leaders].all() and eligible[rows, random].all()
    selected = process_time()

    outcomes = np.zeros((size, WIDTH), dtype=np.uint32)
    own = oracle = tested = 0
    for j in range(bits):
        target = origin+step*(STRIDE*(centers ^ (1 << j))+offsets)
        assert np.array_equal(screen(target, EARLY) == 0, eligible)
        clear = eligible & (screen(target, late) == 0)
        assert clear.sum(axis=1).min() >= 2
        local = permutation[rows, np.argsort(~clear[rows, permutation],
                                             axis=1, kind="stable")[:, :2]]
        truth = np.array([bool(fmpz(int(n)).is_prime()) for n in target.flat]).reshape(source.shape)
        assert not np.any(truth & ~clear)
        own += int(np.any(truth[rows, local], axis=1).sum())
        oracle += int(np.any(truth, axis=1).sum())
        tested += target.size
        outcomes |= truth.astype(np.uint32) << j

    def wins(pairs):
        return sum(int(a | b).bit_count() for a, b in outcomes[rows, pairs])

    # Shuffle the entire neighbor vector at each site, keeping all dependencies
    # on the same center. Every unordered pair has equal probability.
    mean = variance = 0
    numerator = denominator = 1
    weights = [15**j*14**(bits-j) for j in range(bits+1)]
    for vec, mask in zip(outcomes, eligible, strict=True):
        x = vec[mask]
        a, b = np.triu_indices(len(x), k=1)
        counts = np.bitwise_count(x[a] | x[b])
        mean += counts.mean()
        variance += counts.var()
        freq = np.bincount(counts, minlength=bits+1)
        numerator *= sum(int(n)*v for n, v in zip(freq, weights, strict=True))
        denominator *= len(counts)*14**bits
    predicted = wins(leaders)
    print("depth, targets, comparisons, ranked, random, direct, available",
          depth, tested, size*bits, predicted, wins(random), own, oracle)
    print("shuffle mean, sd, z, enrichment, screen seconds, controls seconds",
          mean, sqrt(variance), (predicted-mean)/sqrt(variance), predicted/mean,
          selected-start, process_time()-selected)
    return Fraction(numerator*14**predicted, denominator*15**predicted)


if __name__ == "__main__":
    with ctx.workprec(192):
        side = side_information()
        for plan in PLANS:
            check(side, *plan)
        check(side, 22, 27, 64, 64, 720, 25, (128, 360, 325))
        check(side, 22, 27, 64, 16_384, 101_000, 25, (1024, 25_000, 20_000))
    audit_record()
    check_truncation()
    tail = prod(rank_test(exponent, bits) for exponent, bits in ((9, 3), (11, 10), (13, 16)))
    print("conditional shuffle tail upper at 15/14", float(tail))
    assert tail < Fraction(1, 1000)
