"""Skip empty rectangles in a shared affine prime screen with a short Euclidean descent."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product, repeat
from math import comb, factorial, gcd, prod
from random import Random
from statistics import median
from time import process_time, process_time_ns

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_depth import mertens
from grid_order_new_theta36_screenyield import N, TWO, prove
from grid_strip_holdout import small_primes
from proth_diffusion_auxtrace import floor_sum


ROWS = 16_384
WIDTH = 9_770
DOMAIN = 1 << 24
CASES = ((40, 3_244_000), (46, 2_821_000), (50, 2_596_000))
YEAR_BITS = 8*320_000_000_000*365*86_400
TEST_BITS = N*(N-1)


def small_values(count, modulus, slope, offset, width):
    """Yield all values below width, with multiplicity, in a modular progression."""
    while True:
        if slope == 0:
            if offset < width:
                yield from repeat(offset, count)
            return
        if 2*slope > modulus:
            offset = (offset + (count-1)*slope) % modulus
            slope = modulus - slope
        wraps, last = divmod(offset + (count-1)*slope, modulus)
        if slope < width:
            # Every run after the first emits at least one value.
            for k in range(wraps+1):
                first = (offset-k*modulus) % slope if k else offset
                stop = min(width, last+1) if k == wraps else width
                yield from range(first, stop, slope)
            return
        if offset < width:
            yield offset
        if not wraps:
            return
        # Each later rising run attains its minimum at the first term after a wrap.
        count = wraps
        offset = (offset - modulus) % slope
        slope, modulus = (-modulus) % slope, slope


def bounds():
    a = 1 / (N*TWO.log())
    mu = WIDTH*a
    upper = mu*(1 + TWO**-52)
    hit = mu*(1 - TWO**-26) - 12*mu**2
    assert DOMAIN < 25_878_772_920 and DOMAIN == 2**24
    assert 6*TWO**(49-143) + 2*TWO**(44+49-160) < TWO**-59
    assert (1+TWO**-59)*(1+TWO**-492) < 1+TWO**-58
    assert (1+TWO**-24)*(1+TWO**-58)**2 < 1+TWO**-23
    assert (1-TWO**-59)*N/(N+2) > 1-TWO**-26
    assert 2*mertens(28)[1] < 72
    # Sum the relative CRT rounding allowance over intersections of total mass < exp(10).
    assert 2*mertens(50)[1].log() < 10
    assert arb(10).exp() < TWO**15
    error = arb(10)**256/factorial(256) + 3*TWO**(50*256+49+15-221_243_946)
    assert error < TWO**-820
    mixed = mu**2 * (1+TWO**-23) * (1 + arb(18)/WIDTH**2)
    variance = (upper+24*mu**2)/DOMAIN + mixed - hit**2
    success = 1 - (1-hit)**ROWS - comb(ROWS, 2)*variance
    print("Raw count, mean per row, variance cap, probability before trimming",
          ROWS*WIDTH, mu.str(12), variance.str(12), success.str(15))
    for bits, cap in CASES:
        wheel_low, wheel_high = mertens(bits)
        density = 1/wheel_low
        mean = ROWS*WIDTH*density + TWO**-700
        var = mean*(1+arb(ROWS-1)/DOMAIN) + 18*ROWS**2*density**2 + TWO**-700
        loss = var/(4*cap*(cap-mean))
        final = success-loss-TWO**-41
        assert mean < cap and final > arb("0.5")
        writes = arb(cap)*TEST_BITS/YEAR_BITS
        print("Depth, cap, mean upper, variance upper, trim loss upper, success lower, dense years",
              bits, cap, mean.str(14), var.str(13), loss.str(12), final.str(16), writes.str(12))
        mean_low = ROWS*WIDTH/wheel_high - TWO**-700
        check_budget(upper, mean_low, var, cap)
        affected(bits)


def check_budget(row_mean, mean_low, variance, cap):
    """Bound the chance of a hit in a uniform prefix of one grid's survivors."""
    exceptional = TWO**-41
    expected_primes = ROWS*row_mean
    any_prime = 1-(1-row_mean)**ROWS
    deviation = variance.sqrt()
    tests = YEAR_BITS//TEST_BITS

    def chance(primes):
        # Solve mean_low*p <= tests*primes + deviation*sqrt(p).
        root = (deviation + (variance + 4*mean_low*tests*primes).sqrt())/(2*mean_low)
        return root**2

    fresh = chance(expected_primes) + exceptional
    # Brun–Titchmarsh over the uniform start at every fixed row and column.
    fixed = chance(2*ROWS*WIDTH*(1+TWO**-492)/(221_243_946*TWO.log()))
    assert tests == 731 and fresh < arb("0.00020688") and fixed < arb("0.00060717")
    print("One-year tests, probability upper for fresh q and fixed eligible q",
          tests, fresh.str(13), fixed.str(13))

    target = arb(1)/2 - exceptional
    singleton = 2*target - expected_primes
    assert singleton > 0 and any_prime > target
    required = mean_low - (mean_low*(any_prime-target) + deviation/2)/singleton
    minimum = int(required.ceil().unique_fmpz())
    assert 0 < minimum <= cap
    print("Necessary cap, sufficient cap, dense write years at necessary cap",
          minimum, cap, (arb(minimum)*TEST_BITS/YEAR_BITS).str(13))


def exact_prefix():
    """Count every uniform subset on small unwrapped grids, retaining repeated rows."""
    grids = Counter()
    for z, v in product(range(147), range(1, 6)):
        rows = []
        for t in range(4):
            values = [1+7*(147+z+t*v+j) for j in range(3)]
            rows.append(tuple(bool(fmpz(n).is_prime()) for n in values if gcd(n, 6) == 1))
        for first, second in product(rows, repeat=2):
            grids[first+second] += 1
    total = grids.total()
    mean = Fraction(sum(len(row)*count for row, count in grids.items()), total)
    assert total == 11_760 and mean == 2 and () in grids
    hits = []
    for cap in range(5):
        hit = Fraction()
        for labels, count in grids.items():
            size, primes = len(labels), sum(labels)
            kept = min(cap, size)
            successes = sum(any(sample) for sample in combinations(labels, kept))
            chance = Fraction(successes, comb(size, kept))
            assert size*chance <= cap*primes
            if primes == 1:
                assert 1-chance >= 1-cap/mean-max(mean-size, 0)/mean
            hit += count*chance
        hits.append(hit/total)
    assert hits[2] < Fraction(1, 2) < hits[3]
    print("Exact grids and hit probabilities for caps 0 through 4", total, hits)


def affected(bits):
    """Partial summation of the probability bound across all trial primes."""
    cutoff, area, end = TWO**28, arb(DOMAIN*WIDTH), TWO**bits
    error = arb("0.05") / cutoff.log()**2
    boundary = 2*cutoff/cutoff.log()
    primes = end.li() - cutoff.li()
    trials = primes - error*(primes+boundary)
    expected = area.li() - cutoff.li() + area*(end.log()/area.log()).log()
    upper = expected + error*(expected+boundary)
    rate = upper/trials + TWO**-700
    emitted = area*(mertens(bits)[1]/mertens(28)[0]).log()/trials + TWO**-700
    print("Depth, expected affected fraction upper above 2^28, per-row update reduction",
          bits, rate.str(11), (1/rate).str(11))
    print("Expected values per prime upper, speed factor in position count",
          emitted.str(11), (ROWS/emitted).str(11))


def exhaustive():
    cases = 0
    for modulus in range(1, 26):
        for count in range(1, 30):
            for slope in range(modulus):
                for offset in range(modulus):
                    values = sorted((offset+t*slope) % modulus for t in range(count))
                    for limit in (values[0], values[0]+1, modulus//2, modulus):
                        found = small_values(count, modulus, slope, offset, limit)
                        assert sorted(found) == [v for v in values if v < limit]
                    cases += 1
    print("Progressions checked at four cutoffs", cases)


def row_lookup(indices):
    rows = defaultdict(list)
    for row, t in enumerate(indices):
        rows[int(t)].append(row)
    return rows


def sparse_hits(p, slope, offset, domain, width, rows):
    """Convert reported residues to sampled rows, including duplicate indices."""
    if slope == 0 and offset >= width:
        return
    if slope == 0 or p <= max(domain, width):
        for t, positions in rows.items():
            first = (offset+t*slope) % p
            if first < width:
                for row in positions:
                    yield row, first
        return
    inverse = None
    for first in small_values(domain, p, slope, offset, width):
        if inverse is None:
            inverse = pow(slope, -1, p)
        t = (first-offset)*inverse % p
        assert t < domain
        for row in rows.get(t, ()):
            yield row, first


def reduced():
    """Exercise the sample, trim and proof on small prime grids."""
    rng = Random(17_704)
    q = (1 << 61)-1
    n0 = 1 << 180
    d = (n0+q-1)//q
    assert fmpz(q).is_prime() and 3*n0 < q**3
    primes = list(small_primes(3001))
    wheel = prod(primes)
    rows, width, domain = 16, 32, 64
    positions = survivors = primes_seen = trimmed = tests = proofs = 0
    for _ in range(128):
        z, v = rng.randrange(d), rng.randint(1, d >> 48)
        indices = [rng.randrange(domain) for _ in range(rows)]
        lookup = row_lookup(indices)
        live = [bytearray([1])*width for t in indices]
        for p in primes:
            offset = (-pow(q, -1, p)-d-z) % p
            slope = -v % p
            for row, first in sparse_hits(p, slope, offset, domain, width, lookup):
                live[row][first::p] = bytes(1+(width-1-first)//p)
        keep = []
        for t, flags in zip(indices, live):
            for j, accepted in enumerate(flags):
                n = 1 + q*(d+z+t*v+j)
                assert accepted == (gcd(n, wheel) == 1)
                positions += 1
                if accepted:
                    keep.append(n)
                    primes_seen += int(fmpz(n).is_prime())
        survivors += len(keep)
        cap = 36
        trimmed += len(keep) > cap
        for n in rng.sample(keep, min(cap, len(keep))):
            tests += 1
            prime = bool(fmpz(n).is_prime())
            passed = pow(2, (n-1)//2, n) == pow(-1, (n*n-1)//8, n)
            assert passed or not prime
            if passed:
                base = rng.randrange(1, n)
                proved = prove(n, [q], 0, base)
                assert proved == (prime and pow(base, (n-1)//q, n) != 1)
                proofs += proved
                break
    print("Reduced positions, survivors, primes, trimmed grids, Euler tests, proofs",
          positions, survivors, primes_seen, trimmed, tests, proofs)


def scan(records, high, low, lookup, mode):
    """Split each index in half to keep products below 2^64."""
    strikes = []
    for p, slope, offset in records:
        if mode == "sparse":
            values = sparse_hits(p, slope, offset, DOMAIN, WIDTH, lookup)
            strikes.extend((p, i, j) for i, j in values)
            continue
        if mode == "skip" and next(small_values(DOMAIN, p, slope, offset, WIDTH), None) is None:
            continue
        first = (((high*slope % p) << 12) + low*slope + offset) % p
        strikes.extend((p, int(i), int(first[i])) for i in np.flatnonzero(first < WIDTH))
    return sorted(strikes)


def benchmark():
    rng = Random(97_702)
    q = (1 << 61)-1
    d = ((1 << 180)+q-1)//q
    z, v = rng.randrange(d), rng.randint(1, d >> 48)
    indices = np.array([rng.randrange(DOMAIN) for _ in range(ROWS)], dtype=np.uint64)
    high, low = indices >> 12, indices & 4095
    lookup = row_lookup(indices)
    for bits in (40, 46, 50, 38):
        pool = set()
        while len(pool) < (4096 if bits == 38 else 1024):
            p = rng.randrange(1 << (bits-1), 1 << bits) | 1
            if fmpz(p).is_prime():
                pool.add(p)
        records = [(p, -v % p, (-pow(q, -1, p)-d-z) % p) for p in sorted(pool)]
        occupied = emitted = 0
        for p, slope, offset in records:
            hits = (floor_sum(DOMAIN, p, slope, offset)
                    - floor_sum(DOMAIN, p, slope, offset-WIDTH))
            if slope == 0:
                assert hits == DOMAIN * int(offset < WIDTH)
                occupied += hits > 0
                emitted += hits
                continue
            values = list(small_values(DOMAIN, p, slope, offset, WIDTH))
            assert len(values) == hits
            assert all((value-offset)*pow(slope, -1, p) % p < DOMAIN for value in values)
            emitted += hits
            occupied += hits > 0
        durations = {"direct": [], "skip": [], "sparse": []}
        modes = list(durations)
        for i in range(3):
            for mode in modes[i:]+modes[:i]:
                start = process_time_ns()
                strikes = scan(records, high, low, lookup, mode)
                durations[mode].append((process_time_ns()-start)/1e6)
                if mode == "direct":
                    reference = strikes
                else:
                    assert strikes == reference
        direct, filtered, sparse = [median(times) for times in durations.values()]
        print("Depth, affected, emitted, selected, direct ms, filtered ms, sparse ms, speed",
              bits, occupied, emitted, len(strikes), round(direct, 4), round(filtered, 4),
              round(sparse, 4), round(direct/sparse, 2))
        # Force a strike at each row and column endpoint, plus two interior rows.
        forced = []
        for i, j in ((0, 0), (0, WIDTH-1), (ROWS-1, 0), (ROWS-1, WIDTH-1),
                     (345, 1), (4179, WIDTH//2)):
            p, slope, _ = records[len(forced)]
            forced.append((p, slope, (j-int(indices[i])*slope) % p))
        hits = scan(forced, high, low, lookup, "sparse")
        assert hits == scan(forced, high, low, lookup, "direct")
        assert len({p for p, i, j in hits}) == len(forced)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    bounds()
    exact_prefix()
    exhaustive()
    reduced()
    benchmark()
    print("CPU seconds", round(process_time()-start, 3))
