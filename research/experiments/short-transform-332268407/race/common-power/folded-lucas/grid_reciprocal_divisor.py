"""Read a translated prime template using only short sums and the divisor summatory function."""
from collections import Counter
from math import gcd, isqrt
from random import Random
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_circle_certified import verify
from grid_reciprocal_binary import advance, encode, multiply, power, roots
from grid_reciprocal_template import COUNT, HEIGHT, MIN_W, N, Y, timed
from grid_reciprocal_wide import wheel_bounds
from proth_eta_columns import floor_sum
from rational_roots import convergents


def block_sum(x, a, length):
    """Sum floor(x / j) for a <= j < a+length using three interval corrections."""
    for u, v in convergents(x, a*a):
        if abs(u*a*a-v*x)*length <= a*a:
            break
    assert 1 <= v <= length and u > 0 and x*length**3 <= a**3
    assert abs(u*a*a-v*x)*length <= a*a
    b = v*x//a
    total = floor_sum(length, v, -u, b+2)
    # Affine upper envelope minus each layer sitting above the hyperbola.
    for layer in (b, b+1, b+2):
        linear = layer-a*u
        disc = linear**2 + 4*u*(a*layer-v*x)
        if disc <= 0:
            continue
        radius = isqrt(disc-1)
        start = max(0, (linear-radius+2*u-1)//(2*u))
        end = min(length, (linear+radius)//(2*u)+1)
        if end > start:
            intercept = layer-u*start
            total -= floor_sum(end-start, v, -u, intercept)
            total += floor_sum(end-start, v, -u, intercept-1)
    return total


def tail(x, cutoff):
    """Count ordered positive pairs with both coordinates > cutoff and product <= x."""
    assert x <= cutoff**3
    root = isqrt(x)
    if root <= cutoff:
        return 0
    # Short initial blocks cost less by direct summation.
    start = min(root+1, 6*cutoff)
    half = sum(x//i for i in range(cutoff+1, start))
    while start <= root:
        length = min(start//cutoff, root+1-start)
        half += block_sum(x, start, length)
        start += length
    return 2*half-root**2+cutoff**2


def short_counts(shift, span, width, cutoff):
    """Use a single residue class for all positions at each small index."""
    assert gcd(shift, span) == 1 and shift+span//width > cutoff**2
    counts = [1]*width
    for u in range(2, cutoff+1):
        if gcd(u, span) == 1 and gcd(u, shift) == 1:
            assert u > width
            d = (-span*pow(shift, -1, u)) % u
            if 1 <= d <= width:
                counts[d-1] += 1
    return counts


def check_sums():
    rng = Random(251)
    # All integers in a small interval and exact squares with both neighbors.
    trials = list(range(1, 500))
    for _ in range(32):
        k = rng.randrange(100, 12_000)
        trials.extend((k*k-1, k*k, k*k+1))
    for x in trials:
        cutoff = int(fmpz(x-1).root(3))+1
        limit = isqrt(x)
        reference = 2*sum(x//j for j in range(1, limit+1))-limit**2
        pivot = min(cutoff, limit)
        result = 2*sum(x//j for j in range(1, pivot+1))-pivot**2+tail(x, cutoff)
        assert result == reference
    for _ in range(1024):
        x = rng.randrange(10**12, 10**16)
        cutoff = int(fmpz(x-1).root(3))+1
        a = rng.randrange(cutoff, isqrt(x)+1)
        length = min(a//cutoff, isqrt(x)+1-a)
        assert block_sum(x, a, length) == sum(x//j for j in range(a, a+length))
    print("Summatory and individual block checks", len(trials), 1024)


def block_timings():
    """Time only the partial sums in the outer half of a larger hyperbola."""
    rng = Random(73)
    x = 2**72
    cutoff = 2**24
    starts = rng.sample(range(2**35, 2**36-4096), 64)
    intervals = [(a, a//cutoff) for a in starts]
    grouped, grouped_ms = timed(lambda: [block_sum(x, a, h) for a, h in intervals])
    direct, direct_ms = timed(lambda: [sum(x//j for j in range(a, a+h)) for a, h in intervals])
    assert direct == grouped
    print("Larger blocks, terms, grouped and direct median ms",
          len(intervals), sum(h for _, h in intervals), grouped_ms, direct_ms)


def row_word(prefix, upper):
    """Project the two parts separately without forming per-position prime bits."""
    low = encode(d for d, count in enumerate(prefix, 1) if count % 2)
    high = encode(d for d, count in enumerate(upper, 1) if count % 4 >= 2)
    return low[0] ^ high[0], low[1] ^ high[1]


def control():
    q, width, wheel = 101, 4, 5040
    span = q*wheel
    cutoff = int(fmpz(2*span-1).root(3))+1
    shifts = [1+q*c for c in range(wheel) if gcd(1+q*c, wheel) == 1]
    values = [[shift+span//d for d in range(1, width+1)] for shift in shifts]
    start = process_time()
    words = []
    for shift, row in zip(shifts, values, strict=True):
        prefix = short_counts(shift, span, width, cutoff)
        upper = [tail(n, cutoff)-tail(n-1, cutoff) for n in row]
        words.append(row_word(prefix, upper))
    elapsed = process_time()-start
    start = process_time()
    truth = [[bool(fmpz(n).is_prime()) for n in row] for row in values]
    direct = process_time()-start
    # Independently form the expected marks on these small integers only.
    live = [[int(fmpz(n).divisor_sigma(0)) % 4 >= 2 for n in row] for row in values]
    extras = sum(sum(row) for row in live) - sum(sum(row) for row in truth)
    assert (len(shifts), sum(sum(row) for row in truth), extras) == (1152, 1610, 93)
    for word, marks, actual in zip(words, live, truth, strict=True):
        assert word == encode(i for i, bit in enumerate(marks, 1) if bit)
        assert all(bit or not prime for bit, prime in zip(marks, actual, strict=True))
    print("Positions, prime marks, extras, grouped vs FLINT ms", len(shifts)*width,
          sum(sum(row) for row in truth), extras, elapsed*1000, direct*1000)
    x = 1
    ranks = {}
    for i in range(1, 2*width+1):
        x = advance(x)
        ranks[x] = i
    counts = Counter()
    verified = 0
    for r, s in enumerate(np.random.default_rng(1100).permutation(len(shifts))):
        expected = [i for i, flag in enumerate(live[r]+live[s], 1) if flag]
        counts[len(expected)] += 1
        first = words[r][0] ^ multiply(words[s][0], power(2, width))
        third = words[r][1] ^ multiply(words[s][1], power(2, 3*width))
        assert (first, third) == encode(expected)
        if len(expected) <= 2:
            recovered = sorted(ranks[x] for x in roots(first, third))
            assert recovered == expected
            pair = values[r]+values[s]
            for i in recovered:
                accepted = any(verify(pair[i-1], (q,), a) for a in range(2, 12))
                assert accepted == (truth[r]+truth[s])[i-1]
                verified += accepted
    assert counts[0]+counts[1]+counts[2] == 435 and verified == 665
    print("Mark counts and verified prime positions", sorted(counts.items()), verified)


def bounds():
    two = arb(2)
    _, c_max = wheel_bounds()
    small = 2*COUNT*c_max*(1+two**-492)/((MIN_W-200)*two.log()*Y)
    large = COUNT*c_max*(two**-100 + two**(HEIGHT//2-MIN_W))
    assert small < arb("1.604327085e-8") and large < two**-72
    chance = arb("0.50008258255")-small-large
    assert chance > arb("0.50008256650")
    assert N+25 == 3*110_730_945 and 2*110_730_945 < N
    print("Small and large tails, certified chance lower", small, large, chance)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    ctx.prec = 180
    check_sums()
    block_timings()
    control()
    bounds()
