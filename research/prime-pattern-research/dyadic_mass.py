"""Dyadic valuation separation and exact weighted extraction on small products."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, isqrt, prod

from bank_prefix import supply
from binary_rank import timed
from binomial_bounds import UPPER
from conic_divisor import ceiling_ratio, valuation
from cubic_sign_price import PROOF
from dyadic import N_BITS
from eta import BOUND
from inert_cube import POPULATION, inert_pool
from ordinary_screen import triangular_series
from primitive import divisors
from probe import YEAR
from signed_root import factors, run_controls
from structure import primes_through


PRECISION = 22_000
GROUP = 8192
CAPACITY = 20


def residue(numerator, denominator, bits):
    """Divide after cancelling the denominator's exact power of two."""
    shift = valuation(denominator)
    assert denominator > 0 and numerator % (1 << shift) == 0
    modulus = 1 << bits
    return ((numerator >> shift)*pow(denominator >> shift, -1, modulus)) % modulus


def local_check():
    stats = Counter()
    examples = {}
    for value in range(3, 4096, 2):
        parts = factors(value)
        sigma = sum(divisors(value))
        actual = valuation(sigma)
        expected = sum(valuation(p+1)+valuation(e+1)-1 for p, e in parts if e % 2)
        assert actual == expected
        total = sum(e*valuation(p+1) for p, e in parts)
        assert actual <= total
        stats["local"] += 1
        if len(parts) == 1 and parts[0][1] == 1:
            continue
        if actual >= valuation(value+1) >= 3:
            examples.setdefault("high valuation alone", (value, parts, sigma))
            stats["high valuation alone"] += 1
        if actual < total and any(e > 1 for p, e in parts):
            examples.setdefault("strict at a repeat", (value, parts, actual, total))
    print("valuation grid", dict(stats), examples)


def reduction(n, k, p):
    """Check the neighboring multiple argument on a proper prime factor."""
    a = valuation(p+1)
    b = (p+1) >> a
    assert b >= 3 and k < p and (k << n) % p == 1
    bits = 6
    j, d = divmod(n, a)
    if d < a-bits:
        left, right = k << d, b**j
    else:
        j += 1
        left, right = k, (b**j) << (a-d)
        assert a-d <= bits
    assert left < p <= right and (left-right) % p == 0
    assert b**(n+a) >= 1 << max(0, a*(a-bits))


def short_grid():
    small = primes_through(64)
    counts = Counter()
    least = {}
    for n in range(7, 17):
        for k in range(3, 65, 3):
            if k % 9 == 0:
                continue
            value = (k << n)-1
            if any(value % p == 0 for p in small):
                continue
            parts = factors(value)
            sigma = sum(divisors(value))
            if len(parts) == 1 and parts[0][1] == 1:
                assert sigma == value+1
                counts["prime"] += 1
                continue
            counts["composite"] += 1
            for p, e in parts:
                reduction(n, k, p)
                counts["local factors"] += 1
            gap = valuation(value+1)-valuation(sigma)
            least[n] = min(least.get(n, (n+10, value)), (gap, value))
            counts["nonpositive gap"] += gap <= 0
    print("TF64 n=7..16", dict(counts), "minimum gaps (including v2(k))", least)


def bound():
    # Use all prime factors with multiplicity. Their (p+1) product is < 2^(n+29).
    assert 17*((N_BITS+28)//28) < BOUND
    assert 3**12 > 2**19
    beta = PRECISION+29
    count = 12*beta//19
    upper = beta+28*count+isqrt(N_BITS*count*beta)+1
    assert upper < N_BITS-PRECISION
    print("contradiction: beta cap, count cap, W ceiling, required W", beta, count, upper,
          N_BITS-PRECISION)


def all_divisors(blocks):
    """Generate actual divisors of the product from pairwise coprime components."""
    assert all(gcd(x, y) == 1 for x, y in combinations(blocks, 2))
    return [prod(t) for t in product(*(divisors(x) for x in blocks))]


def joint(blocks, ds, weights, bits):
    denominator = sum(ds)
    numerator = sum(d*sum(w*(x+1) for w, x in zip(weights, blocks) if gcd(x, d) == 1)
                    for d in ds)
    shift = valuation(denominator)
    ring = 1 << (shift+bits)
    result = residue(numerator % ring, denominator % ring, bits)
    assert result == residue(numerator, denominator, bits)
    return result, shift


def first_group(ask, count, size):
    """Ask for packed counts and then the support in the first nonempty group."""
    if count == 0:
        return None
    width = size.bit_length()
    groups = ceiling_ratio(count, size)
    packed = ask([1 << (width*(i//size)) for i in range(count)], width*groups)
    if not packed:
        return None
    start = (valuation(packed)//width)*size
    end = min(count, start+size)
    bits = ask([1 << (i-start) if start <= i < end else 0 for i in range(count)], size)
    assert bits and bits.bit_count() == (packed >> (width*(start//size))) % (1 << width)
    return start+valuation(bits)


def subset_grid():
    blocks = list(inert_pool())
    sigmas = [sum(divisors(x)) for x in blocks]
    hits = {i for i, x in enumerate(blocks) if factors(x) == [(x, 1)]}
    assert all(valuation(x+1)-valuation(s) >= 6 for i, (x, s) in enumerate(zip(blocks, sigmas))
               if i not in hits)
    stats = Counter()
    for mask in range(1 << len(blocks)):
        indices = [i for i in range(len(blocks)) if mask >> i & 1]
        positions = [blocks[i] for i in indices]
        ds = all_divisors(positions)
        assert sum(ds) == prod(sigmas[i] for i in indices)
        weights = [2*i+1 for i in indices]
        result, shift = joint(positions, ds, weights, 6)
        local = sum(w*residue(blocks[i]+1, sigmas[i], 6) for i, w in zip(indices, weights))
        expected = sum(w for i, w in zip(indices, weights) if i in hits)
        assert result == local % 64 == expected % 64
        stats["subsets"] += 1
        stats["divisors"] += len(ds)
        stats["denominator zero mod 64"] += shift >= 6
        stats["maximum shift"] = max(stats["maximum shift"], shift)

        def ask(ws, bits):
            stats["queries"] += 1
            return joint(positions, ds, ws, bits)[0]

        answer = first_group(ask, len(indices), 3)
        assert answer == next((j for j, i in enumerate(indices) if i in hits), None)
    print("product controls", dict(stats))


def comparisons():
    times = Counter()
    with timed(times, "pool"):
        cases = inert_pool()
        blocks = list(cases)
    with timed(times, "extra"):
        trial = primes_through(997)
    run_controls(cases, "uniform", lambda x, c: True, times["pool"])
    run_controls(cases, "TF997", lambda x, c: all(x == p or x % p for p in trial),
                 times["pool"]+times["extra"])
    run_controls(cases, "individual", lambda x, c: valuation(sum(divisors(x))) >= valuation(x+1),
                 times["pool"])
    for mode in ("divisors of M", "four squares"):
        with timed(times, mode):
            if mode == "divisors of M":
                ds = all_divisors(blocks)

                def ask(ws, bits):
                    return joint(blocks, ds, ws, bits)[0]
            else:
                prefix = triangular_series(max(blocks)//8)

                def ask(ws, bits):
                    return sum(w*residue(x+1, 8*int(prefix[x//8]), bits)
                               for w, x in zip(ws, blocks)) % (1 << bits)
            index = first_group(ask, len(blocks), 3)
            assert index == 0
        run_controls(cases, mode, lambda x, c: x == blocks[index], times["pool"]+times[mode])


def costs():
    size = POPULATION
    groups = ceiling_ratio(size, GROUP)
    first_bits = groups*GROUP.bit_length()
    assert max(first_bits, GROUP) <= PRECISION
    moment_bits = size.bit_length()*sum(range(1, CAPACITY+2))
    assert first_bits+moment_bits <= PRECISION
    print("count groups, first bits, second bits, moment bits", groups, first_bits, GROUP, moment_bits)
    print("one-pass blocks, product bytes lower and upper",
          ceiling_ratio(size, PRECISION), size*N_BITS//8, ceiling_ratio(size*(N_BITS+28), 8))
    tail = comb(size, CAPACITY)*UPPER**CAPACITY/(CAPACITY+1)
    print("supply, >20 upper, denominator bits min with a prime",
          float(supply(size)), float(tail), N_BITS+3*(size-1)+first_bits)
    for ratio in (1, 2, 3):
        room = (YEAR-76)*86400-2*ratio*PROOF-size*Fraction(1, 1000)
        print("ratio, seconds total, equal days/query, linear s/input including second group",
              ratio, float(room), float(room/(2*86400)), float(room/(size+GROUP)))


if __name__ == "__main__":
    local_check()
    short_grid()
    bound()
    subset_grid()
    comparisons()
    costs()

