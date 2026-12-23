"""Bounds on equality and adaptive reflection of the actual late GFN lookup keys."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import combinations, product
from math import comb, prod
from random import Random

from flint import fmpz
from gmpy2 import powmod

from gfn_discovery_grid_reference import RADIX, START, STEP, WIDTH, _grid, keys
from gfn_discovery_parity_grid import N, SIZE, VARIABLE
from gfn_family_column_price import EARLY, MARGIN, SCREEN_SECONDS, WINDOWS, YEAR

DRAWS = 1 << 20
SEED = 20261223971
FIRST = EARLY << 22
STOP = WINDOWS << 22
TOTAL = 2*SIZE
YEARS = D("93490.705158")


def sample(seed, stop, prefix):
    # Sampling the divisor progression alone does not test a candidate.
    rng = Random(seed)
    counts = [0, 0, 0]
    digest = sha256()
    for _ in range(DRAWS):
        k = rng.randrange(FIRST, stop)
        q = STEP*k+1
        passed = powmod(2, k*N, q) == 1
        code = 0
        if passed:
            code = int(k < prefix) if fmpz(q).is_prime() else 2
        counts[code] += 1
        digest.update(k.to_bytes(8, "little")+bytes([code]))
    print("Other, prefix prime, composite pass, digest", counts, digest.hexdigest())
    return counts[1:]


def limits(primes, composites, stop):
    def tail(observed, mean):
        if not observed:
            return D(mean)
        return D(mean-observed)+observed*(D(observed)/mean).ln()

    low = primes
    while low > 0 and tail(primes, low) < 27:
        low -= 1
    high = composites
    while tail(composites, high) < 27:
        high += 1
    assert low and tail(primes, low+1) < 27 <= tail(primes, low)
    assert tail(composites, high-1) < 27 <= tail(composites, high)
    population = stop-FIRST
    prime_floor = (population*low+DRAWS-1)//DRAWS
    composite_cap = population*high//DRAWS
    print("Mean bounds, counts, risk", low, high, prime_floor, composite_cap, 2*D(-27).exp())
    return prime_floor, composite_cap


def capacity(columns, rows):
    """Bound the multiplicity of any fixed rational product on two different keys."""
    ds = {r.d for r in rows}
    assert len(ds) == 61 and max(ds) < min(VARIABLE)
    assert all(fmpz(p).is_prime() for p in VARIABLE)
    assert len(set(VARIABLE)) == len(VARIABLE)
    assert len({x for x, _ in columns}) == len({r.key for r in rows}) == SIZE
    assert all(x == prod(VARIABLE[j] for j in triple) for x, triple in columns)
    assert all(r.key == r.d*prod(VARIABLE[j] for j in r.pair) for r in rows)
    # A pair of triples partitions six fields, a pair of rows partitions
    # four fields with prescribed multiplier product. Treat repeats as labelled.
    factors = Counter(a*b for a, b in product(ds, repeat=2))
    within = max(comb(6, 3)//2, comb(4, 2)*max(factors.values())//2)
    # y/x with zero canceled fields is unique. With one canceled field,
    # the remaining y field and the remaining two x fields are specified.
    # With two canceled fields the rational key is d divided by one field.
    by_pair = defaultdict(list)
    for _, group in columns:
        for i in group:
            by_pair[tuple(j for j in group if j != i)].append(i)
    column_fields = set(i for _, triple in columns for i in triple)
    both = Counter((r.d, i) for r in rows for i in by_pair[r.pair])
    maximum = max(within, len(column_fields), max(both.values()))
    print("Ordered multiplier factorizations, within, one shared, two shared, cap",
          max(factors.values()), within, len(column_fields), both.most_common(2), maximum)
    # Independent count for all rational products with two cancellations.
    divisors = {(r.d, r.pair) for r in rows}
    matched = Counter()
    for _, triple in columns:
        for u, v in combinations(triple, 2):
            third = sum(triple)-u-v
            for d in ds:
                if (d, (u, v)) in divisors:
                    matched[d, third] += 1
    assert matched == both
    return maximum


def loss_counts(values, q, power):
    """Direct and additional fixed-pivot losses for one prime."""
    transformed = {pow(v, power, q) for v in values}
    direct = len(values)-len(transformed)
    reflected = {min(z, pow(z, -1, q)) for z in transformed}
    paired = len(transformed)-len(reflected)
    return direct, paired


def panels(columns, rows, cube):
    for bits in (41, *range(71, 84)):
        low = 1 << (bits-23)
        multiplier = 1 if bits == 41 else 5
        if bits == 41:
            assert low == START
        passing = 0
        counts = Counter()
        for k in range(low, low+WIDTH):
            q = STEP*k+1
            if not fmpz(q).is_prime():
                continue
            assert low >= FIRST or multiplier == 1
            assert k < STOP and q.bit_length() == bits
            # Remove the common cube and Montgomery scale from the physical
            # keys and compare against independent powers of each input.
            constants = keys(k, multiplier)
            unscale = pow(RADIX*pow(cube, N, q), -1, q)
            values = [v*unscale % q for v in constants]
            powers = [pow(v, N, q) for v in VARIABLE]
            left = [pow(prod(powers[i] for i in group), -1, q) for _, group in columns]
            right = [-pow(multiplier*r.key, N, q) % q for r in rows]
            assert values == left+right
            for power in (2, 6):
                direct, fixed = loss_counts(values, q, power)
                # Compute the orbit labels from the original rational bases.
                labels = [pow(x, -power*N, q) for x, _ in columns]
                labels.extend(pow(multiplier*r.key, power*N, q) for r in rows)
                assert len(set(labels)) == TOTAL-direct
                assert len({(v+pow(v, -1, q)) % q for v in labels}) == TOTAL-direct-fixed
                counts[power, "direct"] += direct
                counts[power, "fixed"] += fixed
            passing += 1
            if passing == 8:
                break
        assert passing == 8
        print("Panel, direct and additional inversion by power", bits, list(counts.values()))


def ceiling(column_bits, row_bits, maximum, power, prime_floor, composite_cap, windows):
    # Bounds on numerator and denominator bits for distinct pairs of keys.
    axis_pairs = comb(SIZE, 2)
    mixed_pairs = SIZE**2
    group = [(axis_pairs, 0, 2*column_bits), (mixed_pairs, row_bits, column_bits),
             (axis_pairs, 2*row_bits, 0)]
    assert sum(n for n, _, _ in group) == comb(TOTAL, 2)
    def count(bits):
        return bits*power*N//70

    direct = axis_pairs*(count(column_bits)+count(row_bits))+mixed_pairs*count(column_bits+row_bits)
    fixed = sum(n*count(max(a, b)) for n, a, b in group)
    different = 0
    for i, (n, a, b) in enumerate(group):
        different += comb(n, 2)*count(a+b)
        for m, u, v in group[:i]:
            different += m*n*count(max(a+v, u+b))
    # For f disjoint pairs merged by H, at least f(f-M)/2 pair-of-pair
    # coincidences involve distinct rational products. Average over primes.
    mean = (maximum+(D(maximum**2)+8*D(different)/prime_floor).sqrt())/2
    print("Power, prime bounds direct, fixed extra, adaptive pairs, mean extra",
          power, direct, fixed, different, round(mean, 9))
    annual = D(windows-EARLY)*SCREEN_SECONDS*MARGIN**2/YEAR
    for method, extra in [("direct", D(0)), ("fixed", D(fixed)/prime_floor), ("adaptive", mean)]:
        fraction = (D(direct)/prime_floor+extra)/TOTAL
        all_passes = (fraction*prime_floor+composite_cap)/(prime_floor+composite_cap)
        saved = all_passes*annual
        print(method, "prime fraction, total fraction, conditional years, campaign %",
              *(f"{v:.12f}" for v in (fraction, all_passes, saved, 100*saved/YEARS)))


def main(menu):
    assert FIRST*STEP == 1 << 70 and STOP*STEP < 1 << 83
    assert STEP == 2*N == 1 << 22 and TOTAL == 5350
    with localcontext() as ctx:
        ctx.prec = 60
        price = D(WINDOWS-EARLY)*SCREEN_SECONDS*MARGIN**2/YEAR
        for full, mask in [(487535, 219390), (420285, 203045), (6, 1), (1, 0)]:
            saved = price*(full-mask)/full
            print("Rate inputs, years, campaign %", full, mask, round(saved, 9),
                  round(100*saved/YEARS, 10))
        stop, prefix = (1 << 61, 5 << 58) if menu else (STOP, STOP)
        limits_pair = limits(*sample(SEED+int(menu), stop, prefix), stop)
        with redirect_stdout(None):
            columns, rows, cube = _grid()
        maximum = capacity(columns, rows)
        cb = max(x for x, _ in columns).bit_length()
        rb = max(r.key for r in rows).bit_length()
        print("Column and row bits", cb, rb)
        for power in (2, 6):
            ceiling(cb, rb, maximum, power, *limits_pair, stop >> 22)
        if not menu:
            panels(columns, rows, cube)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--menu", action="store_true", help="use a common bound for every supported cutoff")
    main(cli.parse_args().menu)
