"""Exact small checks and interval bounds for hybrid readout of square states."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
import json
from math import gcd
import sys
from time import perf_counter

from flint import arb, ctx, fmpz

from square_state import HERE, RANKING


def log2(x):
    return x.log() / arb(2).log()


def cost(p, k, adaptive):
    alpha = arb(k) / p
    if not adaptive:
        return alpha * log2(arb(3))
    assert 3*k < 2*p
    return alpha - alpha * log2(alpha) - (1-alpha)*log2(1-alpha)


def budget():
    lead = json.loads(RANKING.read_bytes())["leaders"][0]
    p, b = lead["p"], lead["bits"]
    assert (p, b) == (337223773, 84)
    r = p//b
    eta = arb(r) * arb(2)**-b
    rows = []
    for adaptive in (True, False):
        widths = [200, 1000, 10**6, 10**7, 25*10**6]
        if not adaptive:
            widths.extend([10**8, 150*10**6])
        for k in widths:
            c = cost(p, k, adaptive)
            min_log = max(b, (p-1)//k)
            power = 1-c
            assert power > 0
            s = power if min_log == b else min(power, log2(arb(r*b)/min_log)/b)
            assert s > 0
            # d is a subset product of exact prime powers. Discard the empty subset.
            log_mass = log2((r * arb(2)**(-b*s)).expm1())
            upper = 1+c-log2(1-eta) - (power-s)*min_log + log_mass
            assert upper < 0
            rows.append(dict(adaptive=adaptive, qubits=k, min_log2_d=min_log,
                             log2_gap_ceiling=int(upper.ceil().unique_fmpz()),
                             billion_log2_ceiling=min(0, int((upper+log2(arb(10**9))).ceil().unique_fmpz()))))
    return dict(p=p, trial_bits=b, max_factors=r, bounds=rows)


def min_leaves(group, free_bits, k):
    """Minimum classical outcomes after measuring all but k bits of a known fiber."""
    @lru_cache(None)
    def solve(xs, free):
        if len(xs) <= 1 or free.bit_count() <= k:
            return 1
        if len(xs) == 2:
            return 1 if (xs[0]^xs[1]).bit_count() <= k else 2
        best = len(xs)
        bits = free
        while bits:
            bit = bits & -bits
            bits -= bit
            a = tuple(x for x in xs if x & bit)
            b = tuple(x for x in xs if not x & bit)
            leaves = sum(solve(part, free^bit) for part in (a, b) if part)
            best = min(leaves, best)
            if best == 1:
                break
        return best
    return solve(tuple(group), free_bits)


def check_windows(p, n, e, delta, x, y):
    d = n//e
    length = d.bit_length()
    assert 1 < d < n and gcd(e, d) == 1 and (2*x-delta) % d == 0
    low = (1 << (p-length))-1
    assert low < e
    weight = (x^y).bit_count()
    total = 0
    for shift in range(p):
        a, b = (x << shift) % n, (y << shift) % n
        assert (a-b) % e == 0
        upper_bits = (a^b) & ~low
        assert upper_bits and (a^b).bit_count() == weight
        total += upper_bits.bit_count()
        bottom = (a & low) - (b & low)
        assert -low <= bottom <= low
        assert (low-bottom)//e + (low+bottom)//e + 1 <= 2
    assert total == length*weight
    return p


def check_size(p, stats):
    n = (1 << p)-1
    mask = (1 << (p-1))-1
    groups = defaultdict(list)
    for x in range(1, n//2+1):
        if gcd(x, n) == 1:
            groups[x*x % n].append(x)
    size = sum(map(len, groups.values()))
    fibers = [xs for xs in groups.values() if len(xs)>1]
    assert size*2 == int(fmpz(n).euler_phi())
    # Add both orientations for the full-unit counting argument.
    collisions = defaultdict(set)
    for xs in fibers:
        for x, y in permutations(xs, 2):
            e = gcd(x-y, n)
            d = n//e
            delta = (x-y) % n
            stats["rotations"] += check_windows(p, n, e, delta, x, y)
            collisions[d, delta].add(x)
            collisions[d, n-delta].add(n-x)
    totient = {d: int(fmpz(d).euler_phi()) for d, _ in collisions}
    for (d, delta), xs in collisions.items():
        assert len(xs)*totient[d] <= 2*size
        assert all((2*x-delta) % d == 0 for x in xs)
    stats["differences"] += len(collisions)

    # For each square the exact gap is (number of inputs - number of leaves)/size.
    gaps = []
    for k in range(p):
        loss = sum(len(xs)-min_leaves(xs, mask, k) for xs in fibers)
        if k == 0:
            assert loss == 0
        if k == p-1:
            assert loss == size-len(groups)
        gaps.append(str(Fraction(loss, size)))
        if not fibers:
            continue
        covered = 0
        possible = defaultdict(set)
        for xs in fibers:
            for x in xs:
                for y in xs:
                    if x == y or (x^y).bit_count() > k:
                        continue
                    d = n//gcd(x-y, n)
                    possible[d].update(((x-y) % n, (y-x) % n))
                    covered += 1
        assert loss <= covered
        assert Fraction(covered, size) <= sum(Fraction(len(ds), totient[d])
                                               for d, ds in possible.items())
        if 0 < 3*k < 2*p:
            for d, ds in possible.items():
                assert k*d.bit_length() >= p
                # Raise the entropy bound to p to check it with integers.
                denom = (p-k)**(p-k) * k**k
                length = d.bit_length()
                assert len(ds)**p * denom**length <= (1 << p) * ((1 << k)*p**p)**length
                stats["weighted_checks"] += 1
    stats["squares"] += len(groups)
    stats["adaptive_sizes"] += len(gaps)
    return dict(p=p, folded_inputs=size, distinct_squares=len(groups), optimal_gaps=gaps)


def fixed_check(adaptive):
    """Every mask at 2047, using the CRT partner instead of a table of squares."""
    n = 2047
    h = 622
    assert h*h % n == 1 and 1 < h < n-1
    pairs = []
    for x in range(1, 1024):
        if gcd(x, n) != 1:
            continue
        y = x*h % n
        y = min(y, n-y)
        if x < y:
            pairs.append(x^y)
    assert len(pairs) == adaptive["distinct_squares"] == 484
    best = [0]*11
    for mask in range(1024):
        k = mask.bit_count()
        matched = sum((diff & ~mask) == 0 for diff in pairs)
        best[k] = max(best[k], matched)
        # For a fixed mask no more than 2*3^floor(k*length/p) differences per d.
        values = {0}
        for bit in range(10):
            if mask & (1 << bit):
                values = {(v + j*(1 << bit)) % n for v in values for j in (-1, 0, 1)}
        for e in (23, 89):
            d = n//e
            count = sum(v != 0 and v % e == 0 for v in values)
            assert count <= 2*3**(k*d.bit_length()//11)
    for k, gap in enumerate(adaptive["optimal_gaps"]):
        assert sum(diff.bit_count() <= k for diff in pairs) == Fraction(gap)*968 >= best[k]
    return dict(masks=1024, best_fixed_gaps=[str(Fraction(v, 968)) for v in best])


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record only for the initial run")
    ctx.prec = 192
    start = perf_counter()
    stats = defaultdict(int)
    controls = [check_size(p, stats) for p in range(3, 13)]
    result = dict(stats=dict(stats), controls=controls, fixed_2047=fixed_check(controls[-2]),
                  benchmark=budget())
    elapsed = perf_counter() - start
    file = HERE/"partial_readout.json"
    if sys.argv[1:]:
        with file.open("x") as stream:
            json.dump(dict(result=result, seconds=elapsed), stream, indent=2)
            stream.write("\n")
    assert json.loads(file.read_bytes())["result"] == result
    print(dict(stats), "seconds", round(elapsed, 4))
    print(controls[-2])
    print(result["benchmark"])


if __name__ == "__main__":
    main()
