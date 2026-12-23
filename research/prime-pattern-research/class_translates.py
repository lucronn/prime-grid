"""Exact small square dependencies and finite translate bounds."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod

from binary_rank import timed
from dyadic import N_BITS, prove
from dyadic_check import replay
from eta import SUPPLY
from overlap_check import factor
from smooth import row_rank
from structure import primes_through


def dependencies(norms, primes):
    """Enumerate the entire kernel of the prime-valuation parity matrix."""
    columns = {}
    pivots = {}
    basis = []
    rows = []
    for index, norm in enumerate(norms):
        row = 0
        for p, power in factor(norm, primes):
            if power % 2:
                row |= 1 << columns.setdefault(p, len(columns))
        rows.append(row)
        mask = 1 << index
        while row:
            lead = row.bit_length()
            if lead not in pivots:
                pivots[lead] = row, mask
                break
            row ^= pivots[lead][0]
            mask ^= pivots[lead][1]
        if not row:
            basis.append(mask)
    assert row_rank(rows) + len(basis) == len(norms)
    kernel = [0]
    for mask in basis:
        kernel.extend([mask ^ other for other in kernel])
    return kernel[1:]


def check_relations(q, shifts, norms, kernel):
    """Rebuild every candidate square and check both modular signs."""
    n = 4*q-1
    counts = Counter()
    divisors = set()
    for mask in kernel:
        indices = [i for i in range(len(shifts)) if mask >> i & 1]
        square = prod(norms[i] for i in indices)
        root = isqrt(square)
        assert root*root == square
        left = root << len(indices)
        right = prod(2*shifts[i]+1 for i in indices)
        assert (left*left-right*right) % n == 0
        counts["odd" if len(indices) % 2 else "even"] += 1
        counts["nonunit"] += gcd(right, n) > 1
        found = {gcd(left+sign*right, n) for sign in (-1, 1)} - {1, n}
        divisors.update(found)
        if found:
            counts["productive"] += 1
            counts["productive unit"] += gcd(right, n) == 1
    counts["inputs"] = 1
    counts["with relation"] = bool(kernel)
    counts["factored"] = bool(divisors)
    return counts, divisors


def screen(q, shifts, primes, times):
    n = 4*q-1
    with timed(times, "individual"):
        norms = [q+x*(x+1) for x in shifts]
        individual = {gcd(n, 2*x+1) for x in shifts} - {1, n}
    with timed(times, "factor and eliminate"):
        kernel = dependencies(norms, primes)
    with timed(times, "square and gcd"):
        counts, found = check_relations(q, shifts, norms, kernel)
    assert all(gcd(n, value) == gcd(n, (2*x+1)**2) for x, value in zip(shifts, norms))
    counts["individual"] = bool(individual)
    counts["new"] = bool(found and not individual)
    return counts, individual | found


def compare():
    times, audit = Counter(), Counter()
    with timed(times, "shared"):
        base = primes_through(64)
        candidates = {}
        for n in range(7, 16, 2):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
                audit["raw"] += 1
        pool = [v for v in candidates if all(v == p or v % p for p in base)]
    with timed(times, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        deeper = [v for v in pool if all(v == p or v % p for p in extra)]
    with timed(times, "setup"):
        primes = primes_through(isqrt(max(candidates)//4+241))
    grid_cost = Counter()
    with timed(grid_cost, "setup"):
        grid_primes = primes_through(16000)
    raw, screened = Counter(), Counter()
    remaining, grid_remaining = [], []
    grid_stats = Counter()
    rejected_cost = Counter()
    for value in candidates:
        active = value in pool
        q = (value+1)//4
        counts, divisors = screen(q, range(16), primes, times if active else rejected_cost)
        raw.update(counts)
        if active:
            screened.update(counts)
            if not divisors:
                remaining.append(value)
            with timed(grid_cost, "individual"):
                _, k = candidates[value]
                xs = [16*k*i for i in range(1, 16)]
            diag, grid_divisors = screen(q, xs, grid_primes, grid_cost)
            grid_stats.update(diag)
            if not grid_divisors:
                grid_remaining.append(value)
        if divisors and not counts["individual"]:
            print("new factor example", value, sorted(divisors))
    with timed(times, "labels"):
        labels = primes_through(isqrt(max(candidates)))
        positive = [v for v in candidates if factor(v, labels) == [(v, 1)]]
    assert all(v in pool for v in positive)
    print("pairs, unique, screened", audit["raw"], len(candidates), len(pool))
    print("ordinary raw", dict(raw))
    print("ordinary TF64", dict(screened))
    print("normalized TF64 deduplicated", dict(grid_stats))
    for method, selected in (("uniform", pool), ("TF997", deeper), ("norm", remaining),
                             ("normalized", grid_remaining)):
        with timed(times, method):
            hits = [v for v in selected if prove(*candidates[v])]
            assert all(replay(*candidates[v]) for v in hits)
        assert hits == positive
        seconds = times["shared"] + times[method]
        if method == "norm":
            seconds += sum(times[stage] for stage in
                           ("setup", "individual", "factor and eliminate", "square and gcd"))
        if method == "normalized":
            seconds += sum(grid_cost.values())
        print(method, "tested, primes, lift, seconds", len(selected), len(hits),
              len(pool)/len(selected), seconds)
    print("costs", dict(times), "extra unscreened diagnostics", dict(rejected_cost))
    print("normalized costs", dict(grid_cost))


def normalized():
    shifts = [16*i for i in range(1, 16)]
    grid = set()
    totals = Counter()
    primes = primes_through(isqrt(64*((1 << 13)+240+64*240**2)))
    for k in range(1, 65, 3):
        offsets = [y+k*y*y for y in shifts]
        for i, c in enumerate(offsets, 1):
            assert c//16 % 16 == i and (c-16*i)//(16*i)**2 == k
            assert c not in grid
            grid.add(c)
        for n in range(7, 16, 2):
            x = 1 << (n-2)
            norms = [k*(x+c) for c in offsets]
            xs = [k*y for y in shifts]
            assert norms == [k*x+t*(t+1) for t in xs]
            kernel = dependencies(norms, primes)
            counts, _ = check_relations(k*x, xs, norms, kernel)
            totals.update(counts)
            for mask in kernel:
                indices = [i for i in range(len(xs)) if mask >> i & 1]
                monic = prod(x+offsets[i] for i in indices)
                check = monic*(k if len(indices) % 2 else 1)
                assert isqrt(check)**2 == check
                if len(indices) % 2:
                    for p, power in factor(k, primes):
                        if power % 2:
                            assert any((x+shifts[i]) % p == 0 for i in indices)
    print("normalized unique offsets, controls", len(grid), dict(totals))


def polynomial_check():
    """Use a formal square recurrence independent of the binomial proof."""
    checks = Counter()
    for d in range(1, 6):
        for offsets in combinations(range(10), 2*d):
            c = max(offsets)
            f = [1]
            for shift in offsets:
                f = [a+shift*b for a, b in zip(f+[0], [0]+f)]
            series = [Fraction(1)]
            for j in range(1, 2*d+1):
                cross = sum(series[t]*series[j-t] for t in range(1, j))
                b = Fraction(f[j]-cross, 2)
                assert (4**j) % b.denominator == 0
                assert abs(b) <= 2**d*(2*c)**j
                series.append(b)
            assert any(series[d+1:])
            scale = 4**d
            poly = [int(scale*b) for b in series[:d+1]]
            bound = (d+1)**2 * (16*c)**(2*d)
            for x in (bound+1, 2*bound+1):
                square = prod(x+t for t in offsets)
                value = sum(b*x**(d-j) for j, b in enumerate(poly))
                # The scaled root is strictly inside (value-1, value+1).
                assert (value-1)**2 < scale**2*square < (value+1)**2
                assert isqrt(square)**2 != square
                evaluations = [sum(b*(-t)**(d-j) for j, b in enumerate(poly))
                               for t in offsets]
                assert any(0 < a*a < x for a in evaluations)
                assert all((value-a) % (x+t) == 0 for a, t in zip(evaluations, offsets))
                checks["large evaluations"] += 1
            checks["subsets"] += 1
    print("polynomial", dict(checks))


def target():
    small = len(primes_through(2**14))
    # k = 1 mod 3 drops one coordinate, the parity constraint adds one.
    inputs = 2*(small+1)
    terms = 127*inputs
    def bits(size):
        return 97*size + 2*(size//2+1).bit_length()
    assert bits(terms) < N_BITS-2
    assert bits(899*inputs) < N_BITS-2 < bits(901*inputs)
    assert bits(2*65535) < N_BITS-2
    print("small dimension, multipliers, terms, bits", small, inputs, terms, bits(terms))
    print("TF28 supply", SUPPLY)


if __name__ == "__main__":
    target()
    polynomial_check()
    normalized()
    compare()
