"""Measure a shared left-axis prefix with projection and actual terminal powers."""

from collections import Counter
from dataclasses import dataclass
from decimal import Decimal as D
from math import prod
from time import process_time_ns

from flint import arb, ctx
from gmpy2 import gcd, mpz, powmod

from gfn_branch_window import L, TOTALS, floor
from gfn_doubled_order import component
from gfn_order_remainders import retained
from gfn_shift_four import axis
from gfn_symmetric_carry import side_tree
from gfn_wave_bisect_price import FAST, PLANS, PRODUCT, SQUARE, YEAR
from structure import primes_through


@dataclass(frozen=True)
class Job:
    modulus: mpz
    exponent: mpz
    continuation: mpz
    sides: tuple


def inventory(left, right, length):
    rows = []
    for i in (0, 800, 1600):
        x = left[0][i]
        support = Counter(p for p in left[1][i] if p != 2)
        w_x = prod(component(p, 37) for p in support)
        g, rem = divmod(mpz(16*x)**length, 2*w_x)
        assert rem == 0
        group = []
        for j in range(0, 2400, 75):
            y = right[0][j]
            divisors = support+Counter(p for p in right[1][j] if p != 2)
            indices = sorted(divisors, key=lambda p: p**divisors[p], reverse=True)
            count = retained(4, "gates", len(indices))
            sides = tuple(component(p, 37) for p in indices[:count])
            w = prod(sides)
            n = mpz(16*x*y)**length+1
            e, rem = divmod(n-1, 2*w)
            assert rem == 0
            r, rem = divmod(mpz(y)**length*w_x, w)
            assert rem == 0 and g*r == e
            group.append(Job(n, e, r, sides))
        rows.append((g, group))
    assert len({job.modulus for _, group in rows for job in group}) == 96
    return rows


def verify(job, value):
    full, leaves, _ = side_tree(value, job.modulus, job.sides)
    return full, tuple(leaves)


def direct(rows):
    return [verify(job, powmod(3, job.exponent, job.modulus))
            for _, group in rows for job in group]


def grouped(rows, size, pieces):
    results = []
    for g, group in rows:
        for i in range(0, len(group), size):
            block = group[i:i+size]
            start = process_time_ns()
            modulus = prod(job.modulus for job in block)
            z = powmod(3, g, modulus)
            projected = [z % job.modulus for job in block]
            middle = process_time_ns()
            for job, base in zip(block, projected, strict=True):
                value = powmod(base, job.continuation, job.modulus)
                results.append(verify(job, value))
            finish = process_time_ns()
            pieces["prefix"] += middle-start
            pieces["final"] += finish-middle
    return results


def benchmark(left, right, length):
    start = process_time_ns()
    rows = inventory(left, right, length)
    small = prod(primes_through(257))
    survived = [gcd(job.modulus, small) == 1 for _, group in rows for job in group]
    setup = process_time_ns()-start
    times = Counter()
    pieces = {size: Counter() for size in (2, 4, 8)}
    truth = None
    for order in ((1, 2, 4, 8), (8, 4, 2, 1)):
        for size in order:
            start = process_time_ns()
            result = direct(rows) if size == 1 else grouped(rows, size, pieces[size])
            times[size] += process_time_ns()-start+setup
            if truth is None:
                truth = result
            assert result == truth
    jobs = [job for _, group in rows for job in group]
    side_count = sign_count = passed = 0
    for job, (full, leaves) in zip(jobs, truth, strict=True):
        n = job.modulus
        sign_count += full == n-1
        passed += full == n-1 and n-1 not in leaves
        # Independent complementary exponents without the shared factor.
        assert full == powmod(3, (n-1)//2, n)
        for w, value in zip(sorted(job.sides, reverse=True), leaves, strict=True):
            assert value == powmod(3, (n-1)//(2*w), n)
            side_count += 1
    print("L, jobs, TF257, side values, sign and full passes", length, len(jobs),
          sum(survived), side_count, sign_count, passed)
    print("Setup per pass ms, total direct ms", round(setup/1e6, 4), round(times[1]/1e6, 4))
    for size, components in pieces.items():
        print("Group, prefix/project ms, private/verify ms, total ms, time/direct",
              size, round(components["prefix"]/1e6, 4), round(components["final"]/1e6, 4),
              round(times[size]/1e6, 4), round(times[size]/times[1], 5))


def pricing():
    ctx.prec = 160
    # Bounds on g and r squared step counts, independent of actual selection.
    log2 = arb(2).log()
    g_min = floor(L*arb(16*237377).log()/log2)-204
    r_max = floor(L*arb(228725).log()/log2)+203
    assert prod((5, 7, 11, 13, 17, 19)) > 247389
    ordinary = g_min*FAST
    square = D(SQUARE)/10**9
    multiply = D(PRODUCT)/10**9
    products = (r_max+1+7)//8+254
    penalty = (square-FAST)*r_max+multiply*products
    print("Minimum shared, maximum private, products, table bytes per active lane",
          g_min, r_max, products, 256*((333192839+7)//8))
    print("Shared value, generic penalty per row", ordinary, penalty)
    for fees in (0, 3600, 86400):
        threshold = 1-(penalty+fees)/ordinary
        print("Extra seconds, upper safe price ratio", fees, round(threshold, 9))
        for ratio in (D(".70"), D(".75"), D(".80")):
            margin = ordinary*(1-ratio)-penalty-fees
            print("Price ratio, margin s, conservative T4-year deltas", ratio, round(margin, 4),
                  [round(float(margin*(plan.jobs-(7*2400 if margin > 0 else 0))/YEAR), 4)
                   for plan in PLANS[2:]])
    for plan, cost in zip(PLANS[2:], TOTALS, strict=True):
        saving = (ordinary*D(".25")-penalty-3600)*(plan.jobs-7*2400)/YEAR
        reduced = D(cost)-saving
        print("Full-list illustration", plan.case, round(reduced, 6),
              round(100*saving/D(cost), 7), round(D(cost)/reduced, 9))


if __name__ == "__main__":
    left = axis(237377, 247389)
    right = axis(219468, 228725)
    for length in (16, 32, 64):
        benchmark(left, right, length)
    pricing()
