"""All-quota multiplier ceilings on the two original reduced-power label panels."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from math import comb, prod
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import gcd, mpz
import numpy as np

import gfn_discovery_parity_grid as grid
import gfn_discovery_yield42 as panel
from gfn_discovery_multiplier_transfer import deeper


def interval(x, denominator, limit):
    """Invert inclusive Binomial(n,1/denominator) tails in the unknown population n."""
    probability = arb(1)/denominator

    def crosses(n, threshold, numerator):
        if n < threshold:
            return False
        if threshold == 0:
            return True
        tail = probability.beta_lower(threshold, n+1-threshold, regularized=True)
        value = 12_200*tail
        assert value < numerator or value > numerator
        return value > numerator

    def first(threshold, numerator):
        lo, hi = -1, limit+1
        while hi-lo > 1:
            mid = (lo+hi)//2
            if crosses(mid, threshold, numerator):
                hi = mid
            else:
                lo = mid
        assert hi > limit or crosses(hi, threshold, numerator)
        assert lo < 0 or not crosses(lo, threshold, numerator)
        return hi

    return first(x, 1), first(x+1, 12_199)-1


def check_binomial():
    for denominator in (8, 16):
        for x in range(25):
            accepted = []
            for n in range(x, 25):
                weights = [comb(n, i)*(denominator-1)**(n-i) for i in range(n+1)]
                if 12_200*min(sum(weights[:x+1]), sum(weights[x:])) > denominator**n:
                    accepted.append(n)
            lo, hi = interval(x, denominator, 24)
            assert list(range(lo, hi+1)) == accepted


def aggregate(ids, ranks, denominator, stake):
    """One-sided product bound on a whole-grid total with family sampling."""
    _, counts = np.unique(ranks.ravel()[ids], return_counts=True)
    histogram = Counter(map(int, counts))
    assert max(histogram) <= 61
    t = arb(1)/(denominator*stake)
    # The extra zero-count terms all have logarithm zero.
    assert 1 + denominator*((-61*t).exp()-1) > 0
    total = arb(1000).log()
    for weight, count in histogram.items():
        factor = 1 + denominator*((-weight*t).exp()-1)
        total -= count*factor.log()
    endpoint = total/t
    integer = endpoint.floor() if stake > 0 else endpoint.ceil()
    return int(integer.unique_fmpz())


def lines(groups, total, primes):
    """Affine dual upper bounds on retained prime fraction at every retention."""
    nlo, nhi = total
    hlo, hhi = primes
    assert 0 < nlo <= nhi and 0 < hlo <= hhi
    result = {(F(1), F(0))}
    for lo, hi, lower, upper in groups:
        assert 0 < lo <= hi and 0 <= lower <= upper <= hi
        price = F(upper, lo)
        surplus = sum((max(0, b-price*l) for l, _, _, b in groups), F(0))
        result.add((surplus/hlo, price*nhi/hlo))
        price = F(lower, hi)
        deficit = sum((max(0, price*u-a) for _, u, a, _ in groups), F(0))
        result.add((1+(deficit-price*nlo)/hhi, price*nlo/hhi))
    return result


def frontier(bounds, retained):
    return min(a+b*retained for a, b in bounds)


def comparison(bounds, direct):
    """All retentions where direct screening is strictly better than the envelope."""
    assert 0 < direct < 1
    begin = min(a/(1/direct-b) for a, b in bounds if b < 1/direct)
    end = max((1-a)/b for a, b in bounds if b)
    assert 0 <= begin <= direct <= end <= 1
    if begin == direct:
        assert end == direct
        print("No strict dominance interval")
        return
    assert begin < direct < end
    assert frontier(bounds, begin) == begin/direct
    assert frontier(bounds, direct) < 1
    assert frontier(bounds, end) == 1
    print("Direct strictly better between", begin, end, float(begin), float(end))


def sample_report(cells, hits, extra, counts, show_knots):
    n, h = len(cells), len(hits)
    exact = [(a, a, b, b) for a, b in counts.values()]
    bounds = lines(exact, (n, n), (h, h))
    paid = n - n//20
    used = found = 0
    for d in sorted(counts, key=lambda d: F(counts[d][1], counts[d][0]), reverse=True):
        size, successes = counts[d]
        used += size
        found += successes
        assert frontier(bounds, F(used, n)) == F(found, h)
        if show_knots:
            print("d, cumulative jobs and hits", d, used, found)
    assert used == n and found == h and frontier(bounds, F(0)) == 0
    comparison(bounds, F(len(extra), n))
    print("Sample, primes, direct survivors, quota", n, h, len(extra), paid)
    for jobs in (n//4, n//2, 9*n//10, paid, len(extra)):
        uniform = F(h*jobs, n)
        oracle = h*frontier(bounds, F(jobs, n))
        control = F(h*min(jobs, len(extra)), len(extra))
        print("Jobs, uniform, oracle, direct, both misses, both lifts", jobs,
              *(round(float(t), 8) for t in
                (uniform, oracle, control, h-oracle, h-control, oracle/uniform, control/uniform)))
    return h*frontier(bounds, F(paid, n)), F(h*paid, max(paid, len(extra))), paid


def mark_table(ids, ranks, multipliers):
    """For each multiplier, count cells by the number of like marks on their five-set."""
    _, indices, sizes = np.unique(ranks.ravel()[ids], return_inverse=True, return_counts=True)
    assert sizes.max() <= 30
    table = Counter(zip(map(int, multipliers[ids//grid.SIZE]), map(int, sizes[indices]), strict=True))
    return table


def deficit_lines(cells, hits, ranks, multipliers, denominator, totals, primes):
    """Use one fixed but unknown subset of deficient multipliers per price."""
    composites = np.setdiff1d(cells, hits, assume_unique=True)
    negative = mark_table(hits, ranks, multipliers)
    positive = mark_table(composites, ranks, multipliers)
    bounds = {(F(1), F(0))}
    for j in range(1, 33):
        price = F(j, 256)
        for scale in (8, 4):
            # For a fixed sign, charge each selected mark the average cost
            # of including all like marks in that same family.
            contributions = Counter()
            for table, delta in ((positive, price), (negative, price-1)):
                step = arb(delta.numerator)/(delta.denominator*scale*denominator)
                assert 1 + denominator*((-30*step).exp()-1) > 0
                unit = {}
                for size in range(1, 31):
                    factor = 1 + denominator*((-size*step).exp()-1)
                    unit[size] = -factor.log()/size
                for (d, size), count in table.items():
                    contributions[d] += count*unit[size]
            observed = sum((abs(v)+v)/2 for v in contributions.values())
            ceiling = (arb(3200).log()+observed)*scale*denominator
            upper = int(ceiling.ceil().unique_fmpz())
            slope = price*totals[0]/primes[1]
            bounds.add((1 + F(upper, primes[1])-slope, slope))
    return bounds


def population_report(cells, hits, removed, counts, raw, ranks, multipliers, denominator):
    groups = []
    for d, (size, successes) in counts.items():
        lo, hi = interval(size, denominator, raw[d])
        lower, upper = interval(successes, denominator, raw[d])
        groups.append((lo, hi, lower, min(upper, hi)))
    totals = tuple(aggregate(cells, ranks, denominator, stake) for stake in (-320, 320))
    primes = tuple(aggregate(hits, ranks, denominator, stake) for stake in (-64, 64))
    reduction = aggregate(removed, ranks, denominator, -64)
    direct = 1 - F(reduction, totals[1])
    print("Population bounds, jobs, primes, removed at least", totals, primes, reduction)
    bounds = lines(groups, totals, primes)
    comparison(bounds, direct)
    for r in (F(1, 4), F(1, 2), F(9, 10), F(19, 20), F(97, 100)):
        ceiling = frontier(bounds, r)
        floor = min(1, r/direct)
        print("Retention, oracle upper, direct lower, respective lifts", r,
              *(round(float(t), 8) for t in (ceiling, floor, ceiling/r, floor/r)))
    bounds = deficit_lines(cells, hits, ranks, multipliers, denominator, totals, primes)
    print("Separate fixed-price deficit bound")
    comparison(bounds, direct)
    for r in (F(9, 10), F(19, 20), F(97, 100)):
        ceiling = frontier(bounds, r)
        a, b = min(bounds, key=lambda line: line[0]+r*line[1])
        print("Retention, recall ceiling, lift ceiling, price and deficit",
              r, float(ceiling), float(ceiling/r), b*primes[1]/totals[0], (a+b-1)*primes[1])


def independent_cut(columns, rows, degree, cells):
    """Compare the extra band as a whole with each exact reduced-power integer."""
    primes = [q for q in range(16_385, 23_171, 2*degree) if fmpz(q).is_prime()]
    band = mpz(prod(primes))
    for cell in cells.tolist():
        i, j = divmod(cell, grid.SIZE)
        base = rows[i].key*columns[j][0]
        if gcd(base**degree + 1, band) == 1:
            yield cell


def study(columns, rows, ranks, selected, degree, show_knots):
    start = process_time()
    assert panel.fingerprint(np.flatnonzero(selected)) == panel.FROZEN[degree][0]
    for bits, cells in panel.cut(columns, rows, degree, selected):
        assert panel.fingerprint(cells) == panel.FROZEN[degree][bits]
    assert bits == 14
    screened = process_time()
    extra = deeper(columns, rows, degree, cells)
    timed = process_time()
    assert np.array_equal(extra, np.fromiter(independent_cut(columns, rows, degree, cells),
                                           dtype=np.int32))
    print("Degree and half-bit digest", degree, panel.fingerprint(extra), flush=True)
    verified = process_time()
    hits = panel.prove(columns, rows, degree, cells)
    proved = process_time()
    assert np.isin(hits, extra, assume_unique=True).all()
    removed = np.setdiff1d(cells, extra, assume_unique=True)
    multipliers = np.array([row.d for row in rows])
    by_d = np.bincount(multipliers[cells//grid.SIZE])
    positive = np.bincount(multipliers[hits//grid.SIZE], minlength=len(by_d))
    raw = Counter()
    for row in rows:
        raw[row.d] += row.unique.bit_count()
    assert len(raw) == 61
    counts = {d: (int(by_d[d]), int(positive[d])) for d in sorted(raw)}
    oracle, direct, paid = sample_report(cells, hits, extra, counts, show_knots)
    cost = timed-screened
    if direct > oracle and paid <= len(extra):
        print("Break-even microseconds, observed proof sample average",
              1e6*cost*float(oracle/(direct-oracle))/paid, 1e6*(proved-verified)/len(cells))
    ceiling = process_time()
    population_report(cells, hits, removed, counts, raw, ranks, multipliers, 8 if degree == 2 else 16)
    print("CPU screen, extension, independent, proof, oracle, population",
          *(round(t, 5) for t in (screened-start, cost, verified-timed, proved-verified,
                                   ceiling-proved, process_time()-ceiling)), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the label and geometry checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--knots", action="store_true", help="show every sample frontier knot")
    options = parser.parse_args()
    with ctx.workprec(192):
        check_binomial()
        columns = grid.axis()
        rows = grid.select(columns)
        # Reconstruct first ownership of every (d, five-set) before sampling.
        grid.clusters(columns, rows, [row.unique for row in rows])
        ranks, samples = panel.sample(columns, rows)
        for degree, selected in samples.items():
            study(columns, rows, ranks, selected, degree, options.knots)
