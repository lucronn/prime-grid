"""Dyadic symbol resolution and costs of selecting a single GFN class."""

from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb, gcd, log1p, ceil, prod

import numpy as np

import gfn_conjugate_spin as spin
import gfn_joint_seeds as joint


RATE = 1.781072417990198 / 332_192_807
QUOTAS = (15, 16, 17)


def codes(a, base, factors):
    """Evaluate uniformizer and unit symbols by their defining congruences."""
    order = 1 << a
    exponents = [0]*(2*a-1)
    assert prod(factors) == base**(order//2)+1
    for q in factors:
        assert (q-1) % order == 0
        root = pow(base, -1, q)
        index = {pow(root, j, q): j for j in range(order)}
        assert len(index) == order
        arguments = []
        for level in range(a):
            arguments.append(1-root)
            if level < a-1:
                arguments.append((1+root)*pow(1-root, -1, q))
            root = root*root % q
        for i, x in enumerate(arguments):
            exponents[i] += index[pow(x, (q-1)//order, q)]
    return exponents


def check_symbols():
    for a in range(3, 9):
        order = 1 << a
        panel = []
        composite = repeated = 0
        ds = list(range(1, 129 if a <= 6 else 385))
        if a == 5:
            ds.append(942)
        for d in ds:
            base = d << 3
            n = base**(order//2)+1
            if a <= 6:
                factors = spin.complete_factors(n, order)
                if factors is None:
                    continue
            else:
                if not spin.small_prime_proof(n, base):
                    continue
                factors = [n]
            composite += len(factors) > 1
            repeated += len(factors) > len(set(factors))
            panel.append((d, codes(a, base, factors)))
        if a == 5:
            assert repeated and panel[-1][0] == 942
        checks = ties = missed = 0
        for (x, first), (y, second) in combinations(panel, 2):
            for i, (left, right) in enumerate(zip(first, second, strict=True)):
                power = 1 << (i//2)
                period = 1 << max(0, a+2-3*power-i%2)
                diff = pow(x, power, period)-pow(y, power, period)
                expected = period//gcd(period, diff)
                assert order//gcd(order, left-right) == expected
                checks += 1
                ties += expected == 1
                missed += expected == 2
        print("a, primes, composites, repeated, unretained, pairs of symbols, ties, false half ties",
              a, len(panel)-composite, composite, repeated, len(ds)-len(panel), checks, ties, missed)


def grids():
    with redirect_stdout(None):
        program, _ = joint.screen.schedule()
        rates = joint.grid.two_term_rates()
        values, _, bins, menu, _, _ = joint.units.price_inputs()
        phase = Decimal(".005390360982187437"), Decimal(".005554901164078655")
        rule = joint.budget.transfer(menu, rates, phase)
        _, index, data = joint.inventory(values, program)
        _, penalty = joint.width_data(values, bins, rule, rates[0])
        _, left, right, _ = list(joint.greedy(index, data, penalty, 2))[-1]
        subset = values[joint.retained(index, left, right)]
    assert joint.private.digest(subset) == "209fb67bfda013f6b34a0197eb510efe6d4853578f6016a5bf6a942dca1bf07f"
    return values, subset


def histogram(values, bits):
    residues = values % (1 << bits)
    if bits == 10:
        residues = residues*residues % 1024
    counts = np.bincount(residues, minlength=1 << bits)
    sizes = np.bincount(counts)
    digest = sha256(sizes.astype("<u8").tobytes()).hexdigest()
    occupied = counts[counts > 0]
    assert sizes @ np.arange(len(sizes)) == len(values)
    print("Bits, occupied, empty, min, max, singletons, mass through 17, size histogram",
          bits, len(occupied), sizes[0], occupied.min(), occupied.max(), sizes[1],
          counts[counts <= 17].sum(), digest)
    if bits == 10:
        assert len(occupied) == 172
    return sizes


def binomials(sizes, survival):
    """Rows for each occupied initial size, columns for final survivor counts."""
    last = int(sizes[-1])
    table = np.zeros((len(sizes), last+1))
    pmf = np.zeros(last+1)
    pmf[0] = 1
    i = 0
    for h in range(1, last+1):
        pmf[1:h+1] = (1-survival)*pmf[1:h+1]+survival*pmf[:h]
        pmf[0] *= 1-survival
        if h == sizes[i]:
            table[i, :h+1] = pmf[:h+1]
            i += 1
    assert np.max(abs(table.sum(axis=1)-1)) < 2e-13
    return table


def forecasts(hist, depth, factor=1., quotas=QUOTAS):
    """Smallest positive shallow class, and bounds for free deep counts."""
    sizes = np.flatnonzero(hist[1:])+1
    counts = hist[sizes]
    n = int(sizes @ counts)
    p = RATE*factor*depth
    survival = 32/depth
    log_miss = log1p(-survival*p)
    mass = sizes*counts
    first = np.exp((mass.cumsum()-mass)*log_miss)*-np.expm1(mass*log_miss)
    available = -np.expm1(n*log_miss)
    assert abs(first.sum()-available) < 1e-13
    table = binomials(sizes, survival)
    trials = np.arange(len(hist))
    occupied = -np.expm1(trials*log1p(-p))
    # Each entry is P(nonempty prime set AND final size <= j) in one class.
    events = np.cumsum(table*occupied, axis=1)
    any_small = -np.expm1(counts @ np.log1p(-events))
    assert abs(any_small[-1]-available) < 2e-13
    chosen = first / -np.expm1(sizes*log_miss)
    result = {}
    for k in quotas:
        single = chosen @ (table @ occupied[np.minimum(trials, k)])
        weights = np.minimum(1., k/np.maximum(trials, 1))
        lower = (weights-np.r_[weights[1:], 0.]) @ any_small
        # A lower strategy is also available to the all-class oracle.
        marginal = min(1., n*survival*p, p*(counts @ (table @ np.minimum(k, trials))))
        upper = min(available, lower+k*n*survival*p*p/2, marginal)
        assert single <= upper+2e-13
        result[k] = single, max(single, lower), upper, marginal
    return result, available, first @ sizes/available


def exact_controls():
    # 0 excluded, 1 nonprime survivor, 2 prime. Condition only the oracle on counts.
    checked = 0
    for lengths in ((1, 2, 3), (2, 2, 2), (1, 4)):
        hist = np.bincount(lengths)
        for depth in (32, 48, 64):
            t, p = Fraction(32, depth), Fraction(depth, 160)
            weights = 1-t, t*(1-p), t*p
            model = forecasts(hist, depth, 1/(160*RATE), (1, 2, 3))[0]
            single = [Fraction(0)]*4
            optimum = [Fraction(0)]*4
            for states in product(range(3), repeat=sum(lengths)):
                chance = prod(weights[i] for i in states)
                if not chance:
                    continue
                start = 0
                groups = []
                for size in lengths:
                    group = states[start:start+size]
                    groups.append((size-group.count(0), group.count(2)))
                    start += size
                for k in model:
                    first = next(((m, r) for m, r in groups if r), None)
                    if first:
                        m, r = first
                        j = min(k, m)
                        single[k] += chance*(1-Fraction(comb(m-r, j), comb(m, j)))
                    best = Fraction(0)
                    for draws in product(*(range(min(k, m)+1) for m, _ in groups)):
                        if sum(draws) > k:
                            continue
                        miss = prod(Fraction(comb(m-r, j), comb(m, j))
                                    for (m, r), j in zip(groups, draws, strict=True))
                        best = max(best, 1-miss)
                    optimum[k] += chance*best
                    checked += 1
            for k, (estimate, lower, upper, _) in model.items():
                assert abs(float(single[k])-estimate) < 1e-13
                assert lower-1e-13 <= float(optimum[k]) <= upper+1e-13
    print("Exact finite policies", checked)


def study(hist):
    results = {}

    def run(depth):
        if depth not in results:
            results[depth] = forecasts(hist, depth)[0]
        return results[depth]

    for b in (32, 79):
        for factor in (1., .9, 1.1):
            rows, available, expected = forecasts(hist, b, factor)
            if factor == 1:
                results[b] = rows
            print("Depth, factor, any prime, mean chosen size", b, factor,
                  round(available, 10), round(expected, 6))
            for k, row in rows.items():
                print(k, *(round(float(x), 10) for x in row))
    for k in QUOTAS:
        for name, column in (("one", 0), ("all", 1)):
            if run(79)[k][column] < .5:
                assert run(79)[k][0 if column == 0 else 2] < .5
                continue
            low, high = 31, 79
            while low+1 < high:
                mid = (low+high)//2
                if run(mid)[k][column] >= .5:
                    high = mid
                else:
                    low = mid
            previous = run(low)[k][0 if column == 0 else 2] if low >= 32 else 0.
            assert previous < .5
            print("Crossing, jobs, first depth, previous upper, passing lower",
                  name, k, high, round(float(previous), 10), round(float(run(high)[k][column]), 10))


def main():
    check_symbols()
    exact_controls()
    full, cut = grids()
    for values in (full, cut):
        print("Shallow population", len(values))
        histogram(values, 10)
        for bits in (17, 18):
            hist = histogram(values, bits)
            study(hist)
            size, extra = divmod(len(values), 1 << bits)
            balanced = np.zeros(size+2, dtype=np.int64)
            balanced[size:] = (1 << bits)-extra, extra
            print("Balanced, single class b=79, k=15", forecasts(balanced, 79)[0][15][0])
    for k, b in ((15, 44), (16, 41), (17, 38)):
        messages = ceil(log1p(-.5)/(k*log1p(-RATE*b)))
        print("Jobs, depth, minimum messages and bits for half", k, b, messages, (messages-1).bit_length())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable algebra and probability checks")
    with localcontext() as context:
        context.prec = 60
        main()
