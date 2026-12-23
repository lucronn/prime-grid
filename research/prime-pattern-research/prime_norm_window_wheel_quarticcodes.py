"""Capacity of growing-power signs under an oracle for exchangeable class counts."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from itertools import product
from math import comb, exp, expm1, gcd, log1p, prod
from pathlib import Path
from subprocess import run

from flint import fmpz_poly

from prime_norm_window_wheel_quarticbatch import ENDS, EXPECTED, fifo, q
from prime_norm_window_wheel_quarticray import jacobi, quartic


LEVELS = (8, 12, 16, 18, 20, 22, 24)
P = float(17*q.EULER/(4*q.START+1))


def indices(a):
    for m in range(1, 10):
        yield m, (a+m//2)//m
    for offset in (-1, 1, 2):
        yield 1, a+offset


def small_value(v, m, r, epsilon):
    denominator = (-2)**max(0, -r)
    x = epsilon**m*(-2)**max(0, r)
    return x**4+q.high_sign(v, 0)*x**3*denominator+v*x*x*denominator**2+denominator**4


def signs(v, a):
    result = 0
    for m, e in indices(a):
        for epsilon in (1, -1):
            value = small_value(v, m, a-m*e, epsilon)
            odd = abs(value)//(value & -value)
            sign = jacobi(1-epsilon*pow(-2, e, odd), odd)
            if value < 0 and epsilon == (-1)**e:
                sign = -sign
            if not sign:
                return None
            result = 2*result+(sign < 0)
    return result


def arithmetic():
    stats = Counter()
    cyclo = {j: fmpz_poly.cyclotomic(j) for j in range(3, 19)}
    for v in q.VS:
        for a in range(28, 56):
            n = quartic(v, (-2)**a)
            for m, e in indices(a):
                t, r = (-2)**e, a-m*e
                assert e >= 3 and abs(r) <= 4
                pair = []
                for epsilon in (1, -1):
                    value = small_value(v, m, r, epsilon)
                    assert 0 < abs(value) <= 85761
                    h = abs(value)//(value & -value)
                    direct = jacobi(t-epsilon, n)
                    assert gcd(t-epsilon, n) == gcd(t-epsilon, h)
                    raw = jacobi(1-epsilon*t, h)
                    correction = -1 if value < 0 and epsilon*t > 0 else 1
                    assert direct == correction*raw
                    stats["binomials"] += 1
                    stats["zeros"] += direct == 0
                    stats["wrong sign"] += raw != direct
                    pair.append(direct)
                assert prod(pair) == jacobi(t*t-1, n)
                stats["doubling"] += 1
                for j, polynomial in cyclo.items():
                    if 2*m % j:
                        continue
                    # Here the substitution is y = sigma*(-2)^r with sigma = t^m mod Phi_j.
                    sigma = 1 if m % j == 0 else -1
                    value = small_value(v, 1, r, sigma)
                    h = abs(value)//(value & -value)
                    divisor = int(polynomial(t))
                    assert divisor > 0 and divisor % 8 == 1
                    assert jacobi(divisor, n) == jacobi(divisor, h)
                    stats["cyclotomic"] += 1
    print("arithmetic", dict(stats))
    assert stats["wrong sign"] and stats["zeros"]


def measure():
    catalog = q.split_catalog(102)
    parameters = []
    for v in q.VS:
        capacity = prod(record[0] for record in catalog[v])
        length = q.stop(102, q.optimize(v)[0][1], capacity)-q.START
        parameters.append(f"{v} {length}")
    parameters.append(" ".join(map(str, ENDS)))
    data = run([str(Path("/tmp") / Path(__file__).stem)], text=True, capture_output=True,
               input="\n".join(parameters)+"\n", timeout=18)
    if data.returncode:
        print(data.stderr)
    data.check_returncode()
    histograms = defaultdict(Counter)
    row_counts, observed = Counter(), {}
    probes = 0
    wrong = Counter()
    for line in data.stdout.splitlines():
        key, *fields = line.split()
        values = list(map(int, fields))
        if key == "bins":
            assert sum(values) == fifo.strip.SURVIVORS
            assert [sum(values[:j]) for j in ENDS] == EXPECTED
        elif key == "cell":
            v, _, b, n, x, y, z = values
            assert n == x == y == z
            row_counts[2*q.VS.index(v)+b] += n
        elif key == "probe":
            v, a, code = values
            assert signs(v, a) == code
            for offset in (2, 6, 30, 210):
                if wrong[offset] < 32:
                    shifted = signs(v, a+offset)
                    wrong[offset] += shifted is not None and shifted != code
            probes += 1
        elif key == "sizes":
            row, bits, *entries = values
            sizes = dict(zip(entries[::2], entries[1::2], strict=True))
            count = sum(s*n for s, n in sizes.items())
            assert (row, bits) not in observed
            observed[row, bits] = count
            histograms[row >= 0, bits].update(sizes)
        else:
            assert key in ("stats", "timing")
            print(key, *values)
    assert probes >= 82 and len(row_counts) == 82
    for bits in LEVELS:
        assert observed[-1, bits] == fifo.strip.SURVIVORS
        assert all(observed[j, bits] == row_counts[j] for j in range(82))
    print("physical probes", probes, "wrong phases detected up to 32", dict(wrong))
    assert min(wrong.values()) == 32 and len(wrong) == 4
    return histograms, list(row_counts.values())


def oracle(sizes, budget, p):
    # One best positive cell suffices. Use the smallest as a certified policy.
    log_miss = log1p(-p)
    previous = pairs = multi = effective = 0
    lower = 0.
    for n, groups in sorted(sizes.items()):
        mass = n*groups
        chance = exp(previous*log_miss)*-expm1(mass*log_miss)
        lower += min(1., budget/n)*chance
        effective += min(n, budget)*groups
        previous += mass
        pairs += groups*comb(n, 2)
        if n > budget:
            multi += groups*comb(n, 2)
    ceiling = min(lower+multi*p*p, -expm1(effective*log_miss))
    return lower, ceiling, min(1., p*effective), effective, pairs


def presence(sizes, budget, p):
    log_miss = log1p(-p)
    previous = 0
    chance = 0.
    for n, groups in sorted(sizes.items()):
        first = exp(previous*log_miss)*-expm1(n*groups*log_miss)
        conditional = expm1(min(budget, n)*log_miss)/expm1(n*log_miss)
        chance += first*conditional
        previous += n*groups
    return chance


def exact_checks():
    count = 0
    p = .125
    for lengths in ((1, 2), (2, 3, 4), (3, 3, 4), (1, 2, 5), (3, 4, 6)):
        for budget in range(1, 5):
            truth = 0.
            patterns = defaultdict(Counter)
            allocations = [b for b in product(*(range(min(n, budget)+1) for n in lengths))
                           if sum(b) <= budget]
            for k in product(*(range(n+1) for n in lengths)):
                weights = [comb(n, x)*p**x*(1-p)**(n-x) for n, x in zip(lengths, k)]
                miss = [[comb(n-x, j)/comb(n, j) for j in range(min(n, budget)+1)]
                        for n, x in zip(lengths, k)]
                best = min(prod(row[j] for row, j in zip(miss, b)) for b in allocations)
                assert abs(best-min(row[-1] for row in miss)) < 1e-14
                mass = prod(weights)
                truth += mass*(1-best)
                pattern = tuple(x > 0 for x in k)
                for b in allocations:
                    patterns[pattern][b] += mass*(1-prod(row[j] for row, j in zip(miss, b)))
                count += 1
            low, high, union, _, _ = oracle(Counter(lengths), budget, p)
            assert low-1e-13 <= truth <= min(high, union)+1e-13
            by_flag = sum(max(outcomes.values()) for outcomes in patterns.values())
            assert abs(presence(Counter(lengths), budget, p)-by_flag) < 1e-13
            assert by_flag <= truth+1e-13
    print("allocation checks", count)


def iid_effective(population, bits, budget):
    # Expected sum of min(load, budget) for independent fair lookup bits.
    cells = 1 << bits
    if population <= budget:
        return population
    probability = exp(population*log1p(-1/cells))
    loss = 0.
    for j in range(budget):
        loss += (budget-j)*probability
        probability *= (population-j)/((j+1)*(cells-1))
    return cells*(budget-loss)


def comparison(histograms, rows):
    price, fixed = fifo.prices(24)
    # Include the threshold table, 75 days, handoffs, full replay and a minute for this lookup.
    cost = price*(fifo.strip.MAXIMUM-2)+fifo.HANDOFF
    available = int((q.YEAR-fixed-60)//cost)
    print("p, fixed days, worst primary days, affordable, additive debit",
          P, float(fixed)/86400, float(cost)/86400, available, float(fifo.LOSS))
    print("uniform chance at affordable and full pool",
          *(-expm1(n*log1p(-P)) for n in (available, fifo.strip.SURVIVORS)))
    optimistic = int((q.YEAR-fixed-60)//(price*(4*q.START-1)+fifo.HANDOFF))
    floor_rate = float(17*q.EULER/fifo.strip.MAXIMUM)
    print("cheapest attempt budget and lower rate", optimistic, floor_rate)
    for conditioned in (False, True):
        for bits in LEVELS:
            hist = histograms[conditioned, bits]
            summary = []
            for budget in sorted({10, 17, available}):
                lower, upper, union, effective, pairs = oracle(hist, budget, P)
                random = sum(iid_effective(n, bits, budget) for n in
                             (rows if conditioned else [fifo.strip.SURVIVORS]))
                summary.append((budget, round(lower, 9), round(upper, 9), round(union, 8),
                                effective, round(random)))
            print("row, bits, cells, singletons, max, pairs", conditioned, bits,
                  sum(hist.values()), hist[1], max(hist), pairs, summary)
            if bits >= 18:
                print("presence low and high at 11, then 12, count upper at 12",
                      *(round(presence(hist, b, p), 10) for b in (available, optimistic)
                        for p in (floor_rate, P)), oracle(hist, optimistic, P)[1])


if __name__ == "__main__":
    arithmetic()
    exact_checks()
    parser = ArgumentParser()
    parser.add_argument("--save-histogram", type=Path)
    args = parser.parse_args()
    histograms, rows = measure()
    comparison(histograms, rows)
    if args.save_histogram:
        encoded = [[row, bits, sorted(hist.items())] for (row, bits), hist in histograms.items()]
        args.save_histogram.write_text(json.dumps(encoded))
