"""Independent TF18 exposure audit and M4 timings of the fixed TF56 release plan."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import accumulate, combinations
from math import ceil, exp, floor, log, prod, sqrt
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run

from flint import fmpz

import prime_norm_window_wheel_quarticfifo as fifo
from prime_norm_window_wheel_quarticfifo import q


ENDS = [4, 8, 12, 16, 21, 27, 35, 47, 66, 98, 130, 162, 194, 226, 258, 290, 322, 354, 386, 418]
EXPECTED = [102150, 204532, 306515, 408497, 535922, 688791, 893467, 1199983, 1684874, 2502111,
            3318356, 4134948, 4951190, 5767634, 6584238, 7364917, 8081895, 8730347, 9293885, 9785671]
BASE = 1 << 17
FINISH = 2*BASE
FRACTION = 17/18


def cases():
    # Long-period small primes keep the full-strip positive controls bounded.
    primes = []
    for p in q.primes_to(BASE+2048):
        if p > BASE and all(pow(2, (p-1)//d, p) != 1 for d in set(fifo.strip.m.factors(p-1))):
            primes.append(p)
            if len(primes) == 2:
                break
    rng = Random(20261220361)
    for k in (55, 56):
        drawn = 0
        while drawn < 8:
            p = rng.randrange((1 << (k-1))+1, 1 << k, 2)
            if p not in primes and fmpz(p).is_prime():
                primes.append(p)
                drawn += 1
    assert len(primes) == 18
    return primes


def measure():
    fields = q.split_catalog(102)
    rows = []
    for v in q.VS:
        capacity = prod(record[0] for record in fields[v])
        length = q.stop(102, q.optimize(v)[0][1], capacity)-q.START
        rows.append(f"{v} {length}")
    rows += [" ".join(map(str, ENDS))]+list(map(str, cases()))
    result = run([str(Path("/tmp") / Path(__file__).stem)], input="\n".join(rows)+"\n",
                 capture_output=True, text=True, timeout=20)
    if result.returncode:
        print(result.stderr)
    result.check_returncode()
    return result.stdout


def parse(output):
    cells, timings, bins = {}, [], []
    for line in output.splitlines():
        tag, *values = line.split()
        data = list(map(int, values))
        if tag == "cell":
            v, j, parity, n, a, b, joint = data
            assert 0 <= joint <= min(a, b) <= max(a, b) <= n and n+joint >= a+b
            cells[j, v, parity] = (n, a, b, joint)
        elif tag == "time":
            timings.append(data)
        elif tag == "bins":
            bins = data
        else:
            assert tag == "stats"
            print("phases, pad, scalar replays, contacts through 17 and in A,B", *data)
    assert len(cells) == 21*41*2 and len(bins) == 512 and sum(bins) == 10909730
    assert [sum(bins[:j]) for j in ENDS] == EXPECTED
    assert len(timings) == 50
    return cells, timings, bins


def combine(values):
    return tuple(map(sum, zip(*values)))


def ratio(row):
    n, _, _, both = row
    return both/(n*FRACTION)


def zscore(row):
    n, _, _, both = row
    return (both-n*FRACTION)/sqrt(n*FRACTION*(1-FRACTION))


def analyze(cells):
    batches = [combine(values for (batch, _, _), values in cells.items() if batch == j)
               for j in range(21)]
    prefixes = [combine(batches[:j+1]) for j in range(20)]
    assert [x[0] for x in prefixes] == EXPECTED
    total = combine(batches)
    n, a, b, joint = total
    ordinary = prod(1-1/p for p in q.primes_to(FINISH) if p > BASE)
    print("full counts TF17, A, B, joint", total, "removed, double hits", n-joint, n-a-b+joint)
    print("observed, ordinary, nominal, actual minus expected", joint/n, ordinary,
          FRACTION, round(joint-n*ordinary, 2), round(joint-n*FRACTION, 2))
    print("first, last used prefix, tail", batches[0], prefixes[-1], batches[-1])
    print("all TF18 used prefixes", [x[3] for x in prefixes])
    for name, data in (("prefix", prefixes), ("increment", batches[:-1])):
        values = [(ratio(r), j+1) for j, r in enumerate(data)]
        print(name, "min,max normalized; floor breaches", min(values), max(values),
              sum(r < .9 for r, _ in values))
    slopes = [-log(r[3]/r[0])/log(18/17) for r in prefixes]
    print("max beta, transport ceiling", max(slopes), 1+log(1/.9)/log(56/17))
    print("increment slopes A and B", -log(a/n)/log(17.5/17), -log(joint/a)/log(18/17.5))
    print("double strike deviation", joint-a*b/n)
    for name, selector in (("odd", lambda v, parity: parity),
                           ("positive", lambda v, parity: int(v > 0)),
                           ("multiplier", lambda v, parity: v)):
        sets = []
        for start in (0, 10):
            by_group = {}
            for (j, v, parity), row in cells.items():
                if start <= j < start+10:
                    by_group.setdefault(selector(v, parity), []).append(row)
            scores = {key: zscore(combine(rows)) for key, rows in by_group.items() if sum(r[0] for r in rows)}
            sets.append(scores)
            extreme = max(scores, key=lambda key: abs(scores[key]))
            print(name, start, "extreme key and z", extreme, round(scores[extreme], 4))
            if len(scores) == 2:
                print("both residuals", {key: round(z, 4) for key, z in scores.items()})
        if name == "multiplier":
            train, test = sets
            common = sorted(train.keys() & test.keys())
            strongest = max(common, key=lambda v: abs(train[v]))
            print("held-out paired signs, total, strongest, train, test",
                  sum(train[v]*test[v] > 0 for v in common), len(common),
                  strongest, train[strongest], test[strongest])
    return prefixes, slopes, total


def shuffle(cells, prefixes, total):
    expected = observed = variance = 0
    mixture = []
    for batch in range(20):
        for (j, _, _), (n, a, b, both) in cells.items():
            if j != batch or n == 0:
                continue
            expected += (n-a)*(n-b)/n
            observed += n-a-b+both
            if n > 1:
                variance += (n-a)*(n-b)*a*b/(n*n*(n-1))
        mixture.append(sum(exp((1-exp(-t))*expected-t*observed) for t in (.03, .1, .3, 1))/4)
    print("cell shuffle, expected and observed, SD, max mixture",
          expected, observed, sqrt(variance), max(mixture))
    n, _, _, both = total
    p = both/n
    largest = max((p*r[0]-r[3])/(n-r[0]) for r in prefixes)
    last = prefixes[-1][0]
    var = p*(1-p)*last/((n-1)*(n-last))
    print("permutation max deficit ratio, one-sided bound",
          largest, var/(var+max(0, largest)**2))


def transfer(cells):
    def panel(start, index):
        rates = {}
        for v in q.VS:
            row = combine(data for (j, w, _), data in cells.items()
                          if start <= j < start+10 and v == w)
            rates[v] = row[index], row[0]
        return rates

    def ranks(panel):
        values = {v: F(s, n) for v, (s, n) in panel.items()}
        assert len(set(values.values())) == len(q.VS)
        return sorted(q.VS, key=lambda v: (-values[v], v))

    train = panel(0, 1)
    test = panel(10, 2)
    order, confirmation = ranks(train), ranks(test)
    selected = order[:4]
    hits, size = combine(test[v] for v in selected)
    all_hits, all_size = combine(test.values())
    base = all_hits/all_size
    difference = sum((order.index(v)-confirmation.index(v))**2 for v in q.VS)
    rho = 1-6*difference/(41*(41**2-1))
    shared = sum((s/n-17/17.5)*(test[v][0]/test[v][1]-17.5/18) > 0
                 for v, (s, n) in train.items())
    tail = total = 0
    for group in combinations(q.VS, 4):
        surviving, count = combine(test[v] for v in group)
        tail += surviving*size >= hits*count
        total += 1
    print("transfer top four, test ranks, correlation, signs", selected,
          [confirmation.index(v)+1 for v in selected], rho, shared)
    print("test counts, full, relative yield, permutation tail",
          hits, size, all_hits, all_size, hits/size/base, tail, total, tail/total)
    print("minus 47 train and test, ranks", train[-47], test[-47],
          order.index(-47)+1, confirmation.index(-47)+1)


def frozen_queue(bins, prefixes, slopes):
    _, _, _, batches = fifo.best_plan(bins, 56, .8, 24)
    assert [end for end, _, _ in batches] == ENDS and batches[-1][1] == 2351260
    stress = max(used-floor(row[0]*(17/56)**beta)
                 for (_, used, _), row, beta in zip(batches, prefixes, slopes))
    print("transport stress", max(stress, 0))
    fresh = [0]*512
    for end, row in zip(ENDS, prefixes):
        fresh[end-1] = row[3]
    def score(used):
        end, _, cap = batches[-1]
        queue = batches[:-1]+[(end, used, cap)]
        return fifo.probability(fresh, queue, 56, D(".9")*18/17)[0]
    time = fifo.timing(batches, 56, .8, 24)[0]
    end, used, bound = batches[-1]
    per_slot = (4*q.last(end-1)-1)*fifo.prices(24)[0]+fifo.HANDOFF
    attainable = min(bound, used+floor((137839-time)*q.YEAR/per_slot))
    assert fifo.timing(batches[:-1]+[(end, attainable, bound)], 56, .8, 24)[0] <= 137839
    print("updated score, ceiling slots, score at time limit", score(used), attainable, score(attainable))
    return batches


def calendar(batches, nanos):
    primary, fixed = fifo.prices(24)
    x = 2**56
    count = ceil(x/(D(x).ln()-D("1.1")))
    cpu = gpu = D(0)
    previous = 0
    for (end, used, _), ns in zip(batches, nanos, strict=True):
        cpu += (5*x+D(str(ns))*count)/10**9
        gpu = max(cpu, gpu)+(used-previous)*(4*q.last(end-1)-1)*primary
        previous = used
    return (gpu+fixed+previous*fifo.HANDOFF)/q.YEAR


def clocks(timings, batches):
    lengths = [(b-a)*q.BIN for a, b in zip([0]+ENDS, ENDS)]
    budget = [10000+.8*n for n in lengths]
    assert abs(calendar(batches, budget)-D("137362.432354")) < D(".000001")
    scalar = [10000+2.5*n for n in lengths]
    print("scalar price calendar", round(calendar(batches, scalar), 4))
    small = [row for row in timings if row[0] <= FINISH]
    print("positive timing controls", [(row[0], row[2]) for row in small])
    assert len(small) == 2 and all(row[2] for row in small)
    for k in (55, 56):
        group = [row for row in timings if row[0].bit_length() == k]
        assert len(group) == 24
        segments = [row[6:] for row in group]
        medians = list(map(median, zip(*segments)))
        maxima = list(map(max, zip(*segments)))
        print("bits, strikes, scalar/whole/split median ns", k, sum(row[2] for row in group)//3,
              median(row[4] for row in group), median(row[5] for row in group),
              median(map(sum, segments)))
        print("split penalty, scalar speedup",
              median(sum(row[6:])/row[5] for row in group), median(row[4]/sum(row[6:]) for row in group))
        for name, observed in (("median", medians), ("max", maxima)):
            prices = [actual/target for actual, target in zip(observed, budget)]
            print(name, "first ns, max ratio and batch, misses, years", observed[0],
                  max(prices), prices.index(max(prices))+1, sum(r > 1 for r in prices),
                  round(calendar(batches, observed), 4),
                  "plus 10 us", round(calendar(batches, [ns+10000 for ns in observed]), 4))


def replay(output):
    cells, timings, bins = parse(output)
    prefixes, slopes, total = analyze(cells)
    shuffle(cells, prefixes, total)
    transfer(cells)
    batches = frozen_queue(bins, prefixes, slopes)
    clocks(timings, batches)
    return bins


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        replay(measure())

