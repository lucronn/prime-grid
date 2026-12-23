"""Actual multiplier exposures, two consecutive bands and equal-bin prices."""

from collections import Counter
from decimal import Decimal as D, localcontext
from math import gcd
from pathlib import Path
from random import Random
from subprocess import run

from flint import fmpz

from prime_norm_window_wheel_narrowfold import primes_to
from prime_norm_window_wheel_unitfold import lucas
from prime_norm_window_wheel_unitlaw import laws, orders
import prime_norm_window_wheel_unitsieve as prior
from prime_norm_window_wheel_unitsieve import BINS, END, KS, R, WEIGHTS


FORECASTS = [
    (.0542897816, .0533118468, .0523654492, .0537796262,
     .0528031263, .0520266603, .0497646441, .0514024505),
    (.0512545490, .0513192170, .0477003123, .0471631191,
     .0500957180, .0518593765, .0513652787, .0498651205),
]
PARITY = [(.0535572499335, .0518037508735), (.0500031241642, .0508562144657)]


def row(p):
    split, d, e = orders(p)
    left, right = laws(p)
    square = 0
    if split:
        t = ((1+int(fmpz(5).sqrtmod(p)))*pow(2, -1, p)) % p
        square = t*t % p
        assert (square*square-3*square+1) % p == 0
    a, b = left[5:7]
    three = 1 if a > b else 2 if a == b and a else 0
    possible = [int(bool(law[2] or law[4])) for law in (left, right)]
    return " ".join(map(str, (p, d, e, square, left[-1], right[-1], *possible, three)))


def direct(i, r, primes):
    k = KS[i]
    if r % 4 == 0 or gcd(r, k//2) > 1:
        return 0
    u = lucas(k)
    for p in primes:
        x = pow(2, r, p)
        if (x*x+x*(u % p)+1) % p == 0:
            return 0 if p < 1 << 17 else 64 if p < 1 << 18 else 192
    return 448


def census():
    rng = Random(20261220352)
    probes = [(0, R), (2, END-1), (682, R+1), (2, END-2)]
    probes += [(rng.randrange(len(KS)), rng.randrange(R, END)) for _ in range(96)]
    for r, k in ((166365926, 1150), (166172167, 2222), (166178370, 2222)):
        probes.append((KS.index(k), r))
    grid = [(i, r) for r in range(R+1, R+49) for i, k in enumerate(KS) if k <= 130]
    assert len(grid) == 1056
    primes = primes_to(1 << 19)
    controls = primes_to(127)[3:]+[241, 449]
    data = [f"{k} {weight}" for k, weight in zip(KS, WEIGHTS)]
    data += [str(len(probes)+len(grid))]+[f"{i} {r-R}" for i, r in probes+grid]
    data += [row(p) for p in controls]
    data += [row(p) for p in primes if p > 1 << 17]
    result = run([str(Path("/tmp") / Path(__file__).stem)], input="\n".join(data)+"\n",
                 text=True, capture_output=True, timeout=25)
    if result.returncode:
        print(result.stderr)
        result.check_returncode()
    bins = {s: [] for s in (6, 7, 8)}
    cells, flags, work = [], [], []
    for line in result.stdout.splitlines():
        tag, *items = line.split()
        if tag == "probe":
            flags.append(int(items[0]))
        elif tag == "validated":
            assert int(items[0]) == len(controls)
        elif tag == "cell":
            assert int(items[0]) == len(cells) % 8
            cells.append((int(items[1]), int(items[2]), float(items[3]), float(items[4])))
        elif tag == "work":
            work.append(tuple(map(int, items)))
        else:
            values = list(map(int, items))
            assert values[0] == len(bins[int(tag)])
            bins[int(tag)].append(values[1:])
    assert len(cells) == 16 and all(len(v) == BINS for v in bins.values())
    checks, subset = flags[:len(probes)], flags[len(probes):]
    assert checks == [direct(i, r, primes) for i, r in probes]
    assert Counter(subset) == {0: 915, 64: 8, 192: 6, 448: 127}
    witnesses = {(r, KS[i]) for (i, r), flag in zip(grid, subset) if flag == 192}
    first = [(R+2, 106, 278489), (R+10, 10, 325901), (R+39, 118, 366419),
             (R+17, 106, 373969), (R+11, 122, 420569), (R+34, 2, 474049)]
    assert witnesses == {(r, k) for r, k, _ in first}
    for r, k, p in first:
        u = lucas(k)
        assert next(q for q in primes if (pow(2, 2*r, q)+u*pow(2, r, q)+1) % q == 0) == p
    print("controls, probes, independent grid, work", len(controls), Counter(checks),
          Counter(subset), work)
    for s, rows in bins.items():
        totals = tuple(map(sum, zip(*rows)))
        print("TF", s+11, totals, sum(totals[:3]))
        if s == 6:
            assert totals == (6064383, 13205368, 6064598, 18061855533)
        if s == 7:
            assert totals == (5743104, 12542667, 5744548, 17132397819)
        if s > 6:
            assert all(x <= y for row, prev in zip(rows, bins[s-1]) for x, y in zip(row, prev))
    for i in range(8):
        assert cells[i][1] == cells[8+i][0]
    return bins, cells


def evaluate(low, rows):
    observed = []
    baseline = []
    predictions = []
    for c, (n, n2, broad, detailed) in enumerate(rows):
        hits = n-n2
        observed.append(hits)
        baseline.append(FORECASTS[low][c]*n)
        predictions.append(detailed)
        print("cell", c, n, n2, *(round(x, 7) for x in (hits/n, detailed/n,
              100*(baseline[-1]/hits-1), 100*(detailed/hits-1))))
    for parity in (0, 1):
        group = rows[4*parity:4*parity+4]
        n, n2, broad, conditional = map(sum, zip(*group))
        rate = (n-n2)/n
        values = [PARITY[low][parity], broad/n, conditional/n]
        print("parity", parity, rate, values, "relative errors %",
              *(round(100*(x/rate-1), 5) for x in values))
    exposures = sum(row[0] for row in rows)
    for prediction in (baseline, predictions):
        error = sum(abs(a-b) for a, b in zip(prediction, observed))
        print("exposure-weighted absolute error, relative to all hits",
              error/exposures, error/sum(observed))


def price(bins):
    values = prior.score(bins[8], [0]*BINS, D(19)/17)
    end = next(i for i, value in enumerate(values) if value >= D(".5"))
    print("whole, bin, r, previous, score", float(values[-1]), end, prior.last(end),
          float(values[end-1]), float(values[end]))
    earlier, later = [prior.calendar(bins, end, d) for d in (18, 19)]
    print("saving %, speed", float(100*(1-later/earlier)), float(earlier/later))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 42
        bins, cells = census()
        for index in (0, 1):
            evaluate(index, cells[8*index:8*index+8])
        price(bins)
