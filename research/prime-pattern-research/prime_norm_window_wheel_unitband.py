"""Conditional strike hazards on a disjoint prime band, with matched prices."""

from collections import Counter
from decimal import Decimal as D, localcontext
from math import gcd
from pathlib import Path
from random import Random
from subprocess import run

from flint import fmpz

import prime_norm_window_wheel_unitsieve as prior
from prime_norm_window_wheel_narrowfold import primes_to
from prime_norm_window_wheel_unitfold import lucas
from prime_norm_window_wheel_unitsieve import BINS, END, KS, R, WEIGHTS


def conditions(p):
    if p % 5 in (2, 3):
        return 0, 0
    delta = int(fmpz(5).sqrtmod(p))
    t = ((1+delta)*pow(2, -1, p)) % p
    assert (t*t-t-1) % p == 0
    if p % 8 in (3, 7):
        return delta, int(p % 8 == 3)
    square = pow(t, (p-1)//2, p)
    if p % 8 == 5:
        return delta, 2*int(square == 1)
    fourth = pow(2, (p-1)//4, p)
    return delta, int(square == fourth)+2*int(square == 1)


def inputs():
    primes = primes_to(1 << 18)
    extra = [p for p in primes if p > 1 << 17]
    data = [f"{k} {wt}" for k, wt in zip(KS, WEIGHTS)]
    rng = Random(20261220350)
    queries = [(0, R), (len(KS)-1, END-1), (2, R+1), (233, END-2)]
    queries += [(rng.randrange(len(KS)), rng.randrange(R, END)) for _ in range(128)]
    data += [str(len(queries))]+[f"{i} {r-R}" for i, r in queries]
    classes = Counter()
    misses = D(1)
    for p in extra:
        delta, allowed = conditions(p)
        data.append(f"{p} {delta} {allowed}")
        classes[p % 8, bool(delta), allowed] += 1
        classes["primes", p % 8] += 1
        if delta:
            classes["split"] += 1
            classes["period"] += p-1
            if not allowed:
                classes["skip"] += 1
                classes["steps"] += p-1
                if p % 8 == 1:
                    classes["fourth"] += 1
                    classes["fourth steps"] += p-1
        misses *= 1-D(1)/p
    print("prime classes", dict(classes))
    print("band, conventional hazard", len(extra), float(1-misses))
    return data, queries, primes, 1-misses


def check(r, k, primes):
    if r%4 == 0 or gcd(r, k//2) != 1:
        return 0
    u = lucas(k)
    for p in primes:
        x = pow(2, r, p)
        if (x*x+(u % p)*x+1) % p == 0:
            return 0 if p <= 1 << 17 else 64
    return 192


def census(data, queries, primes):
    result = run([str(Path("/tmp") / Path(__file__).stem)], input="\n".join(data)+"\n",
                 text=True, capture_output=True, check=True, timeout=22)
    groups = {}
    rows = {6: [], 7: []}
    hits = []
    flags = []
    for line in result.stdout.splitlines():
        kind, *values = line.split()
        values = list(map(int, values))
        if kind == "hit":
            p, r, k, g = values
            x = pow(2, r, p)
            u = lucas(k)
            assert (x*x+u*x+1) % p == 0 and ((u*u-4) % p == 0) == bool(g)
            assert check(r, k, primes) == 64
            hits.append((p, r, k, g))
        elif kind == "probe":
            flags.append(values[0])
        elif kind == "group":
            i, j, *counts = values
            groups[i, j] = counts
        else:
            s = int(kind)
            j, *counts = values
            assert len(rows[s]) == j and len(counts) == 4
            rows[s].append(counts)
    assert len(groups) == 48 and all(len(v) == BINS for v in rows.values())
    assert flags == [check(r, KS[i], primes) for i, r in queries]
    print("checks", Counter(flags), "witnesses", hits)
    assert tuple(map(sum, zip(*rows[6]))) == (6064383, 13205368, 6064598, 18061855533)
    for a, b in zip(rows[6], rows[7]):
        assert all(x >= y for x, y in zip(a, b))
    for j in range(3):
        totals = list(map(sum, zip(*(groups[i, j] for i in range(16)))))
        n, ordinary, content, overlap = totals
        assert n == sum(row[j] for row in rows[6])
        assert n-ordinary-content+overlap == sum(row[j] for row in rows[7])
    return groups, rows


def hazard(groups, reference):
    for classes in ((0,), (2,), (0, 2), (1,), (0, 1, 2)):
        block = [list(map(sum, zip(*(groups[i, j] for j in classes)))) for i in range(16)]
        n, a, b, both = map(sum, zip(*block))
        h = D(a+b-both)/n
        rates = [(x+y-z)/m for m, x, y, z in block]
        print("groups, n, ordinary, content, overlap, survivors", classes, n, a, b,
              both, n-a-b+both)
        print("hazard, relative error %, adjusted, block range", float(h),
              float(100*(h/reference-1)), (a-both)/(n-b), min(rates), max(rates))


def calendar(rows):
    odds = prior.score(rows[7], [0]*BINS, D(18)/17)
    j = next(i for i, prob in enumerate(odds) if prob >= D(".5"))
    print("TF18 whole panel, stop bin, last r, before, after", float(odds[-1]), j,
          prior.last(j), float(odds[j-1]), float(odds[j]))
    a, b = (prior.calendar(rows, j, d) for d in (17, 18))
    print("saved %, speed, full TF18 counts", float(100*(1-b/a)), float(a/b),
          tuple(map(sum, zip(*rows[7]))))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 42
        data, queries, primes, reference = inputs()
        groups, rows = census(data, queries, primes)
        hazard(groups, reference)
        calendar(rows)
