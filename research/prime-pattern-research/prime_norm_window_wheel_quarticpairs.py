"""Exact coincidence counts and a fixed-marginal limit on discovery gains."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import combinations
from math import comb, prod

from prime_norm_window_wheel_quartictransfer import generate, labels, q


def coefficient(weights, degree):
    terms = [1]+[0]*degree
    for seen, weight in enumerate(weights, 1):
        for i in range(min(seen, degree), 0, -1):
            terms[i] += terms[i-1]*weight
    return terms[degree]


def toy():
    groups = [[3, 1], [], [2], [4, 7, 5]]
    entries = [(a, w) for a, g in enumerate(groups) for w in g]
    for size in range(len(entries)+1):
        totals = Counter()
        for sample in combinations(entries, size):
            totals[len({a for a, w in sample}) == size] += prod(w for a, w in sample)
        assert coefficient([sum(g) for g in groups], size) == totals[True]
        assert coefficient([w for a, w in entries], size) == sum(totals.values())


def census(groups, arm):
    truth, _ = labels(groups, arm)
    hits = [(a, [v for _, v, _, _ in g if truth[a, v]]) for a, g in groups]
    counts = [len(g) for _, g in groups]
    k = sum(truth.values())
    n = sum(counts)
    pairs = sum(comb(len(vs), 2) for _, vs in hits)
    expected = sum(comb(m, 2) for m in counts)*comb(k, 2)/comb(n, 2)
    balanced, extra = divmod(n, len(groups))
    numerator = coefficient(counts, k)
    envelope = coefficient([balanced+int(i < extra) for i in range(len(groups))], k)
    assert numerator <= envelope
    odds = []
    for a, g in groups:
        p = 17*q.EULER/(4*a+1)
        odds.append([p/(1-p)]*len(g))
    weighted = coefficient([sum(g) for g in odds], k)
    weighted /= coefficient([w for g in odds for w in g], k)
    print(arm, "multiplicities", sorted(Counter(len(vs) for _, vs in hits).items()))
    print("pairs observed, expected, first example", pairs, expected,
          next((entry for entry in hits if len(entry[1]) > 1), None))
    print("uniform, upper, TF17", numerator/comb(n, k), envelope/comb(n, k),
          float(weighted))


def ceiling():
    p = 56*q.EULER/(4*q.START+1)
    slots = 2_351_260
    width = len(q.VS)
    gain = slots*(width-1)*p*p/2
    ratio = -(1-width*p).ln()/(width*p)
    print("maximum p, probability gain, hazard ratio", p, gain, ratio)
    low = 56*q.EULER/(4*(q.END-1)+1)
    saved = (ratio-1)*slots*p/low
    print("equivalent additional full slots bounded by", saved)
    assert saved < slots/100


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 42
        toy()
        training, held, _ = generate()
        census(training, "train")
        census(held, "held")
        ceiling()
