"""Diagnostic distribution of the exact budget after independent thinning."""

from collections import Counter
from functools import cache
from math import ceil, comb, exp, fsum, log

from quadratic_line_radius_strip_singular_grid_cmcapacity import H, UPPER, shapes
from quadratic_line_radius_strip_singular_grid_cmbulk import FIB
from quadratic_line_radius_strip_singular_grid_cmwheel import merge


def normalized(slots):
    return tuple(x-slots[0] for x in slots) if slots else ()


def distribution(p, cap):
    @cache
    def visit(slots):
        if not slots:
            return ((0, 1.),)
        if len(slots) == 1:
            return ((0, 1-p), (1, p))
        left = visit(normalized([x//2 for x in slots if x % 2 == 0]))
        right = visit(normalized([x//2 for x in slots if x % 2 == 1]))
        mass = Counter()
        for x, a in left:
            for y, b in right:
                state = cap+1 if x+y > cap else merge(x, y)
                mass[state] += a*b
        assert abs(fsum(mass.values())-1) < 5e-12
        return tuple(mass.items())

    return visit


def direct(slots, p):
    n = len(slots)
    cuts = {sum(1 << i for i, x in enumerate(slots) if x % m == a)
            for m in (2, 4, 8, 16, 32) for a in range(m)}

    @cache
    def cost(word):
        if word.bit_count() <= 1:
            return 0
        return 1+min(max(cost(word & c), cost(word & ~c))
                     for c in cuts if 0 < word & c < word)

    depth = Counter()
    for word in range(1 << n):
        size = word.bit_count()
        depth[cost(word)] += p**size*(1-p)**(n-size)
    for k in range(5):
        observed = dict(distribution(p, 1 << k)(normalized(slots)))
        expected = fsum(x for j, x in depth.items() if j > k)
        assert abs(observed.get((1 << k)+1, 0)-expected) < 1e-12
    return 1 << n


def binomial(n, k, p):
    return fsum(comb(n, j)*p**j*(1-p)**(n-j) for j in range(k, n+1))


def diagnostic(gap, p, seven=False):
    cap = 1 << (gap+1)
    visit = distribution(p*7/5 if seven else p, cap)
    totals = []
    for lag in (22, 21, 20):
        expected = count = universal = 0.
        for row, multiplicity in shapes(lag, lag-gap).items():
            if seven:
                delta = 1 << (2*gap+7)
                jump = next(x for x in range(7) if (x*x-delta) % 7 == 0)
                lists = [tuple(x for x in row if (x-a) % 7 not in (0, jump))
                         for a in range(7)]
            else:
                lists = [row]
            for slots in lists:
                weight = multiplicity/len(lists)
                failure = dict(visit(normalized(slots))).get(cap+1, 0.)
                expected += weight*failure
                if lag == 22:
                    rate = p*7/5 if seven else p
                    count += weight*binomial(len(slots), cap+1, rate)
                    universal += weight*binomial(len(slots), FIB[gap+1], rate)
        if lag == 22:
            assert count <= expected*(1+1e-10) <= universal*(1+1e-9)
            print("Gap, rate, 7, count / exact / universal", gap, p, seven,
                  *(format(x, ".8g") for x in (count, expected, universal)))
        totals.append(expected)
    return totals


def weighted(bounds):
    loss = 0.
    weight = 1.
    for i, lag in enumerate((22, 22, 22, 21, 20, 20)):
        if i == 1:
            loss += weight*.008393228
        if i >= 2:
            loss += weight*bounds[22-lag]
        n = {22: 28471879, 21: 14235939, 20: 7117969}[lag]
        p = .95*3.6999*n/(H*log(2))-1.05*UPPER**2*(n*n+3*n/.0665848**2)*(1+3e-12)
        weight *= 1-p
    return loss


def intermediate():
    for cutoff in (36, 38, 40):
        correction = exp(12*2.072/(8192*26*log(2)))
        rate = ceil(1e6*.115274*26/cutoff*correction)/1e6
        for gap in (5, 6, 7):
            loss = weighted(diagnostic(gap, rate))
            print("Cutoff, gap, loss", cutoff, gap, loss)
            if cutoff == 40 and gap >= 6:
                print("With exact seven", weighted(diagnostic(gap, rate, True)))


if __name__ == "__main__":
    first = direct(tuple(range(12)), .0666197)
    other = direct((-17, -13, -12, -8, -7, -3, -2, 0, 3, 7, 8, 10), .0666197)
    print("Exhaustive lists", first+other)
    costs = []
    for gap in range(2, 8):
        loss = weighted(diagnostic(gap, .0666197))
        costs.append((loss, gap))
        print("Weighted loss including second group", loss)
    loss, gap = min(costs)
    if loss < .01262313:
        for rate, seven in ((.0938, False), (.0666197, True)):
            print("Sensitivity loss", weighted(diagnostic(gap, rate, seven)))
    intermediate()
    print("Merge cache", merge.cache_info())
