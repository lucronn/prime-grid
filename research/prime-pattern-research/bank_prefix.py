"""First-prime prefix budgets, with and without a rough-factor count model."""

from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import ceil, comb

from bank_order import ERROR, rough_counts, rough_mean
from binomial_bounds import RATE, UPPER
from cubic_pivot import TV
from cubic_sign_price import ROOM
from cycle_bit import SQUARE_SECONDS
from eta import BOUND, SUPPLY
from signed_price import SHORT_ERROR, geometric


@cache
def supply(h):
    # A uniform h-subset scales the j-th binomial moment by C(h,j)/C(S,j).
    lower = 0
    for j in range(1, 21):
        if j % 2:
            loss = Q(j*j, 2*(BOUND-j)) if j > 1 else 0
            lower += comb(h, j)*RATE**j*(1-loss)
        else:
            lower -= comb(h, j)*UPPER**j
    return lower


def controls():
    comparisons = 0
    for size in range(1, 21):
        for primes in range(1, size+1):
            denominator = comb(size, primes)
            reach = [denominator-comb(size-i, primes) for i in range(size+1)]
            for h in range(1, size+1):
                for lost in range(h+1):
                    assert h*reach[h-lost] >= (h-lost)*reach[h]
                    comparisons += 1
    # 0 costs one failed call, 1 costs two, 2 denotes a true prime needing two.
    orders = 0
    for labels in product(range(3), repeat=5):
        if 2 not in labels:
            continue
        extra = 1+labels.count(1)
        missed = 0
        for order in permutations(labels):
            first = order.index(2)
            calls = 2+first+order[:first].count(1)
            missed += calls > 5
            orders += 1
        assert 5*missed <= 120*extra
    print("prefix inequalities, call-order comparisons", comparisons, orders)


def original():
    for name, t, rate, error, cap, draw_loss in (
            ("square", 32, Q(1, 2), SHORT_ERROR, Q(2009, 1000), ERROR),
            ("trace", 13, Q(1, 6), TV, Q(121, 100), Q(1, 2**78))):
        mean, second = geometric(rate, t)
        delta = t*error
        for percent in (60, 61, 100):
            h = ceil(Q(SUPPLY*percent, 100))
            slack = h*(cap-mean-t*delta)-t
            assert slack > 0
            variance = h*(second-mean**2+t*t*delta)+3*h*h*t*t*delta
            overrun = variance/(variance+slack**2)
            false = h*(rate+error)**t
            chance = supply(h)-overrun-false-draw_loss
            seconds = ROOM*SUPPLY/(h*cap)
            print(name, percent, h, "supply, over, false, lower, seconds, slots",
                  *map(float, (supply(h), overrun, false, chance, seconds)),
                  int(seconds/SQUARE_SECONDS))
            if percent >= 61:
                assert chance > Q(1, 2)


def alternative():
    counts = rough_counts()
    for scale in (1, 2, 10, 100):
        extra = sum(rough_mean(t, counts, scale) for t in range(1, 32))
        false = rough_mean(32, counts, scale)
        first = {}
        for per_mille in (*range(600, 659), 700, 1000):
            h = ceil(Q(SUPPLY*per_mille, 1000))
            base = supply(h)-ERROR
            loose = base-(31+extra)/h-false/2
            sharp = base-Q(31, h)-extra/SUPPLY-false*h/(2*SUPPLY)
            assert sharp >= loose
            for label, lower in (("all", loose), ("subset", sharp)):
                if lower > Q(1, 2) and label not in first:
                    first[label] = per_mille, float(lower), float(ROOM*SUPPLY/h)
            if per_mille in (700, 1000):
                print("A, per mille, all, subset, seconds", scale, per_mille,
                      *map(float, (loose, sharp, ROOM*SUPPLY/h)))
        assert all(600 < first[k][0] <= 658 for k in ("all", "subset"))
        print("A, extra, first clearing", scale, float(31+extra), first)


if __name__ == "__main__":
    controls()
    original()
    alternative()
