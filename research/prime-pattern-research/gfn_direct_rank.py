"""A 15-test budget for arbitrary rankings of distinct shift-eight GFN survivors."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb, expm1, log1p
from struct import pack

import gfn_class_screen as screen
import gfn_clipped_pool as pool
import gfn_doubled_order as grid
import gfn_noisy_classes as classes
import gfn_window_replay as replay
from gfn_bases import YEAR


QUOTA = 15
LIMIT = 49


def retry_test():
    rate = Fraction(pool.ONE)
    lower, upper = Fraction(6203, 10**6), Fraction(6204, 10**6)
    assert lower < rate-rate**2/2 < rate-rate**2/2+rate**3/6 < upper

    def mass(n, j, p):
        return comb(n, j)*p**j*(1-p)**(n-j)

    n = QUOTA*318+LIMIT
    j = LIMIT+1
    leading = mass(n, j, upper)
    ratio = (n-j)*upper/((j+1)*(1-upper))
    risk = leading/(1-ratio)
    failed = sum(mass(n-1, i, lower) for i in range(LIMIT, LIMIT+3))
    overload = n*(max(rate**3/6, Fraction(pool.TWO)**2/2)+upper**8)
    assert max(overload, risk) < Fraction(pool.RISK) < failed
    print("Attempts, leading mass, ratio, upper, previous lower, overload",
          n, *map(float, (leading, ratio, risk, failed, overload)))


def schedule():
    with redirect_stdout(None):
        initial, retry, _, _, old, _, terminal = grid.prices()
    mixed, plain = D(".005390360982187437"), D(".005554901164078655")
    boundary = 683*D(".019006243")+684*D(".004154600")
    base = initial-old+318*boundary+grid.MIXED*mixed+grid.PLAIN*plain
    premium = (plain-mixed)*grid.L
    fee = retry+D("1.05")*boundary
    fixed = 10800+LIMIT*fee

    def window(a):
        units = replay.ROWS+(grid.MIXED-a*grid.L+replay.WIDTH-1)//replay.WIDTH
        return 8225+D("1.10")*((grid.MIXED+grid.PLAIN)*replay.SQUARE+
                              units*replay.PRODUCT+3*terminal)

    step = 1 << 21
    first = (grid.LOW+step-1)//step*step
    sparse = [d for d in range(first, grid.HIGH+1, step) if d % 3]
    assert sha256(b"".join(pack("<I", d) for d in sparse)).hexdigest() == (
        "5285c27e101e1dbcf6c797d997c4531cf891848834aa08130299c4df948a9b6d")
    assert 300*grid.L*10 > 7*grid.HIGH and screen.order.length(grid.HIGH) == grid.MIXED
    rows = [((d & -d).bit_length()-1, (grid.HIGH-d)//300) for d in sparse]
    assert sorted(a for a, _ in rows if a > 25) == [26, 27, 28]
    assert all(gap <= grid.MIXED-screen.order.length(d)
               for d, (_, gap) in zip(sparse, rows, strict=True))
    early = fixed+(QUOTA-1)*(base+28*premium)+window(0)
    final = []
    for m in range(29):
        choices = [(min(20, m), 0)]*QUOTA+[row for row in rows if row[0] <= m]
        costs = sorted(((a*premium-g*mixed, a, g) for a, g in choices), reverse=True)[:QUOTA]
        extra, valuation, gaps = (sum(column) for column in zip(*costs, strict=True))
        total = fixed+QUOTA*base+extra+window(m)
        final.append((total, m, valuation, gaps))
    worst, at, valuation, gaps = max(final)
    saved = (pool.retry_limit(QUOTA)-LIMIT)*fee
    assert early < worst < worst+saved < YEAR
    print("Sparse, worst m, valuation sum and gap", len(sparse), at, valuation, gaps)
    print("Primary, increment, retry, early, final, spare, spare with 53, saved",
          *(round(x, 10) for x in (base, premium, fee, early, worst, YEAR-worst,
                                   YEAR-worst-saved, saved)))


def below(d, keep, k):
    return sum(comb(d, i)*keep**i*(1-keep)**(d-i) for i in range(min(k, d+1)))


def controls():
    states = paths = 0
    for n in range(1, 8):
        for labels in product((0, 1), repeat=n):
            m = sum(labels)
            inv = sum(sum(labels[j+1:]) for j in range(n) if not labels[j])
            d = labels.index(1) if m else 0
            assert d <= inv
            for k in range(1, min(n, 3)+1):
                for limit in range(k, n+1):
                    hits = 0
                    for mask in product((0, 1), repeat=n-m):
                        it = iter(mask)
                        order = [i for i, flag in enumerate(labels) if flag or next(it)]
                        chosen = [i for i in order if i < limit][:k]
                        first = [i for i in chosen if labels[i]][:1]
                        marked = sum(i in first for i in range(n) if labels[i])
                        assert marked == int(any(labels[i] for i in chosen))
                        hits += marked
                        paths += 1
                    expected = below(d, Fraction(1, 2), k) if m and d < limit else 0
                    assert hits == expected*2**(n-m)
                    states += 1
    print("Rank cases and complete survivor paths", states, paths)


def requirements():
    sizes, counts = classes.frequencies()
    n = int(sizes @ counts)
    for rate in (1., .99):
        p = rate*classes.RATE*32*grid.LIVE/n
        mean = p*n
        occupied = -expm1(n*log1p(-p))
        target = screen.GOAL
        first = target/mean
        sufficient = 1-(occupied-target)/mean
        print("Density, expected, occupied, marker thresholds", rate, mean, occupied, first, sufficient)
        assert .05**(1/3) < first < .05**(1/4)
        assert .05**(1/18) < sufficient < .05**(1/19)
        for t in (1., classes.SURVIVAL[46]):
            keep = (t-p)/(1-p)
            # For d >= 32 the failure per rank is at most 1/32.
            c, at = max(((1-below(d, keep, QUOTA))/d, d) for d in range(QUOTA, 32))
            assert c > 1/32
            rank = (occupied-target)/(occupied*c)
            auc = (occupied-target)/(c*n*(n-1)*p*(1-p))
            loss = occupied*below(32, keep, QUOTA)
            print("Survival, c, tight d, conditional mean, pooled AUC loss and 32-cap loss",
                  t, c, at, rank, auc, loss)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the scheduling and finite ranking checks")
    with localcontext() as context:
        context.prec = 60
        retry_test()
        schedule()
        controls()
        requirements()
