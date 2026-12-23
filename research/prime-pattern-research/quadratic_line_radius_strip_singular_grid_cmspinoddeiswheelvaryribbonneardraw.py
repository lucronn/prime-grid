"""Exact controls and density sensitivity for the independent high-bit blocks."""

from collections import Counter
from decimal import Decimal as Dec, getcontext
from fractions import Fraction
from itertools import combinations, product
from math import comb
from random import Random


def address_checks():
    for width in (4, 8):
        modulus = 4*width
        seeds = list(product(range(modulus), repeat=2))
        rows = [tuple((a+i*c) % modulus//4 for i in range(4)) for a, c in seeds]
        for i in range(4):
            assert len(set(Counter(row[i] for row in rows).values())) == 1
        for i, j in combinations(range(4), 2):
            pairs = Counter((row[i], row[j]) for row in rows)
            assert len(pairs) == width**2 and set(pairs.values()) == {16}
        bad = Counter((a % width, (a+2*c) % width) for a, c in seeds)
        assert len(bad) < width**2
        distinct = reused = sharp = 0
        for mask in range(1 << width):
            count = mask.bit_count()
            hist = Counter(sum((mask >> u) & 1 for u in row) for row in rows)
            p = Fraction(count, width)
            size = len(seeds)
            assert sum(j*v for j, v in hist.items()) == 4*p*size
            assert sum(j*(j-1)*v for j, v in hist.items()) == 12*p*p*size
            true = Fraction(2*hist[0]*(hist[1]+hist[2])+hist[1]**2, size**2)
            distinct += any(hist[j] != size*comb(4, j)*p**j*(1-p)**(4-j) for j in range(5))
            reused += true != Fraction(hist[1], size)
            if 4*p <= Fraction(4, 5):
                assert true >= balanced(8, 2, p)
                sharp += 1
        assert distinct and reused
        print("domain, seeds, missing pairs, nonbinomial masks, reused changes, bounded masks",
              width, len(seeds), width**2-len(bad), distinct, reused, sharp)
        mask_polynomial(width, seeds, rows)


def mask_polynomial(width, seeds, rows):
    # Coefficient of each w^i in the characteristic-two mask, as bits of x.
    modulus = 4*width
    wrong = 0
    for (a, c), row in zip(seeds, rows):
        for i, expected in enumerate(row):
            poly = 0
            for j in range(width):
                if comb(a+i*c, 4*j) % 2:
                    poly ^= sum((comb(j, s) % 2) << s for s in range(j+1))
            assert poly == 1 << expected
            wrong += poly != 1 << ((a+i*c) % width)
    assert wrong
    print("mask coefficients, low-bit errors", len(rows)*4, wrong)


def jacobi():
    # Tiny p=4, b*=5 and 0<=u<8. Multiply the three factors over F_2.
    step, beta, h0 = 16, -5, 1
    cap = step*8**2+beta*8
    support = {(h0, 0)}
    m = 1
    while (2*m-1)*step-abs(beta) <= cap:
        for x, weight in ((0, 2*m*step), (-1, (2*m-1)*step+beta),
                          (1, (2*m-1)*step-beta)):
            support ^= {(i+x, j+weight) for i, j in support if j+weight <= cap}
        m += 1
    expected = {(h0-h, step*h*h+beta*h) for h in range(-8, 9) if step*h*h+beta*h <= cap}
    assert support == expected
    for u in range(8):
        value, = (j for i, j in support if i == -u)
        assert (1-step)**2-2+36*step*value == (1+step*(5+6*u))**2-2
    print("Jacobi", len(support), "terms, last degree", cap)


def extremes(n, p):
    mean, second = n*p, n*(n-1)*p**2
    laws = set()
    for support in combinations(range(n+1), 3):
        masses = [Fraction(0)]*3
        for i in support:
            j, k = (v for v in support if v != i)
            weight = (second+(1-j-k)*mean+j*k)/((i-j)*(i-k))
            if weight < 0:
                break
            if i <= 2:
                masses[i] = weight
        else:
            laws.add(tuple(masses))
    return laws


def extreme_checks():
    pairs = menus = 0
    for small, large in ((2, 2), (3, 4), (5, 5), (6, 8), (11, 12)):
        for value in (1, 4, 6, 8):
            p = Fraction(value, 10*large)
            a, b = extremes(small, p), extremes(large, p)
            worst = min(u*(y+z)+x*(v+w)+v*y for (u,v,w), (x,y,z) in product(a, b))
            assert worst == success([small, large], p)
            pairs += len(a)*len(b)
            menus += 1
    print("extreme menus and marginal pairs", menus, pairs)


def physical_controls():
    rng = Random(20261219)
    mod = 1 << 2065
    seed_bits = 0
    checks = 0
    for n in (1 << 25, (1 << 25)-1):
        a, c = rng.randrange(mod), rng.randrange(mod)
        seed_bits += 2*2065
        prev_i, state = 0, a
        for i in (0, 1, 2, 3, n//2, n-2, n-1):
            state = (state+(i-prev_i)*c) % mod
            prev_i = i
            u = state >> 25
            assert u == ((a+i*c) >> 25) % (1 << 2040)
            assert (a+i*c) % mod == u*(1 << 25)+(a+i*c) % (1 << 25)
            assert 0 <= u < 1 << 2040
            checks += 1
    print("actual addresses, seed bits, high bytes", checks, seed_bits, 255*((1 << 26)-1))


def masses(n, p):
    mean, second = n*p, n*(n-1)*p*p
    return 1-mean+second/2, mean-second, second/2


def success(sizes, low, high=None):
    # Componentwise lower endpoints valid throughout means <=.8.
    if high is None:
        high = low
    q0, q1, q2 = 1, 0, 0
    for n in sizes:
        left, right = masses(n, low), masses(n, high)
        a, b, c = right[0], min(left[1], right[1]), left[2]
        q0, q1, q2 = q0*a, q1*a+q0*b, q2*a+q1*b+q0*c
    return q1+q2


def lengths(total, blocks):
    size, rem = divmod(total, blocks)
    return [size+1]*rem+[size]*(blocks-rem)


def balanced(total, blocks, low, high=None):
    return success(lengths(total, blocks), low, high)


def first_count(fn, limit):
    left, right = 0, limit
    assert fn(left) < Dec(".502002") < fn(right)
    while right-left > 1:
        mid = (right+left)//2
        if fn(mid) > Dec(".502002"):
            right = mid
        else:
            left = mid
    assert fn(left) <= Dec(".502002") < fn(right)
    return right


def prices():
    getcontext().prec = 52
    total = (1 << 26)-1
    height = 332192808
    low = Dec("3.6999")/(height*Dec(2).ln())
    high = Dec("3.7003")/((height-1)*Dec(2).ln())
    print("density", low, high, "mean", low*total, high*total)
    assert Dec("1.0783") < low*total < high*total < Dec("1.0785")
    rates = (Dec(".84"), Dec("1.59"), low*total, high*total)
    for mean in rates:
        p = mean/total
        n, m = lengths(total, 2)
        bound = mean-mean**2/2+mean*p/2+n*(n-1)*m*(m-1)*p**4/2
        assert abs(balanced(total, 2, p)-bound) < Dec("1e-49")
        print("two blocks, mean and net", float(mean), float(bound-Dec(".002002")))
    for split in (50, 60, 70):
        n = total*split//100
        assert n*high < Dec(".8")
        print("split, raw lower endpoint", split, float(success([n, total-n], low)))
    # In a single pairwise block, a {0,2,3} law matches both moments here.
    mean, second = total*low, total*(total-1)*low**2
    two, three = mean-second/2, (second-mean)/3
    assert min(two, three, 1-two-three) > 0
    print("one block adversary", float(two))
    cap = int(Dec(".86")/low)
    for blocks in (2, 3, 4, 8, 16, 32, 64):
        cost = lambda n: balanced(n, blocks, low)
        count = first_count(cost, cap)
        assert count*high < 1 and count < total
        if blocks >= 3:
            assert max(lengths(total, blocks))*high < Dec(".36")
        raw = balanced(total, blocks, low, high)
        print("blocks, full net, slots, crossing before/after, seconds per slot", blocks,
              float(raw-Dec(".002002")), count, float(cost(count-1)), float(cost(count)),
              *(round(s/count, 7) for s in (19939617, 20604029)))
    independent = lambda n: n*low*(1-low)**(n-1)+comb(n, 2)*low**2*(1-low)**(n-2)
    print("binomial threshold", first_count(independent, cap))


if __name__ == "__main__":
    prices()
    physical_controls()
    extreme_checks()
    address_checks()
    jacobi()
