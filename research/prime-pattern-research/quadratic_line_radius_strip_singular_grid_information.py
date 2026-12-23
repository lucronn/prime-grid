"""Parity-only null model and short-list thresholds for the powered rows."""

from decimal import Decimal as D, getcontext
from fractions import Fraction
from itertools import product
from math import ceil, prod

getcontext().prec = 64


def model_replay(private):
    width = 2*private+1
    probabilities = []
    for i in range(width):
        p, c = (3, 1) if private == 3 else (2+i % 4, 1+i % 2)
        probabilities.append((16-p-c, c, p))
    sums = [0]*4
    hits = [0]*4
    prior = [0]*4
    for states in product(range(3), repeat=width):
        mass = prod(row[x] for row, x in zip(probabilities, states))
        shared = states[-1] != 0
        left = (shared+sum(x != 0 for x in states[:private])) % 2
        right = (shared+sum(x != 0 for x in states[private:-1])) % 2
        actual = left+2*right
        sums[actual] += mass
        for reply in range(4):
            start = 0 if reply & 1 else private
            other = private-start
            if reply == 0:
                start = 2*private
                other = 0
            second = other if states[start] == 1 or start == 2*private else start+1
            if states[start] == 2 or states[second] == 2:
                prior[reply] += mass
                if reply == actual:
                    hits[reply] += mass
    total = 16**width
    assert sum(sums) == total
    diffs = []
    bias = max(Fraction(abs(2*row[0]-16), 16) for row in probabilities[:-1])
    factor = ((1+bias**(private-2))/(1-bias**(private-2)))**2
    for i in range(4):
        for hit, expected in [(hits[i], prior[i]), (sums[i]-hits[i], total-prior[i])]:
            ratio = Fraction(hit*total, sums[i]*expected)
            assert 1/factor <= ratio <= factor
            diffs.append(abs(ratio-1))
    print("Labels, assignments, largest relative change", width, 3**width, float(max(diffs)))


def dependence():
    # Two surely marked targets. The hidden truth of the first is the observed XOR.
    real = fake = samples = 0
    for u, v, z, coin in product(range(2), repeat=4):
        truth = u ^ v ^ z
        assert sum((u ^ v ^ other) == truth for other in (0, 1)) == 1
        real += (u ^ v ^ z ^ 1 ^ 1) == truth
        fake += coin == truth
        samples += 1
    assert (real, fake) == (samples, samples//2)
    print("Dependent truth, real and simulated hits", real, fake)


def gain(m, n):
    z = 1-2*m
    return (1+z**(n-1))/(1-z**n)


def milestones(m):
    sizes = []
    z = 1-2*m
    for target in (10, 100, 1000, 10_000, 111_000):
        ratio = D(target-1)/(1+target*z)
        n = 1+int(ratio.ln()/z.ln())
        assert gain(m, n) >= target > gain(m, n+1)
        sizes.append(n)
    return sizes


def hit(p, c, n, t, same):
    m = p+c
    if not same:
        return 1-(1-p*gain(m, n))**t
    t = min(n, t)
    z = 1-2*m
    return 1-((1-p)**t-(1-p-2*c)**t*z**(n-t))/(1-z**n)


def direct_controls():
    checks = 0
    for p, c in [(D(".2"), D(0)), (D(".1"), D(".05"))]:
        weights = (1-p-c, c, p)
        for n in range(1, 8):
            odd = [D(0)]*(n+1)
            for values in product(range(3), repeat=n):
                if sum(bool(x) for x in values) % 2:
                    mass = prod(weights[x] for x in values)
                    odd[0] += mass
                    for t in range(1, n+1):
                        if 2 in values[:t]:
                            odd[t] += mass
            for t in range(1, n+1):
                assert abs(odd[t]/odd[0]-hit(p, c, n, t, True)) < D("1e-57")
                checks += 1
    print("Direct odd-list checks", checks)


def single_year(bits, top, a, traffic):
    pbits, zbits = top-a-1, a-2
    for linear in (D(0), D(".001")):
        first = (2*pbits+zbits)*D(".0066899224")+(4*pbits+2*zbits)*linear
        proof = 2*(2*pbits+zbits)*D(".0066899224")+(8*pbits+3*zbits)*linear
        spare = (290-D(traffic))*86400-proof
        count = 1+int(spare/first)
        assert (count-1)*first <= spare < count*first
        print("TF, linear seconds, paid trials, leftover days", bits, linear, count,
              float((spare-(count-1)*first)/86400))
        for height in (332_192_807, top):
            p = D("1.781072417990197985")*bits/height
            caps = []
            for c in (D(0), p/10):
                for same in (True, False):
                    n = max(i for i in range(1, 4*count+1)
                            if hit(p, c, i, count, same) >= D(".5"))
                    assert hit(p, c, n+1, count, same) < D(".5")
                    caps.append(n)
            print("Height, p, list thresholds, half-chance caps", height, float(p), milestones(p), caps)


def codes():
    # Inverse of g(a)+2*g(b): separate even and odd binary positions.
    for s in (15, 16, 17, 18, 24):
        h = 1 << (s-4)
        last = (h-1)//6
        # Below the limit, lower one base-four digit and saturate all later
        # digits. Either of the middle digits contributes one, and 3 gives two.
        candidates = [last]
        place = 1
        while place <= last:
            if (last//place) % 4:
                candidates.append((last//place)*place-1)
            place *= 4
        largest = 0
        for index in candidates:
            height, scale, value = 0, 1, index
            while value:
                height += scale*(value % 4).bit_count()
                value //= 4
                scale *= 2
            largest = max(largest, height)
        block = 2*ceil((largest+1)/4)
        print("Depth, largest code sum, block, repeated count", s, largest, block,
              block*4*(2**(s-3)-1))


if __name__ == "__main__":
    model_replay(3)
    model_replay(4)
    dependence()
    direct_controls()
    print("Provisional prior caps", milestones(1/D(2_231_746)))
    single_year(25, 416_078_889, 139_000_000, "14.348")
    single_year(21, 352_143_029, 117_510_945, ".00636")
    codes()
