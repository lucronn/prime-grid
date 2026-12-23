"""Chebyshev normalization and direct Walsh-square checks at a common reflection length."""

from collections import Counter
from fractions import Fraction as F
from itertools import product

from probe import LO


def chebyshev(degree, x):
    previous, current = 1, x
    for _ in range(1, degree):
        previous, current = current, 2*x*current-previous
    return current


def survival(weight, maximum, degree):
    first = F(maximum+1, maximum-1)
    value = F(maximum+1-2*weight, maximum-1)
    return 1-(chebyshev(degree, value)/chebyshev(degree, first))**2


def bounds():
    slots = 2**24
    assert 3*slots < 222*2**18
    assert 18*222+8 == 2*2002
    assert 2*710+48+2002+27+8-3577 <= -70
    assert 2*2750+48+24+27+2-5823 <= -200
    assert 2*710+48+808+(slots-83_048_426)//2 < -1000
    fixed = 6*F("12.59690")*(1+F(1, 2**64))/(2750*LO)
    base = 6*F("12.59690")*(1+F(1, 2**64))/(710*LO)
    exceptional = F(913+4502+7074+4255, 1_000_000)
    print("fixed quadratic, grid risk, random low degree", float(fixed),
          float(exceptional), float(exceptional+base))
    assert fixed < F(".039652") and exceptional+base < F(".170325")
    for degree, ratio, limit in ((1, 100_000, ".435429"), (2, 20_000, ".378621"),
                                 (4, 4096, ".341367"), (8, 1024, ".357737")):
        order = 111//degree
        retain = survival(1, ratio, order)
        assert 2*degree*order <= 222 and 0 < retain < 1
        cap = exceptional+base/retain
        assert cap < F(limit)
        print("degree, ratio, order, retained, six cap", degree, ratio, order, float(retain), float(cap))
    assert survival(0, 20_000, 55) == 0
    assert survival(20_002, 20_000, 55) < 0
    for index in range(101):
        value = survival(F(1)+F(19_999*index, 100), 20_000, 55)
        assert survival(1, 20_000, 55) <= value <= 1


def fast_transform(values):
    out = list(values)
    gap = 1
    while gap < len(out):
        for start in range(0, len(out), 2*gap):
            for index in range(start, start+gap):
                low, high = out[index], out[index+gap]
                out[index], out[index+gap] = low+high, low-high
        gap *= 2
    return out


def checks():
    stats = Counter()
    for n in (4, 8):
        table = [[(-1)**((i & j).bit_count()) for j in range(n)] for i in range(n)]
        weights = [[] for _ in range(n)]
        for vector in product((1, -1), repeat=n):
            result = fast_transform(vector)
            assert result == [sum(x*y for x, y in zip(row, vector)) for row in table]
            squared = [x*x for x in result]
            assert sum(squared) == n*n
            scaled = sum((1+19_999*(i % 2))*v for i, v in enumerate(squared))
            assert n*n <= scaled <= n*n*20_000
            stats["floor"] += scaled == n*n
            stats["ceiling"] += scaled == n*n*20_000
            stats["one tag"] += max(squared) == n*n
            stats["ties"] += squared.count(max(squared)) > 1
            stats["zero scores"] += squared.count(0)
            stats["vectors"] += 1
            for slot, value in enumerate(squared):
                weights[slot].append(value)
        for row in weights:
            coefficients = fast_transform(row)
            for i, value in enumerate(coefficients):
                assert (value != 0) == (i.bit_count() in (0, 2))
                stats["coefficients"] += 1
    assert all(stats[key] for key in ("one tag", "ties", "floor", "ceiling", "zero scores"))
    print("exact Walsh controls", dict(stats))


if __name__ == "__main__":
    bounds()
    checks()

