"""Weighted CRT supports and squared upper bounds for complete public records."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, prod

from prime_norm_half_transcript import (CAPACITY, HIGH, LOW, N, PRIMES, SLOPE_BITS,
                                        V, log_ceiling, prime, report, weight)


LIMIT = 52_000_000
PAD = F(1, 2**100)


def prices(bits):
    eta = 1/(2*(LOW*bits)**2)
    start = 1/(2*(LOW*25)**2)
    ratio = F(".03240017180909")*F("1.782")*bits*HIGH*(1+eta)
    mean = N*(bits-25+bits*(eta+start)/(1-start))
    if bits == 45:
        assert mean > LIMIT and V*ratio > F(".5")
        print("45: weighted bound beyond budget, free main upper", float(mean), float(V*ratio))
        return
    mu = N*log_ceiling(ratio)
    assert mu < 1_516_000 and mean < 51_104_000 and F(N, 2**25) < F(".08")
    variance = bits*mean
    tail = (3*variance**2+bits**2*variance)/(LIMIT-mean)**4
    assert tail+PAD < F(".000025")
    # The fourth power has at most four distinct prime axes and absolute sum <= (2 Z B)^4.
    assert 2+4*bits+4*(bits+7)-SLOPE_BITS < -150
    assert 3*LIMIT < SLOPE_BITS and 3+1/F(".92") < F("4.09")
    error_log = (3*LIMIT-SLOPE_BITS)*LOW+2+F("4.09")*mu
    assert error_log < -1_000_000*HIGH
    factor = 1/(1-tail)+PAD
    ceiling = (ratio*V+PAD)*factor**3+3*(tail+PAD)
    assert ceiling < F(".496")
    print("bits, Euler, unweighted, weighted, fourth tail, log2 error, 21-bit bound", bits,
          float(ratio), ceil(mu), ceil(mean), float(tail), ceil(error_log/HIGH), float(ceiling))


def subsets(primes):
    return [s for j in range(len(primes)+1) for s in combinations(primes, j)]


def rates(primes, target):
    return {p: 1-F(weight(p, 4, -1, target), p**(2 if target is None else 1)) for p in primes}


def basis(support, hits, odds):
    return prod(-1 if p in hits else odds[p] for p in support)


def ideal():
    primes = (5, 7, 11, 13)
    sets = subsets(primes)
    stats = Counter()
    for target in (None, 0):
        d = rates(primes, target)
        odds = {p: d[p]/(1-d[p]) for p in primes}
        mass = {s: prod(d[p] if p in s else 1-d[p] for p in primes) for s in sets}
        assert sum(mass.values()) == 1
        values = {s: [basis(t, s, odds) for t in sets] for s in sets}
        for i, u in enumerate(sets):
            for j, v in enumerate(sets):
                moment = sum(mass[s]*values[s][i]*values[s][j] for s in sets)
                assert moment == (values[()][i] if u == v else 0)
                absolute = sum(mass[s]*abs(values[s][i]*values[s][j]) for s in sets)
                expected = prod(odds[p] for p in set(u) & set(v))
                expected *= prod(2*d[p] for p in set(u) ^ set(v))
                assert absolute == expected
                stats["Gram pairs"] += 1
        lengths = {p: p.bit_length() for p in primes}
        mean = sum(d[p]*lengths[p] for p in primes)
        variance = sum(d[p]*(1-d[p])*lengths[p]**2 for p in primes)
        fourth = sum(mass[s]*(sum(lengths[p] for p in s)-mean)**4 for s in sets)
        assert fourth <= 3*variance**2+max(lengths.values())**2*variance
        for bits in range(14):
            active = [i for i, s in enumerate(sets) if prod(s) <= 2**bits]
            kernel = {s: sum(values[s][i] for i in active) for s in sets}
            norm = kernel[()]
            retained = sum(mass[sets[i]] for i in active)
            assert norm == retained/mass[()]
            assert sum(mass[s]*kernel[s]**2 for s in sets) == norm
            for i in active:
                # Reproduces the evaluation functional. Cauchy-Schwarz then gives optimality.
                assert sum(mass[s]*kernel[s]*values[s][i] for s in sets) == values[()][i]
                stats["reproduced"] += 1
            for s in sets:
                assert (kernel[s]/norm)**2 >= int(not s)
                stats["unsquared errors"] += kernel[s] < 0
                stats["uncorrected errors"] += not s and (mass[()]*kernel[s])**2 < 1
                stats["square checks"] += 1
    assert stats["unsquared errors"] and stats["uncorrected errors"]
    print("ideal", dict(stats))


def finite():
    length, start, width = 83, 9, 37
    hist = [Counter() for _ in range(5)]
    intervals = [set() for _ in range(4)]
    for a in range(length):
        for slope in range(start, start+width):
            path = report(31+12*a, 12*slope, 4)
            hist[0][path] += 1
            for i in range(4):
                z = a+i*slope
                if prime(31+12*z):
                    hist[1+i][path] += 1
                    intervals[i].add(z)
    stats = Counter()
    for target, table in zip((None, 0, 1, 2, 3), hist):
        d = rates(PRIMES, target)
        odds = {p: d[p]/(1-d[p]) for p in PRIMES}
        total = sum(table.values())
        for path in table:
            fixed = {j for j, h in enumerate(path) if h != -1}
            empty = [p for j, p in enumerate(PRIMES) if j not in fixed]
            fixed_product = prod(PRIMES[j] for j in fixed)
            specified = prod(F(weight(PRIMES[j], 4, path[j], target),
                               PRIMES[j]**(2 if target is None else 1)) for j in fixed)
            matching = Counter()
            for observed, n in table.items():
                if all(observed[j] == path[j] for j in fixed):
                    hits = tuple(p for j, p in enumerate(PRIMES) if j not in fixed and observed[j] != -1)
                    matching[hits] += n
            for bits in (3, 6, 9):
                if fixed_product > 2**bits:
                    continue
                active = [s for s in subsets(empty) if prod(s) <= 2**bits]
                norm = sum(basis(s, (), odds) for s in active)
                actual = sum(n*sum(basis(s, hit, odds) for s in active)**2
                             for hit, n in matching.items())
                assert table[path]*norm**2 <= actual
                charge = F(0)
                for u, v in product(active, repeat=2):
                    q = fixed_product*prod(set(u) | set(v))
                    assert q <= 2**(3*bits)
                    absolute = prod(odds[p] for p in set(u) & set(v))
                    absolute *= prod(2*d[p] for p in set(u) ^ set(v))
                    error = q*(length+width+q) if target is None else q*len(intervals[target])
                    charge += specified*absolute*error
                assert abs(actual-total*specified*norm) <= charge
                stats["rectangle" if target is None else "clipped"] += 1
                stats["strict"] += table[path]*norm**2 < actual
    assert stats["strict"] and stats["rectangle"] and stats["clipped"]
    print("finite", dict(stats))


if __name__ == "__main__":
    for depth in (43, 44, 45):
        prices(depth)
    ideal()
    finite()
