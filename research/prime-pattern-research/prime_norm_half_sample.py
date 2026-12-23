"""Exact moments for sampled TF44 upper-square terms and finite reuse controls."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod

from prime_norm_half_square import LIMIT, basis, rates, subsets
from prime_norm_half_transcript import HIGH, LOW, N, SLOPE_BITS, log_floor


def eta(b):
    return 1/(2*(b*LOW)**2)


def hit_mean(n, lo, hi):
    ratio = F(hi, lo)*(1-eta(hi))/(1+eta(lo))
    return (n-1)*(1-F(1, 2**lo))*log_floor(ratio)


def checks():
    # Each Chebyshev bound decreases with the ideal mean above its threshold.
    failures = F(0)
    for n, lo, hi, need in ((N//2, 25, 26, 30_000), (N//2, 43, 44, 9_000),
                            (N, 40, 43, 109_000)):
        mean = hit_mean(n, lo, hi)
        assert mean > need
        tail = (mean+1)/(mean-need)**2
        failures += tail
        print("width, band, ideal mean below-rounded, failure upper", n, lo, hi, int(mean),
              float(tail))
    # Second moments of count discrepancies about the ideal mean on the finite draw.
    assert 2+2*44+2*44-SLOPE_BITS < -100 and failures < F(".001")
    assert hit_mean(N//2, 25, 44) > 750_000
    assert 750_000 > 1_080_000*HIGH
    assert 2*LIMIT-SLOPE_BITS+3+F("4.09")*1_516_000/LOW < -1_000_000
    variance = 44*51_104_000
    assert 44*9_000+51_604_000 <= LIMIT
    assert variance < F(".01")*(51_604_000-51_104_000)**2
    assert 9_000*F(N, 2**43) < F(".003")
    assert F(N//2-1, 2**44) > F(1, 2**24)
    assert F(N, 2**43-N) < F(1, 2**21)
    assert F(N//2-1, 2**26) > F(1, 64)
    assert F(N, 2**25-N) < F(1, 8)
    assert 30_000*F(1, 128) > (200+136+1)*HIGH
    assert 30_000*F(1, 64) > 676*HIGH
    assert 16_384*F(30_000, 2**24) > 42*HIGH
    removed = 109_000*F(N, 2**40)+16_384*F(N, 2**43)
    minimum = (N-1)*(1-F(1, 2**25))*(19-44*(eta(25)+eta(44))/(1-eta(25)))
    assert removed < F(".28") and minimum-44*removed > 50_500_000
    assert variance < F(".02")*min(50_500_000-49_000_000, 51_500_000-51_104_000)**2
    assert (1-removed)*F(".98") > F(".70")
    assert 51_500_000+9_000*43 <= LIMIT < 49_000_000+100_000*40
    assert 8*320*10**9*31_557_600 < 2**67
    print("sum failure upper, grouped mean floor, grouped mass floor",
          float(failures), int(minimum-44*removed), float((1-removed)*F(".98")))


def root_interval(x):
    """Enclose each RMS coefficient to 20 decimal places with integer comparisons."""
    scale = 10**20
    k = isqrt(x.numerator*scale**2//x.denominator)
    return F(k, scale), F(k+1, scale)


def optimum(second):
    intervals = [root_interval(x) for x in second]
    return tuple(sum(ends)**2 for ends in zip(*intervals))


def toy():
    primes = (5, 7, 11, 13)
    outcomes = subsets(primes)
    stats = Counter()
    for target in (None, 0):
        d = rates(primes, target)
        odds = {p: d[p]/(1-d[p]) for p in primes}
        mass = {s: prod(d[p] if p in s else 1-d[p] for p in primes) for s in outcomes}
        assert sum(mass.values()) == 1
        z = {(s, t): F(basis(t, s, odds)) for s, t in product(outcomes, repeat=2)}
        fourth = {p: d[p]+(1-d[p])*odds[p]**4 for p in primes}
        pairs = {}
        for t, u in product(outcomes, repeat=2):
            empirical = sum(mass[s]*(z[s, t]*z[s, u])**2 for s in outcomes)
            formula = prod(odds[p] for p in set(t) ^ set(u))
            formula *= prod(fourth[p] for p in set(t) & set(u))
            assert empirical == formula
            pairs[t, u] = formula
            stats["pair moments"] += 1
        for bits in range(14):
            active = [t for t in outcomes if prod(t) <= 2**bits]
            norm = sum(z[(), t] for t in active)
            proposal = {t: z[(), t]/norm for t in active}
            single_min = optimum(z[(), t]/norm**2 for t in active)
            pair_min = optimum(pairs[t, u]/norm**4 for t, u in product(active, repeat=2))
            natural = sum(pairs[t, u]/(proposal[t]*proposal[u])
                          for t, u in product(active, repeat=2))/norm**4
            raw_single = raw_pair = rms = F(0)
            for hits in outcomes:
                a = {t: z[hits, t]/norm for t in active}
                value = sum(a.values())
                if bits == 13:
                    assert value == int(not hits)
                rms += mass[hits]*value**2
                y = {t: a[t]/proposal[t] for t in active}
                assert sum(proposal[t]*y[t] for t in active) == value
                second = sum(proposal[t]*y[t]**2 for t in active)
                raw_single += mass[hits]*second
                raw_pair += mass[hits]*second**2
                stats["reuse biased"] += second != value**2
                positive = sum(max(v, 0) for v in a.values())
                negative = sum(max(-v, 0) for v in a.values())
                absolute = positive+negative
                assert absolute**2-value**2 == 4*positive*negative
                assert absolute**4-value**4 == 8*positive*negative*(positive**2+negative**2)
                assert second >= absolute**2
                stats["lost sign"] += absolute != value
                groups = defaultdict(F)
                for t, v in a.items():
                    groups[tuple(p for p in t if p != 13)] += v
                assert sum(groups.values()) == value
                assert abs(value) <= sum(map(abs, groups.values())) <= absolute
                stats["zero groups"] += sum(v == 0 for v in groups.values())
                stats["nonzero groups"] += sum(v != 0 for v in groups.values())
                stats["patterns"] += 1
            assert rms == 1/norm and raw_single == F(len(active))/norm and raw_pair == natural
            if len(active) > 1:
                assert pair_min[1] < natural and single_min[1] < raw_single
                assert pairs[(), ()]*pairs[(5,), (5,)] > pairs[(), (5,)]**2
                stats["strict joint"] += 1
            if bits == 8:
                print("column, RMS-optimal single and joint second, odds single and independent pair",
                      target, *(float(x) for x in (single_min[1], pair_min[1], raw_single, raw_pair)))
    assert all(stats[key] for key in ("zero groups", "nonzero groups", "lost sign", "reuse biased"))
    print("miniature", dict(stats))


def saturate():
    """Group two pivots, retaining a distinct singleton for each free choice."""
    free, fillers, pivots = (5, 7), (11, 13, 17, 19), (23, 29)
    seen = 0
    for bits in range(7, 16):
        limit = 2**bits
        outputs = set()
        for choice in subsets(free):
            support = choice
            for p in fillers:
                if prod(support)*p > limit:
                    break
                support += (p,)
            assert prod(support) <= limit < prod(support)*min(pivots)
            outputs.add(support)
            seen += 1
        assert len(outputs) == 2**len(free)
    print("saturated distinct singleton groups", seen)


def reuse():
    stats = Counter()
    for primes, bits in (((5, 7, 11, 13), 4), ((5, 7, 11, 13), 8), ((5, 7), 8)):
        d = rates(primes, None)
        odds = {p: d[p]/(1-d[p]) for p in primes}
        active = [s for s in subsets(primes) if prod(s) <= 2**bits]
        norm = sum(basis(s, (), odds) for s in active)
        for hits in subsets(primes):
            atoms = defaultdict(F)
            for s in active:
                zero_value = F(basis(s, (), odds))
                atoms[basis(s, hits, odds)/zero_value] += zero_value/norm
            mean = sum(x*mass for x, mass in atoms.items())
            variance = sum((x-mean)**2*mass for x, mass in atoms.items())
            first = second = biased = F(0)
            for x, y, z in product(atoms, repeat=3):
                mass = atoms[x]*atoms[y]*atoms[z]
                cross = (x*y+y*z+z*x)/3
                first += mass*cross
                second += mass*cross**2
                biased += mass*((x+y+z)/3)**2
                stats["triples"] += 1
            assert first == mean**2 and biased == first+variance/3
            assert second-first**2 == (4*first*variance+variance**2)/3
            stats["zero targets"] += mean == 0
    for primes in ((5, 7, 11, 13), (11, 13, 17, 19)):
        d = rates(primes, None)
        odds = {p: d[p]/(1-d[p]) for p in primes}
        for s, hits in product(subsets(primes), repeat=2):
            magnitude = abs(F(basis(s, hits, odds))/basis(s, (), odds))
            witness = bool(set(s) & set(hits))
            if min(primes) > 7:
                assert (magnitude > 1) == witness
                stats["witness checks"] += 1
            else:
                stats["high-rate counterexamples"] += (magnitude > 1) != witness
    assert stats["zero targets"] and stats["high-rate counterexamples"]
    print("reuse", dict(stats))


if __name__ == "__main__":
    checks()
    toy()
    saturate()
    reuse()
