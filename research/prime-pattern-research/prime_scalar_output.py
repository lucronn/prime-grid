"""Directed traffic bounds and finite populations for low-cell enumeration."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd, isqrt, lcm, prod

from prime_cube_compact import LOG_HI, LOG_LO
from prime_row_origin import H
from prime_row_shared import LENGTH
from structure import primes_through


def physical():
    slots = LENGTH
    cutoff = 2**29
    log_cut = 29*LOG_HI
    # The Mertens upper uses exp(Euler's constant) < 1.782.
    small = F("1.782")*log_cut*(1+1/(2*(29*LOG_LO)**2))
    log_tail = F(3*H, 2*29*(cutoff-1))
    assert small/(1-log_tail) < 38
    mean_smooth = log_cut*(1+log_cut)+3*H*LOG_HI/(2*cutoff)
    assert mean_smooth < 500 and 38*501+1 < 20000
    assert F(2084512095583978506, 2**56) > 28

    lo = (H//4)*LOG_LO
    hi = (H//4)*LOG_HI
    z = 20000/lo
    assert F(1, 2)-z > F(".4996")
    variance_factor = F(2, 15)+11*z/12+2*z*z+z**3
    assert variance_factor < F(".134")
    # Also cover two bad residues per prime in the two-band construction.
    delta = F(1, 2**45)
    assert (F(".22")**11/factorial(11)+F(2, 2**300))/F(".803") < delta
    # The endpoint errors are bounded after removing Y^2 from K=Y^2 2^400.
    classes = sum(comb(2*slots, j) for j in range(12))
    endpoint = F(classes, 2**400)/F(".803")
    assert endpoint*(slots*hi)**2 < F(1, 2**70)
    assert (1-delta)*F(".4996")-F(1, 2**70) > F(".499")
    # Scale by l*rho^3*L^5, using mu <= l*rho*L^2.
    assert (1+delta)*F(".134")+4*delta*slots*38/lo+F(1, 2**60) < F(".135")
    print("Euler ratio upper, smooth mean upper, variance factor",
          *map(float, (small/(1-log_tail), mean_smooth, variance_factor)))
    for seconds in (17645511, 18000000):
        cost = seconds*320*10**9*8*LOG_HI
        bounds = []
        for ratio in (28, 38):
            mean = F(".499")*slots*lo**2/ratio
            variance = F(".135")*slots*hi**5/ratio**3
            assert mean > cost
            bounds.append((mean-cost)**2/((mean-cost)**2+variance))
        lower = min(bounds)
        success = F(".263476")/(F(".263476")+lower)
        assert lower > F(".508") and success < F(".342")
        print("seconds, endpoint overrun floors, stopped success upper",
              seconds, *map(float, bounds), float(success))


def populations():
    stats = Counter()
    count = 257
    for (m, slots), j, limit in product(((12, 3), (60, 5), (420, 7)),
                                       (1, 5, 11), (4, 8, 16, 32)):
        step = m*j
        weights = {n: n.bit_length()-1 for n in range(2, limit+1) if gcd(n, m*step) == 1}
        lengths = [0]*count
        events = []
        for i in range(slots):
            for n, weight in weights.items():
                hits = {a for a in range(count) if (1+m*a+i*step) % n == 0}
                assert abs(F(len(hits), count)-F(1, n)) <= F(1, count)
                for a in hits:
                    lengths[a] += weight
                events.append((i, n, hits))
        mean = sum(F(weight, n) for n, weight in weights.items())*slots
        second = F(0)
        for i, n, left in events:
            for j2, t, right in events:
                if i != j2 and gcd(n, t) > 1:
                    assert not left.intersection(right)
                    stats["excluded cross terms"] += 1
                    continue
                density = F(1, lcm(n, t))
                assert abs(F(len(left & right), count)-density) <= F(1, count)
                second += weights[n]*weights[t]*density
        error = slots*sum(weights.values())
        assert abs(sum(lengths)-mean*count) <= error
        assert abs(sum(x*x for x in lengths)-second*count) <= error**2
        diagonal = sum(F(weights[n]*weights[t], lcm(n, t)) for n in weights for t in weights)
        assert second <= mean**2+slots*diagonal
        stats["populations"] += 1
        stats["anchors"] += count
    print("finite populations", dict(stats))


def proper_checks():
    stats = Counter()
    for slots in (3, 7, 15):
        wheel = prod(primes_through(slots+1))
        step = lcm(96, wheel)*16
        for anchor in range(31, min(step, 2000), 96):
            if gcd(anchor, wheel) != 1:
                continue
            for i in range(slots):
                label = anchor+i*step
                unique = set()
                short_records = 0
                for n in range(2, isqrt(label)+1):
                    if label % n:
                        continue
                    v = label//n
                    assert slots+1 < n < v < step and gcd(n, step) == 1
                    first, second = (n, v) if n % 4 == 1 else (v, n)
                    assert first % 4 == 1 and second % 4 == 3
                    assert first*second == anchor+i*step
                    assert n.bit_length() <= v.bit_length()
                    if n <= 256:
                        unique.add((first, second))
                    short_records += n <= 256
                    stats["proper pairs"] += 1
                assert short_records == len(unique)
                uncut = sum(label % n == 0 for n in range(2, min(label, 257)))
                assert uncut >= short_records
                stats["double-counted without square-root cut"] += uncut-short_records
                stats["labels"] += 1
    assert stats["double-counted without square-root cut"] > 0
    print("proper-cell coverage", dict(stats))


if __name__ == "__main__":
    physical()
    populations()
    proper_checks()
