"""Two lifted guard tests, base-class occupancy, and optimistic proof calendars."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, factorial

from prime_cache_edges import arctan, mean
from prime_cube_compact import LOG_HI, LOG_LO
from prime_norm_wheel import designs, forbidden
from prime_row_shared import LENGTH, SCALE
from structure import primes_through


def check_guards():
    stats = Counter()
    seen = set()
    for wheel, first, step, guards, _ in designs():
        gap = 96 * wheel
        for p, c, d in forbidden(first, step, wheel, guards):
            for slot in range(len(guards)):
                target = first + slot * step
                key = p, target % (p * p), gap % (p * p), c, d
                if key in seen:
                    continue
                seen.add(key)
                excluded = {c, d}
                r = len(excluded)
                base = [(x, y) for x in range(p) for y in range(p)
                        if (4 * x * x + 3 * y * y - target) % p == 0]
                assert len(base) == p + 1
                inverse = pow(gap // p, -1, p)
                for x, y in base:
                    counts = Counter()
                    for j in range(p):
                        for t in range(p):
                            diff = 4 * (x + j * p)**2 + 3 * (y + t * p)**2 - target
                            counts[(diff // p * inverse) % p] += 1
                    assert len(counts) == p and set(counts.values()) == {p}
                    stats["lift pairs"] += p * p
                overlap = [len(excluded & {(z - shift) % p for z in excluded})
                           for shift in range(p)]
                for j in range(p):
                    for t in range(p):
                        shifts = Counter((x * j + y * t) % p for x, y in base)
                        allowed = sum(n * (p - 2 * r + overlap[shift]) for shift, n in shifts.items())
                        direct = sum((a not in excluded and (a + j * x + t * y) % p not in excluded)
                                     for x, y in base for a in range(p))
                        assert direct == allowed
                        ratio = F(allowed * p, (p + 1) * (p - r)**2)
                        if j == t == 0:
                            assert ratio == F(p, p - r)
                        else:
                            assert max(shifts.values()) <= 2
                            assert abs(ratio - 1) <= F(r * r, (p - r)**2)
                        stats["shift checks"] += 1
    print("guard cases", len(seen), dict(stats))


def physical():
    primes = primes_through(1 << 21)
    assert len(primes) == 155611
    base_lo, base_hi = mean(primes)
    mass = F(7894099124832308, SCALE)
    eta_lo = F(64580536727503621, SCALE)
    eta_hi = eta_lo + F(LENGTH, SCALE)
    mu_lo = base_lo * (1 - mass / (1 << 21)) / eta_hi
    mu_hi = base_hi / eta_lo
    print("base mean, guard survival, mean", float(base_lo), float(eta_hi),
          float(mu_lo), float(mu_hi))
    assert F("1.11") < mu_lo < mu_hi < F("1.12")
    # A shift has at most 22 common guard factors. All other shifts use
    # the bound on two intersections of a line with an inert conic.
    cutoff = 1 << 21
    assert 23 * 21 > 465
    variation = 22 * F(2, cutoff - 2) + 4 * mass * F(cutoff, (cutoff - 2)**2)
    assert variation / (1 - variation) < F(1, 2**15)
    assert F(".44")**31 / factorial(31) < F(1, 2**145)
    assert 31 * 27 < 1000
    assert 16 * arctan(5)[1] - 4 * arctan(239)[0] < F("3.141592654")
    alpha_upper = F("3.141592654") / (4 * F("1.732050807"))
    assert F("1.732050807")**2 < 3 and alpha_upper < F(".454")
    # A uniform loss of 2^-39 covers overlap integration, density tails
    # and the discrepancy bound after summing all shifts and subsets.
    relative = (alpha_upper + F(1, 2**39)) * eta_hi * (1 + F(1, 2**15))
    assert relative < F(".407")
    print("sum ratio errors, pair-to-point upper", float(variation), float(relative))
    error = F(1, 2**60)
    factors = {"uniform": F(1), "point": mu_lo - error,
               "occupied": mu_lo * (1 - relative / 2) - error,
               "singleton": mu_lo * (1 - relative) - error}
    for mode, factor in factors.items():
        upper = F(".26347593000") / LENGTH / factor + F(1, 2**160)
        # p + p²/2 <= -log(1-p) <= p + p²/(2(1-p)).
        lower_hazard = upper + upper**2 / 2
        upper_hazard = upper + upper**2 / (2 * (1 - upper))
        trials = ceil(LOG_LO / upper_hazard)
        assert trials == ceil(LOG_HI / lower_hazard)
        print(mode, "relative yield upper, prime upper, optimistic trials", float(1 / factor),
              float(upper), trials)
        for linear, inputs in ((F(0), 12), (F(".001"), 60)):
            path = 553315605 * F(".0066899224") + 774438373 * linear
            overhead = 75 * 86400 + 7200 + inputs
            years = (overhead + (trials + 1) * path) / (36525 * 864)
            starts = int((365 * 86400 - overhead) // path) - 1
            print("linear, years, annual primaries, annual probability upper",
                  float(linear), float(years), starts, float(1 - (1 - upper)**starts))
    assert (10**9 * 320) * 8 * (36525 * 864) < 2**67


if __name__ == "__main__":
    check_guards()
    physical()
