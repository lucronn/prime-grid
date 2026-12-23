"""Range checks for plain 10M M31/M61 products and conditional candidate coverage."""

from argparse import ArgumentParser
from bisect import bisect_right
from math import gcd
from random import Random

from mersenne_folded_correction import N, Q, window_candidates
from mersenne_radix_five import P31, P61, conditional_log10, direct, origins

EXPONENT = 371_326_717
LIMIT = (P61 - 2**55)*P31 - 1
RADIUS = (2**55 - 2**32 - 1)*P31


def bands(r):
    """Width increment, energy weight, count for each interval in phase order."""
    lo, hi = sorted((r, N-r))
    return ((1, 1, lo), (int(r > N-r), 2, hi-lo), (0, 4, N-hi))


def moments(r, shift):
    """Six times the means, sum of squared ranges, and maximum integer sum."""
    exact6 = rounded6 = spread = maximum = 0
    for wide, weight, count in bands(r):
        half = 1 << (34+wide)
        bins = half >> shift
        exact6 += count*weight*(2*half**2+1)
        rounded6 += count*weight*(bins+1)*(2*bins+1)
        spread += count*(weight*(bins**2-1))**2
        # Allow one extra bin for a high digit after carryFinal.
        maximum += count*weight*(bins+1)**2
    return exact6, rounded6, spread, maximum


def eligible(r, shift):
    # Hoeffding: a per-register upper tail at most exp(-36) under the model.
    _, mean6, spread, maximum = moments(r, shift)
    margin6 = 6*(LIMIT >> (2*shift)) - mean6
    return (margin6 > 0 and margin6**2 >= 36*18*spread
            and maximum < 1 << (32 if shift == 31 else 64))


def cutoff(shift):
    lo, hi = 0, N
    assert eligible(lo, shift) and not eligible(hi, shift)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if eligible(mid, shift):
            lo = mid
        else:
            hi = mid
    return 35*N+lo


def calibration(coverage):
    if coverage:
        from mersenne_transform_schedule import YEAR, checked_ms, ratio

        selected = window_candidates()
        price = checked_ms()["checked_ms"]/1000
    for shift in (31, 30, 29, 28, 27):
        exact6, rounded6, _, maximum = moments(EXPONENT % N, shift)
        endpoint = cutoff(shift)
        print(f"s={shift} mean E/Q={exact6/(6*Q):.9f} "
              f"rounded/Q={(rounded6 << (2*shift))/(6*Q):.9f} "
              f"limit={LIMIT >> (2*shift)} max={maximum} through={endpoint}")
        if coverage:
            count = bisect_right(selected, endpoint)
            steps = sum(selected[:count])
            print("candidates", count, "steps", steps)
            # Published 50% schedules in mersenne_radix_five.md.
            for law, years in (("linear", 190226.571), ("nlogn", 191927.210)):
                cost_share = steps*price*ratio(11, law)/(YEAR*years)
                saving = 1-ratio(10, law)/ratio(11, law)
                print(f"{law} share {cost_share:.5%} ideal main saving {cost_share*saving:.5%} "
                      f"earlier one-stream sensitivity {cost_share*(1-7.70291/7.80136):.5%}")
    print("log10 high-word bound at benchmark, square and product",
          *(conditional_log10(N, EXPONENT, RADIUS, square=square) for square in (True, False)))


def small_controls():
    # Independent origin differences in direct() avoid deriving both sides
    # of the inequality from the same phase comparison.
    rng = Random(371326717)
    pairs = tested = 0
    for n in range(2, 42):
        for r in range(1, n):
            p = 5*n+r
            e = origins(n, p)
            weights = [1 << ((f >= r)+(f >= n-r)) for f in ((-i*p) % n for i in range(n))]
            for i in range(n):
                for j in range(n):
                    wraps, k = divmod(i+j, n)
                    scale = 1 << (e[i]+e[j]-e[k]-p*wraps)
                    assert scale**2 <= weights[i]*weights[j]
                    pairs += 1
            if gcd(n, p) != 1:
                continue
            for square in (True, False):
                x = [rng.randrange(-35, 36) for _ in range(n)]
                y = x if square else [rng.randrange(-35, 36) for _ in range(n)]
                left, right = (sum(w*v*v for w, v in zip(weights, z, strict=True))
                               for z in (x, y))
                for c in direct(x, y, e):
                    assert c*c <= left*right
                    tested += 1
    print("weight pairs", pairs, "direct coefficients", tested)


def boundaries():
    assert LIMIT + (2**55)*P31 == Q-1
    for t in (-2**55, -2**55+2**32-1, -2**55+2**32, 2**55-1, 2**55):
        for a in (0, 1, P31-1, P31):
            candidate = a+t*P31
            if abs(t >> 32) < 2**23:
                assert abs(candidate) <= (2**55)*P31
                assert abs(candidate-Q) > LIMIT and abs(candidate+Q) > LIMIT
            else:
                assert abs(candidate) > RADIUS
    # At the boundary a redundant M31 zero gives an exact alias one unit
    # beyond LIMIT. Rounding the bound up could accept the wrong lift.
    alias = (2**55-1)*P31 + P31 - Q
    assert alias == -LIMIT-1
    # Separate failure modes. A constant input clears the energy check but
    # its coefficient at zero fails the high-word test. An endpoint times
    # zero passes the high-word test but exceeds the input budget.
    r = EXPONENT % N
    assert gcd(EXPONENT, N) == 1
    weight_sum = sum(weight*count for _, weight, count in bands(r))
    assert weight_sum*5**2 <= LIMIT >> 62
    c = (2*N-1)*2**66  # x_i = 2^33
    assert (c//P31) >> 32 >= 2**23 and 2*c < Q
    endpoint = sum(count*weight*(1 << (6+2*wide)) for wide, weight, count in bands(r))
    assert endpoint > LIMIT >> 62
    print("PASS CRT boundaries and separate rejection controls")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("controls require assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--coverage", action="store_true", help="replay the local Dec 20 archive")
    args = parser.parse_args()
    small_controls()
    boundaries()
    calibration(args.coverage)
