"""Check mandatory item counts for the complete rectangular prime screen."""

from collections import Counter
from math import gcd, isqrt

from gfn_aligned_supply import prime_count, prime_flags


Y = 2**25
BASE_COUNT = 2_063_687
LARGEST_PREFIX = 2_900_000
LONG_CUTOFF = 28_000_000


def prefix_lower(q):
    """Round every auxiliary prime down to its block's left endpoint."""
    end = 39_000_000
    flags = bytearray([1])*(end-Y)
    for p, prime in enumerate(prime_flags(isqrt(end))):
        if prime:
            first = -(Y+1) % p
            flags[first::p] = bytes((len(flags)-1-first)//p+1)
    assert prime_count(Y) == BASE_COUNT+2
    assert flags.count(1) == prime_count(end)-BASE_COUNT-2 == 312_713
    assert end**4 < 2**101
    shift, lower = 0, 1
    for start in range(0, len(flags), 1024):
        count = min(q, flags.count(1, start, start+1024))
        lower *= (Y+1+start)**count
        cut = max(0, lower.bit_length()-64)
        shift += cut
        lower >>= cut
        q -= count
        if not q:
            return 48_402_916+shift+lower.bit_length()-1
    raise AssertionError("prefix exceeds the segment")


def phase():
    # Twice the log2 exponents of the derivative bounds, before the
    # positive log2 Q term on the lower side.  J > 2^171699999 / Q.
    q_hi = 101*295_000//4
    assert 48_402_919+q_hi < 55_852_000
    low = 2*(2+224_000_000+48_402_916)-3*332_192_835
    high = 2*(4+224_000_000+55_852_000+50+54_580_000)-3*332_192_808
    assert low > -2*225_886_340 and high < -2*163_850_000
    h = 54_000_000
    assert 163_850_000-h > 2*(54_900_000+7)
    assert 2*171_699_999-225_886_340-q_hi > 2*(54_900_000+7)
    # Relative errors of the Fourier modes through H and of the tail.
    assert 166_096_398-3*54_580_000-55_852_000 > -53_500_000
    assert 1+h-54_900_000 < -2
    assert 1+h+256*(8+53_500_000-h) < -2
    print("Twice derivative log bounds (lower before Q)", low, high)


def floor(b, q, m_lo, target):
    assert 1+2*b < 2**27 and b < 54_580_000
    assert 0 < q <= 295_000 and m_lo <= 2*LONG_CUTOFF
    assert LARGEST_PREFIX*4 < Y and BASE_COUNT+LARGEST_PREFIX+1 < 2**24
    # Distinct degrees, fractional occupancy rounding, local product,
    # discarded starts, smoothed fraction of a short interval.
    degrees, occupy, local, starts, arc = 91, 1, 12, 1, 9
    count = BASE_COUNT+q
    largest = BASE_COUNT+LARGEST_PREFIX
    margins = {
        "queries": 2*b-degrees,
        "short returns": 166_096_398-b-count-degrees-local-starts-arc,
        "projected lists": 2*m_lo-count-degrees-occupy-local-starts,
        "large prefix": 48_402_916+25*LARGEST_PREFIX-largest-local-starts,
        "long returns": 166_096_398-LONG_CUTOFF-largest-degrees-local-starts-1,
        "long lists": 166_096_398-LONG_CUTOFF-largest-degrees-occupy-local-starts,
    }
    assert 166_096_398-3*LONG_CUTOFF > 2*LONG_CUTOFF
    assert min(margins.values()) > target
    print("q, lower M exponent, target, lower item exponents", q, m_lo, target, margins)


def represented(width):
    directions = Counter()
    for a in range(1, width//2+1):
        for c in range(1, a+1):
            if gcd(a, c) == 1:
                d = 2*a*a-c*c
                assert d % 8 in (1, 7) or d % 16 in (2, 14)
                directions[d] += 1
    if width == 1:
        directions[1] = 1
    assert sum(directions.values())*32 > width**2
    for d, count in directions.items():
        divisors = sum(2 for x in range(1, isqrt(d)+1) if d % x == 0)
        divisors -= isqrt(d)**2 == d
        assert count <= divisors and d <= width**2
    return directions


def intervals():
    directions = degrees = checks = clipped = 0
    for width in (1, 2, 4, 8, 16, 32, 64, 128, 256):
        counts = represented(width)
        directions += sum(counts.values())
        degrees += len(counts)
        scale = 64*width**3
        for multiplier in (8, 16, 60):
            n = (multiplier*width)**2+1
            u = isqrt(n*width**2)
            v = n//(u+1)
            for d in counts:
                # Squared endpoint comparison without rounding a real root.
                room = min(2*u*u-d*n, v*v)
                slack = room*scale**2-2*n
                assert slack > 0 and slack**2 >= 8*d*n*n*scale**2
                checks += 1
            clipped += 2*u*u < 2*width**2*n
    assert clipped == 27
    print("Directions, distinct per panel, intervals, clipped controls",
          directions, degrees, checks, clipped)


def lists():
    checks = lost = singular = 0
    small, large = 5*7, 5*7*11
    squares = {m: {x*x % m for x in range(m)} for m in (small, large)}
    for width in (1, 4, 8, 16, 32):
        degrees = represented(width)
        for n in (1, 5, 11, 17, 35, 77, 137):
            occupied = {d % small for d in degrees}
            short = {(d, u) for d in occupied for u in range(small)
                     if (2*u*u-d*n) % small in squares[small]}
            projected, without_zero = set(), set()
            for d in {d % large for d in degrees}:
                count = 0
                for u in range(large):
                    value = 2*u*u-d*n
                    if value % large in squares[large]:
                        pair = d % small, u % small
                        projected.add(pair)
                        if value % 11:
                            without_zero.add(pair)
                        count += 1
                if gcd(n, large) == 1:
                    assert count >= (5-1)*(7-1)*(11-1)//8
                else:
                    singular += 1
                    assert count >= 1
            assert projected == short
            lost += len(short-without_zero)
            checks += len(short)
    assert lost and singular
    print("Projected pairs, singular rows, missing without zero", checks, singular, lost)


if __name__ == "__main__":
    phase()
    floor(54_579_046, 295_000, 48_402_916+25*295_000, 109_158_000)
    floor(54_579_899, 292_992, prefix_lower(292_992), 109_159_700)
    intervals()
    lists()
