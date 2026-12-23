"""Exact real-ideal divisor parity and its positive bilinear cones."""

from collections import Counter
from functools import cache
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors
from quadratic_line_radius_strip_singular_grid_cmspinoddraw import coefficients, terms


def mul(first, second):
    a, b = first
    c, d = second
    return a*c+2*b*d, a*d+b*c


@cache
def unit(j):
    if j < 0:
        a, b = unit(-j)
        return (-a, b) if j % 2 else (a, -b)
    if j == 0:
        return 1, 0
    return mul(unit(j-1), (1, 1))


def norm(pair):
    a, b = pair
    return a*a-2*b*b


def chi5(n):
    return (0, 1, -1, -1, 1)[n % 5]


def chi8(n):
    return (0, 1, 0, -1, 0, -1, 0, 1)[n % 8]


@cache
def roots(t):
    return [r for r in range(t) if (r*r-2) % t == 0]


def ideal_half(x, y):
    """Hermite normal form for just the smaller norm of each complementary pair."""
    n = 2*y*y-x*x
    total = signed = 0
    for h in divisors(gcd(x, y)):
        for t in divisors(n//(h*h)):
            z = h*h*t
            if z*z >= n:
                continue
            count = sum((x//h-r*(y//h)) % t == 0 for r in roots(t))
            total += count
            # Use the character of whichever of the two norms is 1 modulo 8.
            signed += count*chi5(z if z % 8 == 1 else n//z)
    return total, signed


def real_fibers(x, y):
    """Positive reduced norm representatives with a joint common-content weight."""
    n = 2*y*y-x*x
    weighted = square = ordinary = 0
    for v in range(1, isqrt(n//2)+1, 2):
        u = isqrt(n+2*v*v)
        if u*u != n+2*v*v or u <= 2*v:
            continue
        g = gcd(x, y, u, v)
        weighted += len(divisors(g))
        square += isqrt(g)**2 == g
        ordinary += 1
    return weighted, square, ordinary


def tau(n):
    return prod(e+1 for _, e in factors(n))


def centered(limit, odd):
    for a in range(1, limit+1, 2):
        for b in range(-(a//2), a//2+1):
            if b % 2 == odd:
                yield a, b


def direct(limit):
    tally = Counter()
    seen = Counter()
    primitive = Counter()
    for a, b in centered(2*limit//3, 0):
        for c, d in centered(2*limit//a, 1):
            base = mul((a, b), (c, d))
            for j in range(-11, 12, 2):
                x, y = mul(unit(j), base)
                if y > limit:
                    continue
                assert y > 0 and x % 2 and y % 2 == 0
                left, right = unit(j-2), unit(j+2)
                assert left[0]*y < left[1]*x and right[0]*y > right[1]*x
                tally[x, y, j] += 1
                seen[x, y, j] += chi5(a*a-2*b*b)
                if gcd(a, b) == 1:
                    primitive[x, y] += 1
    return tally, seen, primitive


def geometric(limit):
    """Expand the two inner geometric factors, clipping in positive q degree."""
    counts = Counter()
    for j in range(-11, 12, 2):
        p, q = unit(j)
        p1, q1 = unit(j+2)
        p2, q2 = unit(j-2)
        assert q1*q2-q*q == 4 and p1*p2-p*p == -8
        for a, b in centered(2*limit//3, 0):
            left, right = a+2*b, a-2*b
            u, v = left*q1+right*q, left*q+right*q2
            r, s = left*p1+right*p, left*p+right*p2
            for c0 in (1, 3, 5, 7):
                d0 = (c0+4) % 8
                y0, x0 = u*c0+v*d0, r*c0+s*d0
                assert not (x0 % 8 or y0 % 8)
                for h in range(0, limit-y0//8+1, u):
                    yy = y0//8+h
                    xx = x0//8+(h//u)*r
                    for k in range((limit-yy)//v+1):
                        counts[xx+k*s, yy+k*v, j] += 1
    return counts


def short_progressions(y):
    """Smaller ideal in a complementary pair, with the exact x cutoff."""
    for parity in (0, 1):
        for a, b in centered(isqrt(3*y), parity):
            h = gcd(a, b)
            n = a*a-2*b*b
            if y % h or n*n >= 2*y*y:
                continue
            period = n//h
            slope = (a//h)*pow(b//h, -1, n//(h*h))
            radius = isqrt(2*y*y-n*n-1)
            assert period % 2 and period % 5
            yield slope*y % period, period, radius, h


def interval_counts(start, step, radius, y):
    """Two floors for the full bin and at most four residual terms at five."""
    lo = (-radius-start-1)//step+1
    hi = (radius-start)//step
    count = hi-lo+1
    blocks, rest = divmod(count, 5)
    selected = 3*blocks
    for i in range(lo, lo+rest):
        x = (start+i*step) % 5
        selected += (2*y*y-x*x) % 5 in (2, 3)
    return count, selected


def verify_bins(y, expected, stats):
    progressions = list(short_progressions(y))
    outer = isqrt(2*y*y)
    for k in (3, 5, 7, 9):
        modulus = 1 << k
        full = Counter()
        selected = Counter()
        clipped = Counter()
        primitive_only = Counter()
        for residue, period, radius, h in progressions:
            inverse = pow(period, -1, modulus)
            step = modulus*period
            for address in range(1, modulus, 4):
                start = residue+period*((address-residue)*inverse % modulus)
                amount, kept = interval_counts(start, step, radius, y)
                full[address] += amount
                selected[address] += kept
                if h == 1:
                    primitive_only[address] += amount
                clipped[address] += (outer-start)//step-(-outer-start-1)//step
        for address in range(1, modulus, 4):
            reference = [value for x, value in expected.items() if x % modulus == address]
            assert full[address] == sum(total for total, _ in reference)
            assert selected[address] == sum(kept for _, kept in reference)
            stats["bins"] += 1
            stats["empty"] += not reference
            stats["multiple"] += len(reference) > 1
            stats["no interval cut"] += (clipped[address] ^ full[address]) & 1
            stats["primitive short only"] += (primitive_only[address] ^ full[address]) & 1


def verify(tally, signed, primitive, first, last):
    groups = terms(4*last)
    stats = Counter()
    for y in range(first, last+1, 2):
        if y % 5 == 0:
            continue
        raw, _ = coefficients(groups, y)
        radius = isqrt(2*y*y)
        expected = {}
        for x in range(1-4*((radius+1)//4), radius+1, 4):
            n = 2*y*y-x*x
            g = gcd(x, y)
            ideal, signed_ideal = ideal_half(x, y)
            amount = sum(tally[x, y, j] for j in range(-11, 12, 2))
            value = sum(signed[x, y, j] for j in range(-11, 12, 2))
            weighted, square, unweighted = real_fibers(x, y)
            assert amount == ideal == weighted
            assert (square-ideal) % 2 == 0
            assert 2*ideal == sum(chi8(h)*tau(n//(h*h)) for h in divisors(g))
            assert (primitive[x, y] ^ (tau(n)//2)) & 1 == 0
            assert value == signed_ideal
            selected = n % 5 in (2, 3)
            expected[x] = amount, amount if selected else 0
            if selected:
                assert value == raw[x] and (amount-raw[x]) % 2 == 0
            else:
                assert raw[x] == 0
            assert amount % 2 == 0 or sum(e % 2 for _, e in factors(n)) == 1
            if tau(n) == 2:
                assert amount == 1
                stats["prime"] += 1
            stats["labels"] += 1
            stats["selected"] += selected
            stats["negative"] += x < 0
            stats["common split"] += any(chi8(p) == 1 for p, _ in factors(g))
            stats["common inert"] += any(chi8(p) == -1 for p, _ in factors(g))
            stats["missing content"] += (amount ^ (tau(n)//2)) & 1
            stats["no joint weight"] += (unweighted ^ amount) & 1
            stats["all divisors"] += amount & 1
            stats["one unit"] += (amount ^ tally[x, y, 1]) & 1
        verify_bins(y, expected, stats)
    assert min(stats.values()) > 0
    print("Centers", first, last, dict(stats))


def endpoint():
    a, b = unit(22)
    assert a+b > 1 << 27
    for lag in (20, 21, 22):
        n = 1 << (lag+1)
        edge = isqrt(8*n*n)
        # Upper bound |x|/y by P_11/Q_11 over the complete offset interval.
        p, q = unit(11)
        assert q*((edge << 60)+n) < p*n*((2 << 60)-1)
        print("Lag, edge, upper ray", lag, edge, p, q)


if __name__ == "__main__":
    direct_counts, weights, primitive_counts = direct(128)
    assert direct_counts == geometric(128)
    print("Occupied unit and coordinate triples", len(direct_counts), sum(direct_counts.values()))
    verify(direct_counts, weights, primitive_counts, 2, 48)
    verify(direct_counts, weights, primitive_counts, 50, 128)
    endpoint()
