"""Check positive quarter-count deficits and an amplified six-sum Mersenne test."""

from functools import lru_cache
from math import gcd, isqrt
from time import process_time

import numpy as np
from flint import fmpz

from principal_ideal import reduced_forms
from principal_mersenne_runs import factors, lucas, prime_table
from principal_mersenne_parity_blocks import direct_quarter, scaled_floors, slope
from proth_eta_onepole import class_number


def character(a, d):
    return int(fmpz(int(a)).jacobi(int(d)))


def divisors(n):
    values = [1]
    for q, e in factors(n):
        values = [d*q**a for d in values for a in range(e+1)]
    return sorted(values)


@lru_cache(maxsize=None)
def h(discriminant):
    """Class number of the order of discriminant -discriminant, including imprimitive twists."""
    core = discriminant//4 if discriminant % 4 == 0 else discriminant
    if any(e > 1 for _, e in factors(core)):
        return reduced_forms(discriminant)
    value = class_number(discriminant)
    if discriminant < 20000:
        assert value == reduced_forms(discriminant)
    return value


def table(r):
    """Obtain the integer sawtooth weights without trigonometry."""
    entries = []
    for cell in range(r):
        numerator = sum(character(a, r)*(r-1-2*((cell+a) % r)) for a in range(1, r))
        assert numerator % (2*r) == 0
        entries.append(numerator//(2*r))
    return np.array(entries, dtype=np.int64)


FIVE = table(5)
SEVEN = table(7)


def sine_signs(y, n):
    return int(np.count_nonzero(y))-2*int(np.count_nonzero(2*y > n))


def twisted(y, n, weights):
    r = len(weights)
    return int(weights[r*((r*y) % n)//n].sum())


def measured(n, units):
    """Each complete score uses opposite pairs, counting the input zero only once."""
    assert n < 1 << 25 and n % 8 == 7 and gcd(n, 35) == 1
    assert units[0] == 1 and all(0 < u < n and gcd(n, u) == 1 for u in units)
    center = 0
    seven = -int(SEVEN[0])
    small = {u: [0, 0] for u in units}
    for start in range(0, n//2+1, 1 << 16):
        x = np.arange(start, min(start+(1 << 16), n//2+1), dtype=np.int64)
        squares = x*x % n
        center += int(np.count_nonzero(np.minimum(squares, n-squares) <= n//4))
        seven += 2*twisted(squares, n, SEVEN)
        for u in units:
            y = squares*u % n
            small[u][0] += sine_signs(y, n)
            small[u][1] += 2*twisted(y, n, FIVE)
    for pair in small.values():
        pair[1] *= character(n, 5)
    return (n+1)//2-2*center, character(n, 7)*seven-1, small


def shared_blocks(p):
    """Compute six scores with a common tangent at the fixed multiplier 3."""
    m = (1 << p)-1
    assert p >= 11 and p % 2 and p % 3
    width = 1 << ((p-8)//3)
    offsets = {1: [m//4, -(m//4)-1, 0, -1, m//2], 3: [0, -1, m//2]}
    for multiplier, r in ((5, 5), (7, 7), (15, 5)):
        offsets[multiplier] = [m-(j*m+r-1)//r for j in range(1, r)]
    totals = {k: [0]*len(cuts) for k, cuts in offsets.items()}
    for origin in range(0, 1 << (p-1), width):
        a, q = slope(origin, m, 15*width)
        for k, cuts in offsets.items():
            common = gcd(k, q)
            sums = scaled_floors(m, origin, width, k*a//common, q//common, k, cuts)
            for j, value in enumerate(sums):
                totals[k][j] += value

    def kernel(k, r):
        base = m if r == 7 else 0
        for j, value in enumerate(totals[k], start=1):
            base += 2*character(-j, r)*value
        return character(m, r)*base

    half = (m+1)//2
    center = totals[1][0]-totals[1][1]
    signed = {}
    for u in (1, 3):
        at_zero, before_zero, middle = totals[u][-3:]
        zeros = at_zero-before_zero
        signs = half-zeros-2*(middle-at_zero)
        signed[u] = [signs, kernel(5*u, 5)]
    return half-2*center, kernel(7, 7)-1, signed


def comparison(n, units):
    parts = divisors(n)
    assert all(d % 8 in (1, 7) for d in parts)
    first = [d for d in parts if d % 8 == 1 and d > 1]
    second = [d for d in parts if d % 8 == 7]
    four, seven, odd = measured(n, units)
    assert four == sum(h(4*d) for d in first)
    assert seven == sum(h(7*d) for d in first)
    if ((n+1) & n) == 0:
        p = n.bit_length()
        assert four == 2*((n+1)//4-direct_quarter(p))
        if 11 <= p <= 17:
            assert shared_blocks(p) == (four, seven, {u: odd[u] for u in (1, 3)})
    prime = len(parts) == 2
    assert (four == 0) == (seven == 0) == prime
    pairs = {d: (h(d), h(5*d)) for d in second}
    for u, observed in odd.items():
        assert observed == [sum(character(u, d)*pair[i] for d, pair in pairs.items())
                            for i in (0, 1)]
        score = four+seven+sum(odd[1])-character(u, n)*sum(observed)
        active = [d for d in second if character(u, n//d) == -1]
        assert score == four+seven+2*sum(sum(pairs[d]) for d in active)
        assert (score == 0) == prime
    print("n, H4 correction, H7 correction, H1, H5, units", n, four, seven, *odd[1], len(units))
    return 2+2*len(units)


def three_squares(limit):
    """Independent signed theta coefficients for small controls."""
    axis = np.arange(isqrt(limit)+1, dtype=np.int64)**2
    one = np.zeros(limit+1, dtype=np.int64)
    one[axis] = 2
    one[0] = 1
    result = one
    for _ in range(2):
        next_row = result.copy()
        for a in axis[1:]:
            next_row[a:] += 2*result[:-a]
        result = next_row
    return result


def theta_checks():
    theta = three_squares((1 << 15)-1)
    for p in range(3, 16, 2):
        n = (1 << p)-1
        total = sum(int(theta[n//d]) for d in divisors(n)
                    if all(e == 1 for _, e in factors(d)))
        assert total == 24*((1 << (p-2))-direct_quarter(p))+6
    print("theta coefficients", 7)


def verify_constants():
    # Prefix maxima for the primitive parts of the product characters.
    for modulus, peak in ((5, 1), (28, 2)):
        sums = [0]
        for a in range(1, modulus+1):
            if modulus == 28:
                value = character(28, a) if a % 2 else 0
            else:
                value = character(a, 5)
            sums.append(sums[-1]+value)
        assert sums[-1] == 0 and max(map(abs, sums)) == peak
    assert list(FIVE) == [0, 1, 0, -1, 0]
    assert list(SEVEN) == [1, 0, -1, 0, -1, 0, 1]
    upper_log = 347_000_002
    assert 12*22*upper_log**2 < 7*(1 << 62)
    assert 7_427_607*(1 << 64) < 1 << 87
    for p in (332_192_807, 335_544_235, 500_000_000):
        print("lower-bound p, floor(p/4)-62, block exponent", p, p//4-62, p-1-p//3)


def main():
    started = process_time()
    verify_constants()
    theta_checks()
    checked = 0
    for p in prime_table(23):
        if p < 5:
            continue
        n = (1 << p)-1
        units = [1, 3, 5, n-1] if p < 20 else [1, 3]
        checked += comparison(n, units)
        assert (direct_quarter(p) == 1 << (p-2)) == lucas(p)
    for n in (23**3, 23**2*31, 23*73**2, 31*73, 47*89, 23*31*47):
        checked += comparison(n, [1, 3, 5, 11, n-1])
    for p in (9, 15, 21, 25):
        n = (1 << p)-1
        ds = [d for d in divisors(n) if d > 1 and d % 4 == 1]
        assert sum(h(4*d) for d in ds) == 2*((1 << (p-2))-direct_quarter(p))
        checked += 1
    print("separate score checks, CPU s", checked, round(process_time()-started, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
