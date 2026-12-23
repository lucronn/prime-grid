"""Check the odd-square product, all residue sections and single-index evaluation."""

from collections import Counter
from functools import cache
from math import isqrt


def product(x, y, mask):
    if x.bit_count() > y.bit_count():
        x, y = y, x
    result = 0
    while x:
        low = x & -x
        result ^= y << (low.bit_length()-1)
        x ^= low
    return result & mask


def inverse(x, mask):
    assert x & 1
    value = 1
    while x != 1:
        value = product(value, x, mask)
        x = product(x, x, mask)
    return value


def euler(step, limit):
    # Generalized pentagonal numbers.
    value = 1
    for n in range(1, isqrt(limit//step)+1):
        for sign in (-1, 1):
            power = step*n*(3*n+sign)//2
            if power <= limit:
                value ^= 1 << power
    return value


def table(b, limit):
    """E(q)^(-6) through the largest possible Lambert denominator offset."""
    cap = limit//(b-1)
    mask = (1 << (cap+1))-1
    return inverse(product(euler(2, cap), euler(4, cap), mask), mask)


def triangular(limit):
    return sum(1 << (2*k*(k+1)) for k in range(isqrt(limit//2)+1) if 2*k*(k+1) <= limit)


def theta_sum(a, linear, limit, odds=False):
    bound = isqrt(limit//a)+2
    return sum(1 << (a*k*k+linear*k) for k in range(-bound, bound+1)
               if (not odds or k % 2) and 0 <= a*k*k+linear*k <= limit)


def basic(b, limit):
    mask = (1 << (limit+1))-1
    numerator = theta_sum(b, 1-b, limit)
    denominator = theta_sum(b, 1, limit)
    ratio = product(numerator, inverse(denominator, mask), mask)
    terms = 0
    for n in range(limit//(b-1)+1):
        for power in range((b-1)*n, limit+1, b*(2*n+1)):
            terms ^= 1 << power
            if power+2*n+1 <= limit:
                terms ^= 1 << (power+2*n+1)
    assert product(ratio, product(euler(2*b, limit), euler(4*b, limit), mask), mask) == terms
    triangles = triangular(limit)
    assert triangles == product(euler(4, limit), euler(8, limit), mask)
    result = (product(ratio, triangles, mask) << (b//4)) & mask
    paired = product(denominator, result, mask)
    assert paired == (product(numerator, triangles, mask) << (b//4)) & mask
    bigmask = (1 << (2*limit+1))-1
    delta = sum(1 << (k*k) for k in range(1, isqrt(2*limit)+1, 2))
    assert product(paired, paired, bigmask) == product(delta, theta_sum(b//2, 1, 2*limit, True), bigmask)
    return ratio, result, paired


def slice_bits(series, limit, stride, start):
    coefficients = f"{series:0{limit+1}b}"[::-1]
    return int(coefficients[start::stride][::-1], 2)


@cache
def theta_pair(power, period, limit):
    """Valuation and unit of theta(z^power;z^period) by its Euler product."""
    assert abs(power) < period
    if power == 0:
        return 0, 0
    result = 1
    mask = (1 << (limit+1))-1
    for start in (abs(power), period-abs(power)):
        for d in range(start, limit+1, period):
            result ^= (result << d) & mask
    return min(power, 0), result


@cache
def universal(p, exponent, limit):
    value = 1
    mask = (1 << (limit+1))-1
    for step in range(p, limit+1, p):
        value ^= (value << step) & mask
    result = 1
    while exponent:
        if exponent & 1:
            result = product(result, value, mask)
        value = product(value, value, mask)
        exponent >>= 1
    return result


def sections(b, d, ratio, limit, counts):
    p = b//d
    for c in range(d):
        high = min(256, (limit-c)//d)
        mask = (1 << (high+1))-1
        actual = slice_bits(ratio, limit, d, c) & mask
        k, upper = theta_pair(b+p*(1-2*c)-1, 2*b, high)
        j, lower = theta_pair(p*(1-2*c), 2*b, high)
        _, shared = theta_pair(b-1, 2*b, high)
        left = product(actual, product(lower, shared, mask), mask)
        if d == b and c == b//2:
            assert not upper and not actual
            counts["absent classes"] += 1
            continue
        order = -p*c+k-j
        assert order >= 0 and actual & -actual == 1 << order
        base = (upper << order) & mask
        assert left == product(base, universal(p, 4*d-6, high), mask)
        counts["omitted multiplier"] += left != base
        counts["nonzero classes"] += 1


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length()
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def matrix(b, d, ratio, limit, counts):
    row_cap = 2*d
    col_cap = b//2+1 if d < b else 2*b
    truncation = (1 << (col_cap+1))-1
    assert max(row_cap+1, col_cap+1)*d <= limit+1
    rows = triangular(limit)
    columns = [slice_bits(ratio, limit, d, c) & truncation for c in range(d)]
    for a in (range(d) if d < b else [0]):
        for carry in (False, True):
            vectors = []
            for i in range(row_cap+1):
                row = 0
                for t in range(0, d, 4):
                    if rows >> (i*d+t) & 1:
                        c = (a-t) % d
                        row ^= columns[c] << int(carry and c > a)
                vectors.append(row & truncation)
            dim = rank(vectors)
            assert dim == d//4-int(d == b), (b, d, a, carry, dim)
            counts["rank comparisons"] += 1
            counts["largest rank"] = max(counts["largest rank"], dim)


def triangular_inverse(t, modulus):
    k, p = 0, 1
    while p < modulus:
        if (k*(k+1)//2-t) & p:
            k = 2*p-1-k
        p *= 2
    assert 0 <= k < modulus and (k*(k+1)//2-t) % modulus == 0
    return k


def scalar(b, index, weights, counts):
    """One coefficient of Delta J_r, b=2^(r+1) and index below 2 b^2."""
    assert index < 2*b*b
    m = index-b//4
    if m < 0:
        return 0
    bound = m//(b-1)
    period = b//4
    result = 0
    for u in range(-bound+(m+bound) % 4, bound+2, 4):
        counts["residue lifts"] += 1
        low = triangular_inverse((m-u)//4, period)
        n = max(-u, u-1)
        for k in (low, 2*period-1-low, 2*period+low, 4*period-1-low):
            residual = m-u-2*k*(k+1)
            assert residual % b == 0
            offset = residual//b-n
            for j in range(offset, -1, -(2*n+1)):
                result ^= (weights >> j) & 1
                counts["table probes"] += 1
    return result


def check():
    counts = Counter()
    for b in (8, 16, 32, 64, 128):
        limit = min(16*b*b, 32768)
        ratio, result, paired = basic(b, limit)
        counts["raw indices"] += limit+1
        d = 2
        while d <= b:
            sections(b, d, ratio, limit, counts)
            if d >= 4 and b <= 64:
                matrix(b, d, ratio, limit, counts)
            d *= 2

        weights = table(b, limit)
        for index in range(min(2*b*b, 2048)):
            assert scalar(b, index, weights, counts) == (result >> index) & 1
            counts["scalar indices"] += 1
        if b in (8, 32, 128):
            for w in range(1, isqrt(min(limit, 2*b*b-1)//2)+1):
                index = 2*w*w
                n = 4*b*index+1
                assert scalar(b, index, weights, counts) == (result >> index) & 1
                direct = 0
                for y in range(1, isqrt(n//(2*b))+1, 2):
                    residual = n-2*b*y*y
                    direct ^= isqrt(residual)**2 == residual
                assert (paired >> index) & 1 == direct
                counts["matched squares"] += 1
                counts["matched odd marks"] += direct
    assert counts["omitted multiplier"] and counts["matched odd marks"]
    print(dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    check()
