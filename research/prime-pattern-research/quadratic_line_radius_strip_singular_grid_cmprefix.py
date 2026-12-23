"""Binary initial coefficients on actual Frobenius-stable parameter sets."""

from collections import Counter
from math import gcd

from quadratic_line_radius_strip_singular_grid_blocktheta import POLYNOMIALS
from quadratic_line_radius_strip_singular_grid_cmcheck import multiply
from quadratic_line_radius_strip_singular_grid_cmfold import quotient_traces
from quadratic_line_radius_strip_singular_grid_tracemode import order


def field(n):
    q = 1 << n
    modulus = POLYNOMIALS[n]

    def mul(a, b):
        result = 0
        while b:
            if b & 1:
                result ^= a
            b >>= 1
            a <<= 1
            if a & q:
                a ^= modulus
        return result

    def power(a, exponent):
        result = 1
        while exponent:
            if exponent & 1:
                result = mul(result, a)
            a = mul(a, a)
            exponent >>= 1
        return result

    square = [mul(a, a) for a in range(q)]
    trace = []
    for a in range(q):
        value = 0
        for _ in range(n):
            value = square[value] ^ a
        assert value < 2
        trace.append(value)
    return mul, power, square, trace


def check(n):
    q = 1 << n
    mul, power, square, trace = field(n)
    outputs = {j: 1 for j in range(3, n//2+1)}
    unseen = set(range(1, q))
    while unseen:
        a = min(unseen)
        b = a
        orbit = [1]
        while b in unseen:
            unseen.remove(b)
            orbit.append(0)
            for k in range(len(orbit)-1, 0, -1):
                orbit[k] ^= mul(orbit[k-1], b)
            b = square[b]
        assert b == a and set(orbit) <= {0, 1}
        poly = sum(bit << i for i, bit in enumerate(orbit))
        for j in outputs:
            d = (1 << j)+1
            assert gcd(d, q-1) == 1
            if trace[power(a, q-1-d)]:
                outputs[j] = multiply(outputs[j], poly)

    stats = Counter()
    for j, poly in outputs.items():
        assert poly.bit_length() == q//2+1
        assert order(poly ^ 1) >= 1 << (j-2)
        d = (1 << j)+1
        if n-2*j >= 3:
            assert order(poly ^ 1) == d-(gcd(n, j) == n-2*j)
        mask = (1 << (d+1))-1
        divisor = poly & mask
        powers = divisor & sum(1 << k for k in range(1, d+1, 2))
        for i in range(1, d+1):
            if powers >> i & 1:
                powers ^= (divisor ^ 1) << i
        assert powers & mask == 1 << d
        stats["power bits"] += d
        if j == n//2:
            break
        other = outputs[j+1]
        first = order(poly ^ other)
        assert first >= 1 << (j-2)
        assert quotient_traces(poly, j)[-1] == 1
        assert quotient_traces(other, j)[-1] == 0
        print("Height, l, first different, d", n, j, first, d)
        stats["pairs"] += 1
        stats["strong failures"] += first < d
    return stats


def logarithm_orders():
    stats = Counter()
    for n in range(9, 32, 2):
        for j in range(3, (n-1)//2):
            d = (1 << j)+1
            period = (1 << n)-1
            multiplier = pow(d, -1, period)
            assert multiplier.bit_count() == 1+(n-gcd(n, j))//2
            for k in range(1, d+1):
                residue = multiplier*k % period
                valuation = residue.bit_count()-(k & -k).bit_length()
                if k < d-1:
                    assert valuation > 0
                elif k == d-1:
                    assert valuation == (n-2*j-gcd(n, j))//2
                    stats["exceptions"] += valuation == 0
                else:
                    assert valuation == 0
                stats["orders"] += 1
            stats["pairs"] += 1
    print("Finite logarithm checks", dict(stats))
    n = 332_192_845
    for j in (166_096_394, 166_096_395):
        assert gcd(n, j) < n-2*j
        print("Target j, excess, gcd", j, n-2*j, gcd(n, j))


if __name__ == "__main__":
    logarithm_orders()
    POLYNOMIALS[13] = (1 << 13)+(1 << 4)+(1 << 3)+3
    print("Totals", dict(sum((check(n) for n in (9, 11, 13)), Counter())))
