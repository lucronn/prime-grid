"""Compare the exact matched leading powers with independent small raw parities."""

from collections import Counter
from functools import lru_cache
from math import isqrt, prod
from time import process_time

from flint import fmpz

from proth_eta import EXPONENT


@lru_cache(maxsize=None)
def raw(m, h):
    if h <= 0:
        return 0
    factors = fmpz(1+(h << m)).factor()
    if any(p % 4 == 3 and e % 2 for p, e in factors):
        return 0
    return (prod(e+1 for p, e in factors if p % 4 == 1)//2) % 2


def lower_paths(j, x):
    """Enumerate the literal low choices with the upper binary total x."""
    def descend(i, v, rest):
        weight = 4**(i-1)-2**i
        if i == 3:
            r, rem = divmod(rest, weight)
            return int(not rem and r & ~(2*r+4*v+1) == 0)
        answer = 0
        for r in range(rest//weight+1):
            if r & ~(2*r+4*v+1) == 0:
                answer ^= descend(i-1, r+2*v, rest-weight*r)
        return answer

    total = x << j
    answer = 0
    for s in range(2, total.bit_length(), 2):
        answer ^= descend(j-1, x, total-(1 << s))
    return answer


def fold(j, x):
    answer = 0
    d = x
    while d:
        answer ^= raw(j, x-2*d)
        d = (d-1) & x
    return answer ^ raw(j, x)


@lru_cache(maxsize=None)
def leading_weights(x):
    """Support of D_x. Each next radix-four weight consumes twice its binary total."""
    if x == 0:
        return {0}
    powers = set()
    for r in range(x % 2, x+1, 2):
        if r & ~(2*x+1) == 0:
            powers.symmetric_difference_update(
                r+4*k for k in leading_weights((x-r)//2)
            )
    return powers


def matrix(limit):
    """Row h gives the lower labels whose parities are XORed on the matched part."""
    rows = [0]*(limit+1)
    for x in range(1, limit+1):
        d = x
        weights = 1 << x
        while d:
            if x > 2*d:
                weights ^= 1 << (x-2*d)
            d = (d-1) & x
        for a in leading_weights(x):
            if a <= limit:
                rows[a] ^= weights
    # Substitute t(q) in the first coordinate. All column operations are binary.
    result = [0]*(limit+1)
    for row in reversed(rows):
        for i in range(limit, 0, -1):
            value = 0
            for h in range(1, isqrt(i)+1, 2):
                value ^= result[i-h*h]
            result[i] = value
        result[0] = row
    return result


def jacobi_check(limit=32):
    """Use (Q degree, Laurent z degree) pairs in the two-variable identity."""
    def multiply(left, right):
        out = set()
        for a, b in left:
            for c, d in right:
                if a+c <= limit:
                    out.symmetric_difference_update(((a+c, b+d),))
        return out

    one = {(0, 0)}
    pair = {(0, -1), (0, 1)}
    tail = set()
    for ell in range(1, limit//2+1, 2):
        for degree in range(2*ell, limit+1, 2*ell):
            tail.update(((degree, ell), (degree, -ell)))
    # 1/X = (z+1/z)/(1+(z+1/z)*tail).
    correction = multiply(pair, tail)
    inverse = set(pair)
    power = pair
    while power:
        power = multiply(power, correction)
        inverse ^= power
    theta = {(i*i, i) for i in range(-isqrt(limit), isqrt(limit)+1)}
    odd = {(i*i, 0) for i in range(1, isqrt(limit)+1, 2)}
    t_powers = [one]
    for _ in range(limit):
        t_powers.append(multiply(t_powers[-1], odd))
    result = set()
    power = one
    for x in range(limit+1):
        coefficients = set()
        for a in leading_weights(x):
            if a <= limit:
                coefficients ^= t_powers[a]
        result ^= multiply(coefficients, power)
        power = multiply(power, inverse)
    assert result == theta
    print("Independent Laurent check through Q degree", limit, "surviving terms", len(result))


def checks():
    count = 0
    for j in range(5, 9):
        for x in range(1, min(1 << (j-2), 22)-1):
            assert lower_paths(j, x) == fold(j, x)
            count += 1
    print("Literal low parts versus smaller-exponent formula", count)
    rows = matrix(254)
    for h, row in enumerate(rows):
        assert row.bit_length() <= h+1
        assert all((h-y) % 2 == 0 for y in range(h+1) if row >> y & 1)
        if h % 4 == 2:
            assert row == 0

    counts = [Counter(), Counter()]
    for m in range(18, 36):
        parity = m % 2
        j = m//2+1
        for h in range(1, 128, 2):
            if ((h << m) % 3) != 1:
                continue
            a = h << parity
            assert a < (1 << (j-2))-1
            prediction = 0
            for y in range(1, a+1):
                if rows[a] >> y & 1:
                    prediction ^= raw(j, y)
            counts[parity][prediction, raw(m, h)] += 1
    assert counts[0] == {(0, 0): 92, (1, 0): 74, (0, 1): 17, (1, 1): 15}
    assert counts[1] == {(0, 0): 156, (0, 1): 33}
    print("Matched bit vs true bit, even m", counts[0], "odd m", counts[1])


def target():
    depths = []
    for k in range(28):
        m = EXPONENT+k
        depth = 0
        while m % 2 == 0:
            m = m//2+1
            depth += 1
        depths.append(depth)
        assert 2*(1 << 28) < (1 << 30)-1 and m//2+1 >= 32
    assert max(depths) == 6
    print("Even splits before the zero projection", depths)


if __name__ == "__main__":
    start = process_time()
    checks()
    target()
    jacobi_check()
    print("CPU seconds", round(process_time()-start, 3))
