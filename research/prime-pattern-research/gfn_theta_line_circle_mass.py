"""Rational bounds for the finite signed local product in the circle count."""

from fractions import Fraction as Q
from math import factorial, isqrt, prod

from structure import primes_through


SCALE = 10**12


def odd_quotients(limit):
    """Count and sum primes 1 and 3 modulo four on a refined quotient grid."""
    grid = 4*limit
    root = isqrt(grid)
    assert root*root == grid
    keys = [grid//i for i in range(4, root)] + list(range(root, 0, -1))
    table = {}
    for x in keys:
        ones = (x-1)//4
        threes = (x+1)//4
        table[x] = ones, ones*(2*ones+3), threes, threes*(2*threes+1)
    for p in range(3, isqrt(limit)+1, 2):
        if table[p] == table[p-1]:
            continue
        flip = p % 4 == 3
        c1, s1, c3, s3 = table[p-1]
        square = p*p
        for x in keys:
            if x < square:
                break
            n1, t1, n3, t3 = table[x]
            a, b, c, d = table[x//p]
            a, b, c, d = a-c1, b-s1, c-c3, d-s3
            if flip:
                a, b, c, d = c, d, a, b
            table[x] = n1-a, t1-p*b, n3-c, t3-p*d
    return table


def direct(primes):
    return Q(prod(p-1 if p % 4 == 1 else p+1 for p in primes), prod(primes))


def exp_bounds(x):
    assert abs(x) < 1
    series = sum(x**j/factorial(j) for j in range(13))
    error = 2*abs(x)**13/factorial(13)
    return series-error, series+error


def signed_product(limit, table):
    grid = 4*limit
    root = isqrt(grid)
    prefix = direct(primes_through(root)[1:])
    lower = upper = 0
    for i in range(4, root):
        a, b = grid//(i+1), grid//i
        c1, s1, c3, s3 = (top-bottom for top, bottom in zip(table[b], table[a]))
        if c1:
            # log(1 - 1/p) lies between -1/(p-1) and -1/p.
            lower += (s1-(a+b-1)*c1)*SCALE//((a-1)*(b-1))
            upper -= c1*c1*SCALE//s1
        if c3:
            # log(1 + 1/p) lies between 1/(p+1) and 1/p.
            lower += c3*c3*SCALE//(s3+c3)
            upper -= (s3-(a+b)*c3)*SCALE//(a*b)
    assert lower <= upper
    lo = prefix*exp_bounds(Q(lower, SCALE))[0]
    hi = prefix*exp_bounds(Q(upper, SCALE))[1]
    return lo, hi, lower, upper


def atan_bounds(d):
    partial = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(8))
    return partial, partial+Q(1, 17*d**17)


def check_small(limit):
    primes = primes_through(limit)[1:]
    table = odd_quotients(limit)
    counts = [0, 0, 0, 0]
    index = 0
    for x in reversed(table):
        while index < len(primes) and primes[index] <= x:
            p = primes[index]
            slot = p % 4-1
            counts[slot] += 1
            counts[slot+1] += p
            index += 1
        assert table[x] == tuple(counts)
    lo, hi, _, _ = signed_product(limit, table)
    assert lo < direct(primes) < hi
    print("Control limit, quotient rows, odd primes", limit, len(table), len(primes))


def main():
    for bits in (10, 14):
        check_small(2**bits)
    limit = 2**26
    table = odd_quotients(limit)
    counts = table[limit]
    assert counts[0]+counts[2] == 3_957_808
    lo, hi, lower, upper = signed_product(limit, table)
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo *= 4*a-d
    hi *= 4*b-c
    assert Q(985, 1000) < lo < hi < Q(1015, 1000)
    print("Quotient rows, class counts and sums", len(table), counts)
    print("Log endpoints in 10^-12 units", lower, upper)
    print("Circle product in 10^-12 units", lo*SCALE//1, -(-hi*SCALE//1))


if __name__ == "__main__":
    main()
