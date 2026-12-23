"""Exact collapse of the complete period matrix for two families."""
from collections import Counter
import json
from math import gcd, isqrt
from pathlib import Path
import sys

from flint import fmpz

START = 52_397_582


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def input_at(c, k):
    y = c * 3**k
    x = y*y
    return y, x, x*x-x+1


def digits(c, k):
    _, x, _ = input_at(c, k)
    yield 2*(x-1)//c
    q = x//c
    for _ in range(2*k):
        yield 2*(x//q)-1
        yield 1
        yield 2*(q//3)-1
        q //= 3
    check(q == c, "open cycle")


def period_matrix(c, k, modulus):
    """Return the four entries modulo any modulus coprime to 6."""
    y = c * pow(3, k, modulus) % modulus
    x = y*y % modulus
    n = (x*x-x+1) % modulus

    def product(left, right):
        a, b = left
        h, t = right
        return (a*h+n*b*t) % modulus, (a*t+b*h) % modulus

    # Coordinates in the algebra with formal square root squaring to n.
    value = (1, 0)
    root = (2*x-1, 2)
    for bit in bin(2*k)[2:]:
        value = product(value, value)
        if bit == "1":
            value = product(value, root)
    scale = pow(c*pow(3, 2*k, modulus), -1, modulus)
    a, b = product(((x-1)*scale, scale), value)
    return ((a+(x-1)*b) % modulus, x*b*pow(c, -1, modulus) % modulus,
            c*b % modulus, (a-(x-1)*b) % modulus)


def reduced(c, k, n, y, x):
    """At the discriminant, a linear expression suffices for both coordinates."""
    a = (-1)**k * y**3 % n
    b = a*(4*k-(8*k+3)*x)*pow(3, -1, n) % n
    return ((a+(x-1)*b) % n, x*b*pow(c, -1, n) % n, c*b % n,
            (a-(x-1)*b) % n)


def obstruction(c, k):
    """Exact gcd of the lower left entry with N, without constructing N."""
    r = 16*k*k+12*k+3
    x = c*c*pow(9, k, r) % r
    return gcd(r, (8*k+3)*x-4*k, x*x-x+1)


def direct_period(c, k):
    """Extract quotients and multiply their matrices without using block formulas."""
    y, x, n = input_at(c, k)
    root = isqrt(n)
    p, q = x-1, c
    initial = (p, q)
    entries = []
    a, b, h, t = 1, 0, 0, 1
    while True:
        digit = (root+p)//q
        entries.append(digit)
        a, b, h, t = a*digit+b, a, h*digit+t, h
        p = digit*q-p
        q, remainder = divmod(n-p*p, q)
        check(remainder == 0 and q > 0, "quadratic recurrence")
        if (p, q) == initial:
            break
        check(len(entries) <= 6*k+1, "period overrun")
    check(entries == list(digits(c, k)), "quotients")
    check(a*t-b*h == -1, "negative norm")
    for modulus in (n, 101*103, 1_000_000_007):
        expect = tuple(v % modulus for v in (a, b, h, t))
        check(period_matrix(c, k, modulus) == expect, "period matrix")
    check(reduced(c, k, n, y, x) == period_matrix(c, k, n), "nilpotent reduction")
    check(gcd(h, n) == obstruction(c, k), "obstruction")
    return n


def verify_order(c, k, power):
    _, _, n = input_at(c, k)
    modulus = n**power
    matrix = period_matrix(c, k, modulus)
    expected = 4*modulus//gcd(matrix[2], modulus)
    identity = (1, 0, 0, 1)

    def mul(left, right):
        a, b, h, t = left
        e, f, u, v = right
        return tuple(z % modulus for z in (a*e+b*u, a*f+b*v, h*e+t*u, h*f+t*v))

    def at(exponent):
        value = identity
        for bit in bin(exponent)[2:]:
            value = mul(value, value)
            if bit == "1":
                value = mul(value, matrix)
        return value

    check(at(expected) == identity, "order")
    for prime, _ in fmpz(expected).factor():
        check(at(expected//int(prime)) != identity, "nonminimal order")
    return expected


def controls():
    count = Counter()
    hits = []
    for c in (1, 2):
        for k in range(1, 41):
            n = direct_period(c, k)
            count["periods"] += 1
            count["quotients"] += 6*k+1
            if k <= 8 or (c, k) == (2, 28):
                for power in (1, 2, 3):
                    verify_order(c, k, power)
                    count["orders"] += 1
        for k in range(1, 65):
            _, x, n = input_at(c, k)
            prime = bool(fmpz(n).is_prime())
            check((pow(5, (n-1)//3, n) == x-1) == prime, "cubic power")
            count["cubic"] += 1
            if prime:
                hits.append([c, k])
            elif obstruction(c, k) == 1:
                count["composites_with_maximal_order"] += 1
    # Independent tests also cover even X outside the two Pell families.
    for ell in range(3, 14):
        f = 3**ell
        for u in range(2, 700, 2):
            if u*u+u >= f:
                break
            x = f*u
            if x % 5 not in (1, 4):
                continue
            n = x*x-x+1
            prime = bool(fmpz(n).is_prime())
            check((pow(5, (n-1)//3, n) == x-1) == prime, "even cubic")
            count["other_even_inputs"] += 1
            count["other_even_primes"] += prime
    return dict(counts=dict(count), primes=hits)


if __name__ == "__main__":
    report = controls()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(json.loads(path.read_bytes()) == report, "control record changed")
    print(report)
