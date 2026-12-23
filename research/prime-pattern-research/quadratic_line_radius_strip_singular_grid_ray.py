"""Fixed 31-lift, binary ray sign and full-wheel sampling bound."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import ceil, gcd, isqrt, prod

import numpy as np
from flint import fmpz

from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_ternary_line import log_interval
from structure import primes_through


L = 332_192_807
Y = 2**25


def ray(q, u):
    assert q % 2 and u % 2
    return -(1 if u % 8 in (1, 7) else -1)*(1 if q % 4 == 1 else -1)


def form(u, v):
    return 2*u*u+u*v+4*v*v


def correction(b):
    answer = Counter()
    for y in range(1, isqrt(8*b//31)+1, 2):
        square = 8*b-31*y*y
        x = isqrt(square)
        if x*x == square:
            answer[square % 16] += 1
    return answer


def formula_checks():
    seen = {}
    for u in range(-19, 20, 2):
        for v in range(-9, 10, 2):
            q = form(u, v)
            if q <= 251 and q != 31 and fmpz(q).is_prime():
                sign = ray(q, u)
                assert seen.setdefault(q, sign) == sign
    products = []
    exceptions = 0
    for n in range(1, 4):
        for factors in combinations(sorted(seen), n):
            b = prod(factors)
            if b >= 50_000 or b % 3 != 1:
                continue
            counts = correction(b)
            sign = prod(seen[q] for q in factors)
            if n == 1:
                sign *= 1 if b % 8 in (1, 7) else -1
                exceptions += (sign != seen[b])
            assert counts[9] % 2 == (sign == 1) and counts[1] % 2 == (sign == -1)
            assert counts[1]+counts[9] == (2**(n+1)+2*(-1)**(n+1))//6
            products.append((b, sign, n))
    principal = [q for q in primes_through(251) if q % 3 == 1 and
                 any(isqrt(q-31*y*y)**2 == q-31*y*y for y in range(1, isqrt(q//31)+1))]
    bad = [q for q in principal if sum(correction(q).values()) % 2 == 0]
    assert exceptions and bad
    print("Small forms, products, single exceptions, principal failures",
          len(seen), len(products), exceptions, bad)
    return sorted(products)


def polynomial():
    checks = 0
    for n in range(2, 13):
        for mask in range(1 << n):
            state = Counter({(0, 0): 1})
            for j in range(n):
                more = Counter({((i+1) % 3, h ^ (mask >> j & 1)): w
                                for (i, h), w in state.items()})
                state.update(more)
            assert state[(-n-1) % 3, 0] % 2 == 1
            assert state[(-n-1) % 3, 1] % 2 == 0
            checks += 1
    print("Subset parity patterns", checks)


def small_rows(products):
    selected = [[b for b, sign, n in products if sign == choice and n >= 2 and b < 4000][:4]
                for choice in (1, -1)]
    print("Small product choices", selected)
    assert all(len(group) == 4 for group in selected)
    for j in (1, 2):
        stats = Counter()
        for group, target in zip(selected, (1, 0)):
            for b in group[:4 if j == 1 else 1]:
                A = 8*b*31**(2*j)
                bits = Counter()
                half = deeper = 0
                for v in range(1, isqrt(A-1)+1, 2):
                    if gcd(v, 93) != 1:
                        continue
                    label = A-v*v
                    bit = divisor_mark(label)
                    bits[v*v % 16] ^= bit
                    if v*v % 16 == 9:
                        prime = int(fmpz(label).is_prime())
                        assert prime <= bit
                        stats["visits"] += 1
                        stats["prime"] += prime
                        stats["extra"] += bit-prime
                        half ^= bit*(2*label > A)
                        deeper ^= bit*(label % 32 == 31)
                assert bits[9] == target and bits[1] == 1-target
                stats["half fails"] += half != target
                stats["mod32 fails"] += deeper != target
        print("Height", j, dict(stats))


def stock(count):
    items = {}
    u = 4097
    while len(items) < count:
        for v in range(1, 128, 2):
            q = form(u, v)
            if q > Y and fmpz(q).is_prime():
                item = (u, v)
                assert items.setdefault(q, item) == item
                if len(items) == count:
                    break
        u += 2
    return [(q, u, v) for q, (u, v) in items.items()]


def symbols(items, wheel):
    """Pack one bit per sign by rows, then transpose in bounded storage."""
    q = np.asarray([r for r, _, _ in items], dtype=np.int64)
    flags = np.empty((len(items), len(wheel)+1), dtype=np.uint8)
    target = 0
    for i, p in enumerate(wheel):
        roots = np.arange(1, (p+1)//2, dtype=np.int64)
        nonsquare = np.ones(p, dtype=np.uint8)
        nonsquare[roots*roots % p] = 0
        flags[:, i] = nonsquare[q % p]
        if p != 3 and not nonsquare[8 % p]:
            target |= 1 << i
    flags[:, -1] = [ray(r, u) < 0 for r, u, _ in items]
    packed = np.packbits(flags, axis=1, bitorder="little")
    return [int.from_bytes(row, "little") for row in packed], target


def solve(columns, dimension, target):
    basis = {}
    for i in range(2, len(columns)):
        x, chosen = columns[i], 1 << i
        while x:
            pivot = x.bit_length()-1
            if pivot not in basis:
                basis[pivot] = x, chosen
                break
            row, coeffs = basis[pivot]
            x ^= row
            chosen ^= coeffs
        if len(basis) == dimension:
            break
    assert len(basis) == dimension
    result = 3
    x = target ^ columns[0] ^ columns[1]
    while x:
        row, coeffs = basis[x.bit_length()-1]
        x ^= row
        result ^= coeffs
    return result, i+1


def lift(b):
    l2, h2 = log_interval(3)
    # log(31) = 5 log(2) - log(32/31).
    small, large = log_interval(63)
    lo, hi = 5-large/l2, 5-small/h2
    n = b.bit_length()
    j = ceil((L+1-n-2)/(2*lo))
    assert n+2+2*j*lo >= L+1 and n+3+2*j*hi < L+12
    return j


def local_wheel(limit):
    wheel = [p for p in primes_through(limit) if p not in (2, 31)]
    dim = len(wheel)+1
    items = stock(dim+2+64)
    columns, target = symbols(items, wheel)
    mask, used = solve(columns, dim, target)
    selected = [row for i, row in enumerate(items) if mask >> i & 1]
    b = prod(q for q, _, _ in selected)
    assert len(selected) >= 2 and b % 3 == 1
    assert all(form(u, v) == q and q > Y and fmpz(q).is_prime() for q, u, v in selected)
    # Verify the orientation bit via the cube generator in the odd component.
    sign = 1
    for q, u, v in selected:
        odd = pow(u+4*v, 3, 8)
        sign *= (1 if odd in (1, 7) else -1)*(-1)**((q-1)//2)
    assert sign == 1
    assert all(pow(8*b, (p-1)//2, p) == p-1 for p in wheel if p != 3)
    j = lift(b)
    print("Wheel, dimension, columns used, factors, bits, j, b mod 10^12",
          limit, dim, used, len(selected), b.bit_length(), j, b % 10**12)


def large_stock():
    x = 2**80
    dim, draws = 2_063_688, 2_100_000
    pi = F("3.14")
    disc = 6*(4+(48_574_161+2+3)*F(".694"))
    assert disc < 203_000_000
    bracket = 12*(F(56, 8*pi)+1/(4*pi)+F(6, 55))+(1/(2*pi)+F(3, 55))*disc
    assert bracket < 44_000_000
    delta = (2**40*bracket+6*(Y+2))*56/(x-2)
    assert delta < F(".0023")
    # log_2(1+δ) ≤ δ/log(2), log(2)>.693.
    lost = dim-draws+draws*F(".0023")/F(".693")
    assert lost < -29_000
    assert (dim+2)*80 < 166_000_000
    accepted = (1-F(".0023"))*(x-2)/(3*56)
    print("Discriminant, bracket, error, failure exponent", ceil(disc), ceil(bracket), float(delta), float(lost))
    print("Sampling, accepted odd trials, matrix bytes, factors bit cap",
          draws, ceil(draws*x/2/accepted), ceil(draws*dim/8), (dim+2)*80)
    print("Naive expected XORs, one-pass seconds at 320 GB/s",
          float(F(dim**3, 6)), float(F(draws*dim, 8*320*10**9)))


if __name__ == "__main__":
    large_stock()
    rows = formula_checks()
    polynomial()
    small_rows(rows)
    for bound in (1024, 4096, 16384):
        local_wheel(bound)
