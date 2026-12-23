"""Cubic Fourier component of the first three Hecke children."""

from functools import cache
from math import gcd, isqrt

from quadratic_line_radius_strip_primitive_hecke import eta, euler_product, vector as plain_vector
from structure import primes_through


STURM = 189
INPUT = range(1, STURM+1, 3)
OUTPUT = range(2, STURM+1, 3)
# Elements 0,1,z,z+1, with z^2=z+1 and addition by XOR.
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
CHAR = (0, 1, 3, 0, 2, 2, 0, 3, 1)


def coefficients(limit):
    size = limit//3
    base = euler_product(size, (1, 4, 8))
    low, high = base, 0
    k = 1
    while 3*k*(3*k-1)//2 <= size:
        for sign in (-1, 1):
            h = k*(3*k+sign)//2
            shifted = base << (3*h)
            if h % 3 != 1:
                low ^= shifted
            if h % 3:
                high ^= shifted
        k += 1
    mask = (1 << (size+1)) - 1
    low = (low & mask).to_bytes(size//8+1, "little")
    high = (high & mask).to_bytes(size//8+1, "little")
    data = bytearray(limit+1)
    for n in range(2, limit+1, 3):
        j, r = divmod(n//3, 8)
        data[n] = ((low[j] >> r) & 1) + 2*((high[j] >> r) & 1)
    return data


@cache
def divisor_squares(n):
    return [d*d for d in range(1, n+1, 2) if n % d == 0]


def hecke(twisted, n):
    """Pack both binary components of T_n G at every possible Sturm index."""
    assert n % 3 == 1
    vector = 0
    for j, r in enumerate(OUTPUT):
        value = 0
        for square in divisor_squares(gcd(n, r)):
            value ^= twisted[n*r//square]
        vector |= value << (2*j)
    return vector


def product_vector(twisted, n, m):
    vector = 0
    for square in divisor_squares(gcd(n, m)):
        vector ^= hecke(twisted, n*m//square)
    return vector


def algebra(twisted):
    """Represent all binary sums of the independent operators by bit masks."""
    indices = []
    span = {0: 0}
    for n in INPUT:
        v = hecke(twisted, n)
        if v not in span:
            bit = 1 << len(indices)
            span.update({x ^ v: mask | bit for x, mask in span.items()})
            indices.append(n)
    assert indices == [1, 4, 7, 10, 13, 16, 22]
    products = [[span[product_vector(twisted, n, m)] for m in indices] for n in indices]

    def multiply(left, right):
        answer = 0
        for i, row in enumerate(products):
            if left & (1 << i):
                for j, value in enumerate(row):
                    if right & (1 << j):
                        answer ^= value
        return answer

    squares = [row[i] for i, row in enumerate(products)]
    print("basis", indices, "square masks", squares)
    for t in span.values():
        square = multiply(t, t)
        assert multiply(square, square) == square
    return span, multiply


def power_checks(twisted):
    span, multiply = algebra(twisted)
    split = 0
    for p in primes_through(1024):
        if p % 3 == 1:
            split += 1
            t = span[hecke(twisted, p)]
            square = multiply(t, t)
            assert multiply(multiply(square, square), square) == square
    print("split primes", split)
    for q, bad, good in ((7, 3, 6), (31, 2, 3)):
        t = span[hecke(twisted, q)]
        powers = [1, t]
        for e in range(2, good+1):
            powers.append(multiply(t, powers[-1]) ^ powers[-2])
        assert powers[bad] != powers[bad-2] and powers[good] == powers[good-2]
        assert powers[bad] == span[hecke(twisted, q**bad)]
        print("T(q^j) masks for q =", q, powers)
    assert plain_vector(eta(31*21), 31) == 0


def support(A, screen=1, modulus=9, target_scale=None):
    """Independent positive norm sum. Return sign classes having odd parity."""
    odd_squares = {x*x for x in range(1, isqrt(A)+1, 2)}
    answers = set()
    for u in range(1, isqrt((A-1)//3)+1, 2):
        if u % 3 == 0 or gcd(u, screen) > 1:
            continue
        N = A-3*u*u
        if target_scale is not None and N*target_scale**2 % 81 != 1:
            continue
        if sum(N-12*y*y in odd_squares for y in range(1, isqrt(N//12)+1, 2)) % 2:
            answers ^= {min(u % modulus, -u % modulus)}
    return answers


def direct_checks(data):
    for n in OUTPUT:
        value = 0
        for r in support(8*n):
            value ^= CHAR[r]
        assert value == data[n]
    for q, bad, good in ((7, 3, 6), (31, 2, 3)):
        for e in (bad, good):
            for m in (2, 5, 11):
                higher = support(8*m*q**e)
                lower = support(8*m*q**(e-2))
                scaled = {min(q*r % 9, -q*r % 9) for r in lower}
                delta = higher ^ scaled
                if m == 2:
                    print("q, e, upper, scaled lower, discrepancy", q, e, higher, scaled, delta)
                    assert bool(delta) == (e == bad)
                if e == good:
                    assert not delta
    p = 13
    assert support(p**6 * (p+3), p) == {min(p**3 % 9, -p**3 % 9)}


def deeper_check():
    for q, e in ((7, 6), (31, 3)):
        A = 16*q**e
        higher = support(A, modulus=27)
        lower = support(A//(q*q), modulus=27)
        scaled = {min(q*r % 27, -q*r % 27) for r in lower}
        delta = higher ^ scaled
        assert support(A, screen=q, modulus=27) == delta
        print("mod 27 q, e, upper, scaled lower, discrepancy", q, e, higher, scaled, delta)
        A = 40*q**e
        assert A % 9 == 4 and A % 16 == 8
        higher = support(A, modulus=27, target_scale=1)
        lower = support(A//(q*q), modulus=27, target_scale=q)
        scaled = {min(q*r % 27, -q*r % 27) for r in lower}
        delta = support(A, screen=q, modulus=27, target_scale=1)
        assert not higher and scaled == delta == ({13} if q == 7 else {4})
        print("N=1 mod81 q, e, A, upper, scaled lower", q, e, A, higher, scaled)


if __name__ == "__main__":
    raw = coefficients(1024*STURM)
    twisted = bytearray(MUL[CHAR[n % 9]][value] for n, value in enumerate(raw))
    power_checks(twisted)
    direct_checks(raw)
    deeper_check()
