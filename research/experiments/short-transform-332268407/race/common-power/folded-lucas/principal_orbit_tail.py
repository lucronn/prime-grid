"""Independent size, boundary, point and local-density checks for the norm sieve."""
from math import gcd, isqrt

M = 332_192_807
J = M//4
COUNT = 1 << 26
K = 3*COUNT-1


def high_points(j, upper, low):
    """Direct enumeration by multiples of 2^low at reduced sizes."""
    points = set()
    for k in range(2, upper+1, 3):
        n = 1+(k << (4*j+3))
        for y in range(1 << low, isqrt(n)+1, 1 << low):
            x = isqrt(n-y*y)
            if x*x+y*y == n:
                points.add((k, x if x % 4 == 1 else -x, y))
    return points


def correction_points(j, upper, low):
    m = 4*j+3
    top = isqrt(1+(upper << m))
    result = set()
    for uroot in range(1, isqrt(upper//2)+1):
        if uroot % 3:
            result.add((2*uroot**2, 1, uroot << (2*j+2)))
    for b in range(low, min(m//2, top.bit_length()-1)+1):
        spacing = 1 << (2*b-1)
        bound = (top+1)//spacing
        for u in range(-bound, bound+1):
            if u == 0:
                continue
            x = 1+spacing*u
            for k in range(2, upper+1, 3):
                square = (k << (m-2*b))-(u*u << (2*b-2))-u
                if square <= 0 or square % 8 != 1:
                    continue
                d = isqrt(square)
                if d*d == square:
                    result.add((k, x, d << b))
    return result


def control():
    for j, high, low in [(4, 512, 4), (5, 512, 5), (8, 2048, 10)]:
        points = high_points(j, high, low)
        assert correction_points(j, high, low) == points
        if j == 8:
            assert (1847, 1+(15 << 19), 1241 << 10) in points
        print("j, upper k, minimum b, points", j, high, low, len(points))


def ranges():
    assert M == 4*J+3 and K < 1 << 28
    # x-1 has absolute value below 2^(2J+16) by the size bound.
    assert M+28 < 2*(2*J+16) and M-1 > 2*J+16
    rows = pairs = 0
    boundaries = set()
    for b in range(J, J+9):
        h = 4*b-2-M
        numerator = 1 << max(0, h)
        denominator = 1 << max(0, -h)
        assert M-2*b >= 100 and 2*b-2 >= 100
        width = isqrt(K*denominator//numerator)
        assert width < 1 << 17
        count = positions = 0
        # -u=1 mod 8, u != 1 mod 3. Use both signed residue classes.
        for r in (15, 23):
            first = -width+(r+width) % 24
            for u in range(first, width+1, 24):
                assert (u % 8, u % 3) in {(7, 0), (7, 2)}
                floor, rem = divmod(u*u*numerator, denominator)
                if not rem and floor % 3 == 2 and u < 0 and isqrt(-u)**2 == -u:
                    s = isqrt(-u) << (b-J-2)
                    assert floor == 8*s**4
                    boundaries.add(s)
                count += 1
                positions += COUNT-(floor+1)//3
        print("b, u rows, pairs", b, count, positions)
        rows += count
        pairs += positions
    known = {s for s in range(1, isqrt(isqrt(K//8))+1) if s % 3}
    assert known == boundaries and len(known) == 47
    ordinary = {r for r in range(1, isqrt(K//2)+1) if r % 3}
    assert len(ordinary) == 6689 and {2*s*s for s in known} <= ordinary
    assert (rows, pairs) == (17838, 798037878208)
    print("total rows, pairs, x=1, extra points", rows, pairs, len(ordinary), len(known))


def prime_count(x):
    """Sieve only the distinct floor quotients of x, in descending order."""
    root = isqrt(x)
    bounds = [x//d for d in range(1, root+1)]
    bounds.extend(range(bounds[-1]-1, 0, -1))
    counts = {v: v-1 for v in bounds}
    for p in range(2, root+1):
        before = counts[p-1]
        if counts[p] == before:
            continue
        square = p*p
        for v in bounds:
            if v < square:
                break
            counts[v] -= counts[v//p]-before
    return counts[x]


def local_checks():
    checks = 0
    for p in range(5, 200, 2):
        if any(p % a == 0 for a in range(3, isqrt(p)+1, 2)):
            continue
        squares = {a*a % p for a in range(1, p)}
        for b in (2, 3, J, J+8):
            beta = pow(2, 2*b-2, p)
            alpha = pow(2, M-2*b, p)
            for k in range(p):
                n = (1+k*pow(2, M, p)) % p
                if not n:
                    continue
                count = sum((alpha*k-beta*u*u-u) % p in squares for u in range(p))
                chi_n = 1 if n in squares else -1
                chi_sign = 1 if p-1 in squares else -1
                assert 2*count == p-1-chi_sign-chi_n
                checks += 1

    for b in range(2, 25):
        # The special b=2 correction contributes four modulo eight.
        u = 3 if b == 2 else 15
        assert u % 3 == 0
        value = (2*pow(2, M-2*b, 24)-u-u*u*pow(2, 2*b-2, 24)) % 24
        assert value == 1 and gcd(value, 6) == 1

    x = 100_000_000
    primes = prime_count(x)-2
    assert primes == 5_761_453 and x < 1 << 27
    length_bits = M//2-3
    assert 5+27*primes < length_bits
    lower = length_bits-1-primes-81
    assert lower == 160_334_865
    print("local checks, primes, lower exponent", checks, primes, lower)


if __name__ == "__main__":
    control()
    ranges()
    local_checks()
