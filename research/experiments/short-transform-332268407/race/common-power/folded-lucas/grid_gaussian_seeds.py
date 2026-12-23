"""Independent abscissas for the common Gaussian elliptic sequence."""
from itertools import product
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from grid_gaussian_shared import double, label, norm, recurrence, width_check

SEEDS = (4, 11, 34, 56)
INITIAL = ((30, 1), (-30, 1), (15, 26), (-15, 26))


def locally_possible(classes, p):
    """Primitive solutions of two homogenized descent equations modulo p²."""
    m = p*p
    squares = {(d, unit): {d*x*x % m for x in range(m) if not unit or x % p}
               for d in classes for unit in (0, 1)}
    a, b, c = classes
    for t in range(m):
        shift = 15*t*t % m
        cases = [(0, 0, 0)] if t % p else [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        for i, j, k in cases:
            if any((x-shift) % m in squares[b, j] and (x+shift) % m in squares[c, k]
                   for x in squares[a, i]):
                return True
    return False


def descent():
    choices = [n for n in range(-30, 31) if n and 30 % n == 0]
    triples = [(a, b, c) for a, b, c in product(choices, repeat=3)
               if c > 0 and a*b > 0 and isqrt(a*b*c)**2 == a*b*c]
    sizes = [len(triples)]
    for p in (3, 5):
        triples = [v for v in triples if locally_possible(v, p)]
        sizes.append(len(triples))
    assert sizes == [128, 32, 8]
    for x, z in product(range(-2, 3), range(1, 3)):
        if gcd(x, z) > 1 or x in (0, z, -z):
            continue
        square = 15*x*z*(x*x-z*z)
        assert square < 0 or isqrt(square)**2 != square
    print("Real classes, after mod 9, after mod 25", sizes)


def reduced(x, z):
    divisor = gcd(x, z)
    return x//divisor, z//divisor


def integer_terminal(u, s, d):
    """Construct the actual primitive integer, with no candidate modulus."""
    p, q = (1, 0), (u, 1)
    for bit in bin(d)[2:]:
        x, z = p
        y, w = q
        midpoint = reduced((x*y+z*w)**2, u*(x*w-y*z)**2)
        if bit == "1":
            x, z = q
        twice = reduced((x*x+z*z)**2, 4*x*z*(x*x-z*z))
        p, q = (twice, midpoint) if bit == "0" else (midpoint, twice)
    x, z = p
    for _ in range(s-2):
        x, z = reduced((x*x+z*z)**2, 4*x*z*(x*x-z*z))
    return x*x+z*z


def terminal_mod(u, s, d, m):
    p, q = (fmpz(1), fmpz(0)), (fmpz(u), fmpz(1))
    for bit in bin(d)[2:]:
        x, z = p
        y, w = q
        mid = ((x*y+z*w) % m)**2 % m, u*((x*w-y*z) % m)**2 % m
        p, q = (double(p, m), mid) if bit == "0" else (mid, double(q, m))
    return recurrence(*p, s, m)


def tiny():
    a, b, c = [integer_terminal(u, 4, 11) for u in (4, 11, 56)]
    common = gcd(a, b)
    chosen = gcd(common, c)
    assert common == 257*30_977 and chosen == 30_977
    assert fmpz(257).is_prime() and fmpz(chosen).is_prime()
    assert 257 == 1+16**2 and chosen == 1+(16*11)**2
    for seed, value in [(4, a), (11, b), (56, c)]:
        m = fmpz(common)**2
        assert terminal_mod(seed, 4, 11, m).gcd(m) == gcd(value, int(m))
    for i, j in [(3, 5), (3, 9), (5, 15), (9, 15)]:
        assert gcd(integer_terminal(4, 4, i), integer_terminal(4, 4, j)) == (
            integer_terminal(4, 4, gcd(i, j)))
    print("Primitive integer bits, two-seed gcd, three-seed gcd",
          [v.bit_length() for v in (a, b, c)], common, chosen)


def companions(r):
    for initial in INITIAL:
        for digits in product((-1, 0, 1, 2), repeat=r):
            a, b = initial
            for j, digit in enumerate(digits):
                v = 15 << (3*r+2+j)
                if digit == 2:
                    a, b = a*(1+v*v), b*(1+v*v)
                else:
                    a, b = a-digit*v*b, b+digit*v*a
            n = a*a+b*b
            assert norm(r)*a % n == norm(r)*b % n == 0
            original = initial == (30, 1) and all(abs(t) == 1 for t in digits)
            yield a, n, original


def compare():
    r = 4
    d0 = norm(r)
    w = 7*11*13*17*19
    for s, expected in [(207, (0, 7, 0)), (209, (1, 17, 3)), (375, (2, 7, 2))]:
        width_check(r, s, w)
        scale = w << s
        entries = {(1+2*scale*a+scale**2*n): (orig, n == d0)
                   for a, n, orig in companions(r)}
        assert len(entries) == 4*4**r
        assert {p for p, (orig, _) in entries.items() if orig} == {
            label(r, i, scale) for i in range(1 << r)}
        primes = [p for p in entries if fmpz(p).is_prime()]
        counts = sum(entries[p][0] for p in primes), len(primes), sum(entries[p][1] for p in primes)
        assert counts == expected
        for p in primes:
            for u in SEEDS:
                signs = [int(fmpz(v).jacobi(p)) for v in (u, u-1, u+1)]
                assert signs == [1, -1, -1]
                assert terminal_mod(u, s, w*d0, fmpz(p)) == 0
        if s == 375:
            assert (16*w*w*d0*d0) < 1 << s
            for p in entries:
                assert (pow(fmpz(3), (p-1)//2, fmpz(p)) == p-1) == (p in primes)
        print("s, original primes, expanded primes, same-norm primes", s, *counts)


def target():
    r, s = 23, 117_691_511
    c = norm(r)
    # Full primorial widths verified in grid_gaussian_shared.target().
    w_bits, wc_bits = 48_402_915, 48_406_877
    assert c.bit_length() == 3962
    assert 4+2*w_bits+2*c.bit_length() < s
    n_exp = s-2+wc_bits-1
    assert n_exp == 166_098_385
    assert 52*(1 << r) < (15 << (3*r+2))
    assert (4**r-1)*2//3 < (15 << (3*r+2))**2
    print("Expanded labels, same norm, at least original norm",
          4*4**r, 4*2**r, (4*4**r+4*2**r)//2)
    print("Primitive terminal bits exceed two to the power", 2*n_exp-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    descent()
    tiny()
    compare()
    target()
    print("CPU seconds", round(process_time()-start, 3))
