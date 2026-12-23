"""Exact dyadic cyclotomic flat witnesses and checks of the size arguments."""
from collections import Counter
from time import process_time

from flint import fmpz, fmpz_poly


M = 332_192_807
T = 110_730_946
X = fmpz_poly([0, 1])


def bar(a):
    return [a[0]] + [-x for x in a[:0:-1]]


def check(n, a):
    """Accept an untrusted integer vector in the D² progression."""
    d = len(a)
    if d < 4 or d & (d-1) or not (1 < n < d**3//2) or (n-1) % (d*d):
        return False
    if not (any(a[0::2]) and any(a[1::2])):
        return False
    return (fmpz_poly(a)*fmpz_poly(bar(a))) % (X**d+1) == n


def direct_correlations(a):
    d = len(a)
    return [sum(a[i]*a[i-j]*(1 if i >= j else -1) for i in range(d)) for j in range(d)]


def factors(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def jacobi(p, d):
    """Expensive existence construction, given a prime and 2d | p-1."""
    orders = list(factors(p-1))
    g = next(g for g in range(2, p) if all(pow(g, (p-1)//q, p) != 1 for q in orders))
    log = [0]*p
    x = 1
    for j in range(p-1):
        log[x] = j
        x = (x*g) % p
    a = [0]*d
    for x in range(2, p):
        i = (log[x]+log[1-x]) % (2*d)
        a[i % d] += 1 if i < d else -1
    root = pow(g, (p-1)//(2*d), p)
    assert sum(c*pow(root, i, p) for i, c in enumerate(a)) % p == 0
    assert sum(c*pow(-root, i, p) for i, c in enumerate(a)) % p != 0
    return a


def scaled():
    total = Counter()
    generation = verification = 0.0
    for d in (8, 16, 32, 64, 128):
        for h in range(1, d//2):
            n = 1+h*d*d
            primes = list(factors(n))
            assert bool(fmpz(n).is_prime()) == (primes == [n])
            if primes != [n]:
                total["composite"] += 1
                for q in primes:
                    assert q % d not in (1, d-1)
                    assert any(pow(q, 1 << j, 2*d) == d+1 for j in range(d.bit_length()))
                    total["factors"] += 1
                continue
            start = process_time()
            a = jacobi(n, d)
            middle = process_time()
            assert check(n, a)
            generation += middle-start
            verification += process_time()-middle
            assert direct_correlations(a) == [n]+[0]*(d-1)
            assert sum(c != 0 for c in a) >= d.bit_length()
            total["prime"] += 1
            a[0] += 1
            assert not check(n, a)
    print("scaled", dict(total), "CPU generation", generation, "check", verification)


def examples():
    a = [-1, -8, 8, 0, 0, -2, -6, -8, 0, 0, -2, -2, 4, 0, 0, 0]
    assert check(257, a)
    assert direct_correlations(a) == [257]+[0]*15
    print("257 support", sum(map(bool, a)), "Jacobi", sum(map(bool, jacobi(257, 16))))
    # A constant-norm vector alone can accept composites.
    b = [0]*8
    b[0] = 1
    b[4] = 8
    assert direct_correlations(b) == [65]+[0]*7 and not check(65, b)
    # Independent example at conductor 128, using only the norm square class.
    beta = sum((X**j for j in [0, 4, 13, 17, 21, 24, 30, 33, 42]), fmpz_poly())
    norm = (X**64+1).resultant(beta)
    assert norm == 257**5 and 257 < 129**2
    assert norm**13 == 257**65
    assert 5**64 > 2**64 * 257**6
    print("second 257 norm", norm)


def bounds():
    assert 2*T <= M and 3*T-1 == M+30
    print("support at least", T+1, "uncompressed index bits", T*(T+1))
    # A squared Vandermonde for G*G gives a uniform root separation.
    w = 1_000_000
    n = 2*w
    assert n < 2**21
    gap = (4*w-2)*16 + (w+1)*21
    baker = 8*w+4+48+40+2+4+28+27
    assert T-gap > baker+2
    print("binary gap exponent", gap, "logarithm bound exponent", baker)
    # The one-odd-coefficient p-adic check for products and ratios.
    width = 13_841_336
    assert width < 2**24 and 8*width+222 < T-24
    print("2-adic width", width, "slack", T-24-(8*width+222))


if __name__ == "__main__":
    bounds()
    examples()
    scaled()
