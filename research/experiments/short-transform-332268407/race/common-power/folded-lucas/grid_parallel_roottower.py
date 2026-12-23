"""Exact short terminal checks on square and generalized Fermat Proth labels."""
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz


def square_grid():
    m = 332_192_810
    assert m % 4 == 2
    found = []
    for x in range(1024):
        row = 6*x+1
        for y in range(1024):
            h = row*(402_653_185+6*y)
            s = isqrt(h)
            if s*s == h:
                found.append((x,y,s))
    assert found == [(148,116,598297)]
    s = found[0][-1]
    wheel = prod(p for p in range(2, 16_382) if fmpz(p).is_prime())
    assert gcd(1+s*s*pow(2,m,wheel), wheel) == 1
    assert (s*pow(2,m//2,3)) % 3 == 2
    p = 685_169
    assert fmpz(p).is_prime()
    assert (1+s*s*pow(2,m,p)) % p == 0
    reduced_exp = s*s*pow(2,m-2,p-1) % (p-1)
    assert pow(3,reduced_exp,p) == 569_847
    assert s*pow(2,m//2,p) % p == 448_702
    print("Original grid square, divisor", found[0], p)
    # Resultant ceiling for ratios linear in 2^(m/2) at an eighth root.
    bits = (m-2)//8-22
    assert 2+4*(42+2*bits+2) <= m < 2+4*(42+2*(bits+1)+2)
    print("Minimum coefficient bit bound for a linear eighth-root formula", bits+1)
    seen = prime = positive = 0
    for shift in range(2,13):
        for s in range(1,1 << shift,2):
            if not s % 3:
                continue
            b = s << shift
            n = b*b+1
            target = b if b % 3 == 2 else n-b
            value = pow(3,n//4,n)
            flag = bool(fmpz(n).is_prime())
            assert (value == target) == flag
            assert (value in (b,n-b)) == flag
            seen += 1
            prime += flag
            positive += flag and target == b
    print("Square controls, primes, positive sign", seen, prime, positive)


def recognized(y, n, a, k, v, middle):
    """Membership in the 2K sparse odd powers, using the centered value."""
    z = min(y, n-y)
    if not z:
        return False
    shift = (z & -z).bit_length()-1
    r, remainder = divmod(shift-(a-1)//2, a)
    if remainder or r < 0 or r >= (1 << (k-1)):
        return False
    u = v**(4*r+2)
    return abs((z >> shift)-middle*u) == u


def root_sets():
    checks = 0
    for a, odd in ((3,1), (11,5), (17,13)):
        for k in range(2,9):
            v = fmpz(odd)
            K = 1 << k
            b = v**4 << a
            t = v*v << ((a-1)//2)
            X = b**(K//4)
            middle = X*X
            n = middle*middle+1
            root = t*(X-X**3) % n
            assert root*root % n == b and pow(root,2*K,n) == n-1
            actual = {root*pow(b,i,n) % n for i in range(2*K)}
            wanted = {sign*t*b**r*(middle+offset) % n for r in range(K//2)
                      for sign in (-1,1) for offset in (-1,1)}
            assert actual == wanted and len(actual) == 2*K
            for y in actual:
                assert recognized(y,n,a,k,v,middle)
            checks += len(actual)
    print("Exact root comparisons", checks)


def samples():
    pairs = [(a,v) for a in range(3,44,2) for v in range(1,448,2)
             if v**4 < 1 << a and v % 3]
    cases = []
    for k in range(2,7):
        K = 1 << k
        hits = 0
        chosen = pairs[:1000 >> (k-2)]
        for a, odd in chosen:
            v = fmpz(odd)
            b = v**4 << a
            middle = b**(K//2)
            n = middle*middle+1
            assert n % 24 == 17
            power = (n-1) >> (k+2)
            y = pow(fmpz(3), power, n)
            if n.bit_length() < 512:
                assert y == pow(3, int(power), int(n))
            expected = bool(n.is_prime())
            assert (pow(y, 2*K,n) == n-1) == recognized(y,n,a,k,v,middle) == expected
            hits += expected
            cases.append((n,a,k,v,middle,power,y))
        print("k, controls, primes", k, len(chosen), hits)
    return cases


def compare(cases):
    expected = 22
    three = fmpz(3)
    times = [[] for _ in range(4)]
    for cycle in range(4):
        for i in range(4):
            test = (cycle+i)%4
            start = process_time()
            hits = 0
            for n,a,k,v,middle,exponent,y in cases:
                if test == 0:
                    hits += pow(y, 2 << k, n) == n-1
                elif test == 1:
                    hits += recognized(y,n,a,k,v,middle)
                elif test == 2:
                    hits += pow(three, n >> 1, n) == n-1
                else:
                    hits += recognized(pow(three,exponent,n),n,a,k,v,middle)
            times[test].append(1000*(process_time()-start))
            assert hits == expected
    print("Median CPU ms, tail power, tail recognition, full Euler, full shortcut",
          *(round(median(t),4) for t in times))


def prize_shape():
    k, a, v = 20, 223, 2**24+1
    K = 1 << k
    assert v**4 < 1 << a and v % 3 != 0
    bits = K*(a+4*arb(v).log()/arb(2).log())
    digits = bits*arb(2).log()/arb(10).log()
    assert digits > 100_000_000
    print("Target log2(n-1), log10(n-1)", bits, digits)
    print("Ordinary squares, saved, share", int(bits.floor().unique_fmpz())-1, k+1,
          float((k+1)/(bits-2)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start_time = process_time()
    square_grid()
    root_sets()
    compare(samples())
    prize_shape()
    print("CPU seconds",round(process_time()-start_time,3))
