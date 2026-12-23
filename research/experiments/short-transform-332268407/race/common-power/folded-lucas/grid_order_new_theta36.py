"""A seven-bit read of eta(6 tau)^4 and finite checks for a randomized grid."""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_order_new import affine, ladder
from grid_parallel_sqjointcmread import CHI12, euler


def candidate(z):
    return z**4-z*z+1


def scale():
    limit = 1 << 25
    prime = np.ones(limit, dtype=bool)
    prime[:2] = False
    for q in range(2, isqrt(limit)+1):
        if prime[q]:
            prime[q*q::q] = False
    count = int(prime[1::12].sum())
    assert count == 515_654
    k, a, window = 83_048_205, 12_003_158, 28_000_000
    power = a*arb(11).log()/arb(2).log()
    assert 2*power > k+2 and power < 41_524_105
    assert 41_524_105+25*count+7+window+1 < k
    digits = arb(2).log()/arb(10).log()
    assert (4*k-1)*digits > 100_000_002 and (4*k+4)*digits < 100_000_005
    small, medium = 10_000_000, 27_682_736
    assert 12*medium > 4*(k+1)
    assert 2*small < medium and medium+26+6-window < -300_000
    assert 26+4-3*small < -300_000

    def tail(e):
        return Fraction(1, limit**e)+Fraction(1, 12*(e-1)*limit**(e-1))

    bound = (1 << 26)*(4*tail(8)+8*tail(4)**2)+Fraction(1, 1 << 256)
    assert bound < Fraction(2903, 10**43) < Fraction(1, 1 << 128)
    print("Wheel count, log2(11^a), upper probability", count, power, float(bound))


def partitions(total, low=1):
    if not total:
        yield ()
    for n in range(low, total+1):
        for rest in partitions(total-n, n):
            yield (n,)+rest


def low_weights():
    cases = [es for total in range(2, 19) for es in partitions(total)
             if prod(e+1 for e in es) % 48 == 2]
    assert cases == [(1, 4, 4), (1, 6, 6), (4, 9), (1, 4, 4, 4, 4)]
    for es in cases[:3]:
        es = sorted(es, key=lambda e: e % 2, reverse=True)
        possible = set()
        for residues in product(range(4), repeat=len(es)):
            total = sum(a*e for a, e in zip(residues, es, strict=True))
            if total % 2:
                continue
            normalized = 0
            for flips in product(range((es[0]+1)//2), *(range(e+1) for e in es[1:])):
                part = sum(a*k for a, k in zip(residues, flips, strict=True))
                normalized += 1+24*part*(total-part)
            possible.add(normalized % 96)
        assert 1 not in possible
        print("Exponents, possible normalized residues", es, sorted(possible))


def jacobi(z):
    w, n = z*z, candidate(z)
    total = 0
    visible = []
    terms = 0
    for d in range(1, isqrt(4*n//3)+1, 2):
        square = 4*n-3*d*d
        s = isqrt(square)
        if s*s != square:
            continue
        weight = CHI12[s % 12] * (1 if d % 4 == 1 else -1) * d
        total += weight
        terms += 1
        if d <= z or 2*abs(d-w) <= z:
            visible.append((d, weight))
    assert visible == [(1, 1), (w, w)]
    assert total % 48 == ((w+1)//2*terms) % 48
    return total


def series():
    length = 1 << 17
    e = euler(1, length, 192)
    e2 = e.mul_low(e, length)
    eta = e2.mul_low(e2, length)
    norms = np.zeros(length, dtype=np.int64)
    for x in range(1, isqrt(6*length)+1):
        if x % 3 == 0:
            continue
        y = np.arange((x+1) % 2, isqrt((6*length-x*x)//3)+1, 2)
        terms = (x*x+3*y*y-1)//6
        signed = x if x % 3 == 1 else -x
        norms[terms] += 2*signed
        if x % 2:
            norms[terms[0]] -= signed
    assert all(int(eta[i]) == int(v) % 192 for i, v in enumerate(norms))
    tested = primes = raw = 0
    for z in range(7, 257, 2):
        if z % 3 == 0:
            continue
        n, w = candidate(z), z*z
        value = jacobi(z)
        if (n-1)//6 < length:
            assert value == norms[(n-1)//6]
        prime = bool(fmpz(n).is_prime())
        assert ((value-w-1) % 192 == 0) == prime
        if prime:
            assert value == w+1
        tested += 1
        primes += prime
        raw += (value-w-1) % 4 == 0
    print("Dense coefficients, direct quartics, primes, passes mod 4", length, tested, primes, raw)


def multiply(first, second):
    a, b = first
    c, d = second
    return a*c-3*b*d, a*d+b*c


def repeated(z, primes, exponent, passes):
    """Use explicit powers and prove the supplied remaining norm prime."""
    exponents = (exponent,)*len(primes) if isinstance(exponent, int) else exponent
    powers = prod(p**e for p, e in zip(primes, exponents, strict=True))
    n = candidate(z)
    core, remainder = divmod(n, powers)
    assert z % 90 == 67 and not remainder and core > max(primes) and fmpz(core).is_prime()
    x, y = (z*z+1)//2, (z*z-1)//2
    classes = [(1, 0)]
    recurrence = 1
    for p, e in zip(primes, exponents, strict=True):
        a, b = {13: (1, 2), 73: (-5, 4), 97: (7, 4), 193: (1, 8)}[p]
        assert fmpz(p).is_prime() and a*a+3*b*b == p and a % 3 == 1
        pos = [(1, 0)]
        prev, value = 0, 1
        for _ in range(e):
            pos.append(multiply(pos[-1], (a,b)))
            prev, value = value, 2*a*value-p*prev
        recurrence *= value
        group = [multiply(left, (u, -v)) for left, (u, v) in zip(pos, reversed(pos), strict=True)]
        classes = [multiply(u,v) for u in classes for v in group]
    residues = [multiply((x,y), (a,-b)) for a,b in classes]
    [(a,b)] = [(u//powers,v//powers) for u,v in residues if u % powers == v % powers == 0]
    assert a*a+3*b*b == core and a % 3 == 1
    points = {multiply((a,b), pair) for pair in classes}
    assert len(points) == len(classes) and (x,y) in points
    assert all(u*u+3*v*v == n and u % 3 == 1 for u,v in points)
    value = 2*sum(u for u,v in points)
    assert value == 2*a*recurrence
    assert ((value-2*x) % 192 == 0) == passes
    print("Alias z, bits, pairs, difference mod 192", z, n.bit_length(), len(points), (value-2*x) % 192)
    return len(points)


def certificates():
    tested = primes = 0
    for a in (2, 3, 4):
        base = 11**a
        d = base*base
        for t in range(67*pow(base, -1, 90) % 90, base, 90):
            z = base*t
            n, c = candidate(z), 125*z
            assert z % 90 == 67 and d > z+1
            prime = bool(fmpz(n).is_prime())
            tested += 1
            passed = False
            for x in range(1, 500):
                if fmpz(x**3+c).jacobi(n) != 1:
                    continue
                u,v = ladder(n, c, x, t*t)
                if gcd(u*v, n) == 1:
                    q = u*pow(v,-1,n) % n
                    num, den = ladder(n, c, q, d)
                    sub = ladder(n, c, q, d//11)[1]
                    passed = den == 0 and gcd(num*sub*q*(q**3+c), n) == 1
                    if passed:
                        assert q == affine(n,x,c,t*t)
                        assert affine(n,q,c,d) is None and affine(n,q,c,d//11) is not None
                if passed or not prime:
                    break
            assert passed == prime
            primes += prime
    print("Reduced order checks, certificates", tested, primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    scale()
    low_weights()
    series()
    repeated(348727, (13,), 2, False)
    repeated(1214462331857546707, (73,97), 4, False)
    repeated(868842131585327853925028287, (73,97), 6, False)
    alias = 11**36 * 1113764709820390112400711691650367
    assert 11**72 > alias+1
    repeated(alias, (13,73,97,193), 4, True)
    certificates()
    print("CPU seconds", process_time()-start)
