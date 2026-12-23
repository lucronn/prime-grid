"""Small exact controls for the family-wide endpoint restriction."""

from collections import Counter
from math import isqrt, prod
from time import process_time

from flint import fmpz
from gmpy2 import mpz


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def root3(a, bits):
    """Successively lift the unique odd root modulo 2^bits."""
    assert a % 2 and bits >= 1
    root = 1
    for i in range(1, bits):
        root += (root**3-a) & (1 << i)
    assert (root**3-a) % (1 << bits) == 0
    return root


def lift(a, bits):
    """Double the precision, dividing by the small odd number 3a."""
    assert a > 0 and a % 2
    denominator = 3*a
    root = mpz(1)
    known = 1
    while known < bits:
        add = min(known, bits-known)
        base = mpz(1) << add
        delta = ((a-root**3) >> known) % base
        residue = (root*delta) % base
        multiple = -int(residue % denominator)*pow(2, -add, denominator) % denominator
        root += ((residue+multiple*base)//denominator) << known
        known += add
    return root


def residue_controls():
    counts = Counter()
    for v in range(4, 21):
        for h in range(v+2, 3*v+1):
            bits = min(2*(h-v), 2*v-2)
            modulus = 1 << bits
            exponent = pow(3, -1, modulus//4)
            for t in range(1, 10, 2):
                for d in range(1, 32, 2):
                    a = d*d*t
                    root = 3*int(lift(a, bits)) % modulus
                    assert root == pow(27*a, exponent, modulus)
                    signed = (root+modulus//2) % modulus-modulus//2
                    for k in (-2, -1, 1, 2):
                        assert 2*abs(signed+k*modulus) > modulus
                    counts["residues"] += 1
    print("Independent residue controls", dict(counts))
    for bits in (1 << 18, 1 << 19, 1 << 20):
        start = process_time()
        answer = lift(9, bits)
        elapsed = process_time()-start
        assert (answer**3-9) % (mpz(1) << bits) == 0
        print("GMP lift bits, CPU", bits, round(elapsed, 5))


def check_identity(x, v, a, d, u, t, counts):
    h = valuation(x)
    scale = 1 << (v-1)
    assert 2 <= v < h and t > 0 and all(w % 2 for w in (a, d, u, t))
    y = u*u+scale**2*t*t
    assert a*(u*u-scale**2*t*t)-4*scale**2*d*u*t == 1
    assert x == 2*scale*(a*u*t+d*(u*u-scale**2*t*t))
    assert x*x+1 == (a*a+4*scale**2*d*d)*y*y
    assert x*(u*u-scale**2*t*t) == 2*scale*(d*y*y+u*t)
    assert (d > 0) == (abs(u) > scale*t)
    assert 2*scale**3*abs(d)*t*t <= x
    p, q = t*a, d*u
    r = p-2*q
    assert 2*scale**2*abs(r)*t <= 3*x
    assert (2*q+r)*q*q-d*d*t == (6*q+r)*scale**2*d*d*t*t
    assert r**3-27*d*d*t == (p+q)**2*(p-8*q)+27*scale**2*d*d*t*t*(p+4*q)
    bits = min(2*(h-v), 2*v-2)
    residue = root3(27*d*d*t, bits)
    assert r % (1 << bits) == residue
    counts["rows"] += 1
    counts["positive d" if d > 0 else "negative d"] += 1
    unique = 3*x < (1 << bits)*scale**2*t
    if unique:
        counts["unique"] += 1
        assert r == (residue if residue < 1 << (bits-1) else residue-(1 << bits))
    s = int(fmpz(d*d*t).root(3))
    if s**3 == d*d*t:
        counts["cube"] += 1
        if unique and 6*s < 1 << bits:
            assert r == 3*s
        if r == 3*s:
            counts["exact cube"] += 1
            assert (2*q-s)*(q+s)**2 == 3*(2*q+s)*scale**2*d*d*t*t
            assert (q+s) % scale == 0 and q+s
            assert s**3 % (2*q+s) == 0
            assert 2*scale <= s**3+s
        elif not unique:
            counts["forced equality fails"] += 1
    height = (x*x+1).bit_length()
    if 4*h > height+8 and 8*v > height+12:
        assert unique
        counts["strip criterion"] += 1


def gaussian_row(x, prime, y):
    for even in range(2, isqrt(prime)+1, 2):
        odd = isqrt(prime-even*even)
        if odd*odd+even*even != prime:
            continue
        for a in (odd, -odd):
            for imag in (even, -even):
                real, rem = divmod(a+imag*x, prime)
                if rem:
                    continue
                twice, rem = divmod(a*x-imag, prime)
                if rem or (y-real) % 2:
                    continue
                c = isqrt((y-real)//2)
                if not c or c % 2:
                    continue
                u, rem = divmod(twice, 2*c)
                if rem or u*u-c*c != real:
                    continue
                v = valuation(imag)
                if 2 <= v < valuation(x):
                    assert valuation(c) == v-1
                return v, a, imag >> v, u, c
    raise AssertionError((x, prime, y))


def check_rows(xs, screen):
    counts = Counter()
    for x in xs:
        n = x*x+1
        if any(n % p == 0 and n != p for p in range(2, screen+1)):
            continue
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        assert prod(p**e for p, e in factors) == n
        assert all(fmpz(p).is_prime() for p, _ in factors)
        is_prime = len(factors) == 1 and factors[0][1] == 1
        counts["inputs"] += 1
        counts["primes"] += is_prime
        h, height = valuation(x), n.bit_length()
        eligible = 4*h > height+8
        if eligible:
            counts["high prime" if is_prime else "high composite"] += 1
        if is_prime or prod(e+1 for _, e in factors) % 4 != 2:
            continue
        counts["ambiguous"] += 1
        prime, = [p for p, e in factors if e % 2]
        v, a, d, u, c = gaussian_row(x, prime, isqrt(n//prime))
        bins = 0
        for even in range(2, x+1, 2):
            if isqrt(n-even*even)**2 == n-even*even:
                bins ^= even & -even
        assert valuation(bins) == v
        if eligible:
            if v > height//6:
                counts["short exception"] += 1
                if counts["short exception"] == 1:
                    print("First short exception", x, h, height, v, a, d, u, c)
                assert 8*v <= height+12 or min(2*(h-v), 2*v-2) < 3
            counts["high ambiguous"] += 1
        if 2 <= v < h:
            check_identity(x, v, a, d, u, c >> (v-1), counts)
    return counts


def constructed():
    counts = Counter()
    for v in range(2, 9):
        scale = 1 << (v-1)
        for u in range(1, 3*scale, 2):
            for t in range(1, 8, 2):
                for d in range(-63, 64, 2):
                    a, rem = divmod(1+4*scale**2*d*u*t, u*u-scale**2*t*t)
                    if rem:
                        continue
                    x = 2*scale*(a*u*t+d*(u*u-scale**2*t*t))
                    if x > 0 and valuation(x) > v:
                        check_identity(x, v, a, d, u, t, counts)
    return counts


def physical():
    height = 333_192_839
    h = 48 << 21
    top = (height+3)//6
    assert top == height//6+1
    assert 4*h > height+8
    for v in range(top, top-5, -1):
        assert 8*v > height+12
        assert 14*v > 2*height+10
        limit = isqrt((1 << (height-6*v+4))-1)
        pairs = cubes = 0
        for t in range(1, isqrt(limit)+1, 2):
            for d in range(1, limit//(t*t)+1, 2):
                pairs += 1
                s = int(fmpz(d*d*t).root(3))
                if s**3 == d*d*t:
                    assert 6*s < 1 << min(2*(h-v), 2*v-2)
                    assert s**3+s < 1 << v
                    cubes += 1
        if v == top:
            assert limit == 2 and pairs == cubes == 1
        print("v, max product, absolute pairs, cubes, remaining", v, limit, pairs, cubes, pairs-cubes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    for b in range(1, 11):
        for x0 in range(1, 1 << b, 2):
            assert root3(x0**3 % (1 << b), b) == x0
    print("Odd cubic controls", (1 << 10)-1)
    ordinary = check_rows(range(8, 16_385, 2), 0)
    print("Consecutive X", dict(ordinary))
    assert ordinary["high prime"] and ordinary["high composite"]
    print("Fourth powers", dict(check_rows((b**2 for b in range(6, 97, 2)), 32)))
    print("Eighth powers", dict(check_rows((b**4 for b in range(4, 19, 2)), 32)))
    additional = constructed()
    print("Constructed", dict(additional))
    combined = ordinary+additional
    assert combined["positive d"] and combined["negative d"]
    assert combined["forced equality fails"]
    physical()
    residue_controls()
