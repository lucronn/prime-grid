"""Independent local, Pell and conic transport controls for real quadratic roots."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from bank_parameter import BANK
from character import jacobi
from cubic_lift import pool
from root_descent import auxiliaries
from root_real import arguments, compatible, convergents, parameters, propose
from signed_root import factors
from structure import primes_through


def local_rank(q, odd):
    return len(odd)+int(q % 4 != 3)


def dyadic_symbol(d, disc):
    scale = (disc & -disc).bit_length()-1
    unit = disc >> scale
    return (-1)**(((d-1)//2)*((unit-1)//2)+scale*((d*d-1)//8) & 1)


def local_grid():
    counts = Counter()
    types = set()
    for q in range(1, 65):
        fs = factors(q)
        if any(e != 1 for _, e in fs):
            continue
        odd = [p for p, _ in fs if p != 2]
        types.add(q % 8)
        rank = local_rank(q, odd)
        for sign in (1, -1):
            hits = 0
            for ell in range(1, 8*q, 2):
                if gcd(ell, q) != 1:
                    continue
                d = sign*ell
                split = sign*jacobi(-q, ell)
                local = all(jacobi(d, p) == 1 for p in odd)
                if local:
                    assert dyadic_symbol(d, 7*q) == split
                hits += local and split == 1
                counts["CRT signs"] += 1
            assert hits*2**rank == sum(gcd(i, 8*q) == 1 for i in range(8*q))
            patterns = 0
            for signs in product((1, -1), repeat=len(odd)+2):
                neg, two, *labels = signs
                selected = all(label*(sign if p % 4 == 3 else 1) == 1
                               for p, label in zip(odd, labels))
                dyadic = (two if q % 2 == 0 else 1)
                dyadic *= (sign*neg)**(1+sum(p % 4 == 3 for p in odd))
                patterns += selected and dyadic == 1
                counts["independent patterns"] += 1
            assert patterns*2**rank == 2**(len(odd)+2)
    assert types == {1, 2, 3, 5, 6, 7}
    print("local types", sorted(types), dict(counts))


def pell_controls():
    counts = Counter()
    for q in range(2, 32):
        if any(e > 1 for _, e in factors(q)):
            continue
        for j in range(2, 17):
            a = q*j
            n = q*j*j-1
            if n % 8 != 7 or any(e > 1 for _, e in factors(n)):
                continue
            disc = n*q
            result = (2*n+1, 2*j)
            # One side of the convergent list starts at the positive square root.
            for minus_x, y in convergents(disc, 0, 1, 12):
                x = abs(minus_x)
                if abs(x*x-disc*y*y) == 1:
                    assert (x, y) == result
                    break
            else:
                raise AssertionError((disc, result))
            for y in range(1, 4*j+4):
                for norm in (-4, 4):
                    x = isqrt(disc*y*y+norm)
                    if x*x == disc*y*y+norm:
                        assert (x, y) == (2*result[0], 2*result[1])
                        counts["minimal solutions"] += 1
                    counts["half-integral checks"] += 1
            counts["fields"] += 1
    print("Pell census", dict(counts))


def local_audit():
    counts = Counter()
    for n, (_, k) in pool().items():
        q, odd = parameters(k)
        fs = factors(n)
        counts["rank "+str(local_rank(q, odd))] += 1
        for ell in BANK:
            if q % ell == 0:
                counts["ramified arguments"] += 1
                continue
            d = jacobi(ell, n)*ell
            local = compatible(d, q*n, odd)
            other = dyadic_symbol(d, q*n) == 1 and all(jacobi(d, p) == 1 for p in odd)
            assert local == other
            rational = local and all(e % 2 == 0 or jacobi(d, p) == 1 for p, e in fs)
            unit = local and all(jacobi(d, p) == 1 for p, _ in fs)
            counts["local"] += local
            counts["rational"] += rational
            counts["unit"] += unit
            counts["prime and local"] += local and len(fs) == 1
    n, q = 175, 11
    for ell in primes_through(127)[1:]:
        if gcd(ell, n*q) != 1:
            continue
        d = jacobi(ell, n)*ell
        if not compatible(d, q*n, (q,)) or jacobi(d, 5) != -1:
            continue
        for y in range(1, 17):
            for z in range(5, 129, 5):
                w = q*n*y*y+d*z*z
                if w < 0:
                    continue
                x = isqrt(w)
                if x*x == w and gcd(x, y, z) == 1:
                    assert gcd(z, n) == 5
                    print("local audit", dict(counts), "nonunit d,x,y,z", d, x, y, z)
                    return
    raise AssertionError("Missing repeated-factor control")


def twist(n, q, d, x, y, z):
    a = isqrt(q*(n+1))
    disc = q*n
    assert x*x-disc*y*y == d*z*z and gcd(z, n) == 1
    u, v = a*x+disc*y, x+a*y
    assert u*u-disc*v*v == q*d*z*z
    assert (u-a*x) % n == 0 and u % q == 0
    assert (a*u-disc*v, a*v-u) == (q*x, q*y)
    h, f = 2*n+1, 2*a//q
    for direction in (1, -1):
        r, s = h*x+direction*disc*f*y, h*y+direction*f*x
        assert r*r-disc*s*s == d*z*z and (r-x) % n == 0


def seed(n, c, d, x, y, z, counts):
    # x^2-d z^2 = cN y^2. The root of d is x/z, also after the norm twist.
    base = c*n
    assert x*x-d*z*z == base*y*y and gcd(n, z) == 1
    for t in (1, 2, 3):
        denom = t*t-d-base
        real, imag = t*t+d+base, 2*t
        norm = real*real-d*imag*imag
        assert norm == denom**2+4*t*t*base
        if gcd(2*c*t*(t*t-d), n) != 1 or (t*t+base) % abs(d) == 0 or not denom:
            counts["seed guard"] += 1
            continue
        new = base*norm
        assert (new-base*(t*t+base)**2) % abs(d) == 0
        num = denom**2+8*t*t*base
        assert num**2-16*t*t*new == denom**4
        counts["integral trace"] += 2*num % denom**2 == 0
        u, v = real*x+d*imag*z, imag*x+real*z
        assert u*u-d*v*v == new*y*y
        assert (real*u-d*imag*v, real*v-imag*u) == (norm*x, norm*z)
        assert gcd(v, n) == 1 and (u*z-x*v) % n == 0
        counts["transfers"] += 1


def transport():
    counts = Counter()
    menu = auxiliaries()
    primes = [p for p in primes_through(509) if p >= 17]
    for n, (e, k) in pool().items():
        q, odd = parameters(k)
        source = arguments(n, q, odd, primes, Counter())
        for ell in [next(source) for _ in BANK]:
            d = jacobi(ell, n)*ell
            if not all(jacobi(d, p) == 1 for p, _ in factors(n)):
                continue
            # Search a proven finite box on the small squarefree soluble cases.
            for y in range(1, isqrt(ell)+1):
                for z in range(1, isqrt(q*n)+1):
                    value = q*n*y*y+d*z*z
                    if value < 0 or gcd(z, n) != 1:
                        continue
                    x = isqrt(value)
                    if x*x == value:
                        break
                else:
                    continue
                break
            else:
                raise AssertionError((n, q, ell))
            twist(n, q, d, x, y, z)
            seed(n, q, d, x, y, z, counts)
            counts["twists"] += 1
            proposal = propose(n, e, q, odd, ell, menu, "filtered", "cf", Counter())
            if proposal:
                a, b = proposal
                assert (a*z-x*b)*(a*z+x*b) % n == 0
                if (a*z-x*b) % n and (a*z+x*b) % n:
                    assert 1 < gcd(a*z-x*b, n) < n
                    counts["distinct roots"] += 1
    print("transport", dict(counts))


if __name__ == "__main__":
    local_grid()
    pell_controls()
    local_audit()
    transport()
