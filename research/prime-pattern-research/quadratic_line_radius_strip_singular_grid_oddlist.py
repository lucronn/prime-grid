"""A tiny odd cell and a zero sibling in the five-power localization."""

from dataclasses import dataclass
from fractions import Fraction
from math import ceil, gcd, isqrt, log2

import numpy as np
from flint import acb, arb, ctx, fmpz


def primes(limit):
    flags = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            for n in range(p*p, limit+1, p):
                flags[n] = 0
    return [i for i in range(2, limit+1) if flags[i]]


WHEEL = primes(16_384)
BAD = [q for q in WHEEL if q <= 1024 and q % 24 != 7]


@dataclass(frozen=True)
class Orbit:
    p: int
    x0: int
    k0: int
    h: int
    a: int
    b: int

    def __post_init__(self):
        assert self.p % 24 == 7 and self.p < WHEEL[-1]**2
        assert all(self.p % q for q in WHEEL if q*q <= self.p)
        assert self.x0**2+self.p == 8*5**(2*self.k0)
        assert self.a**2+self.p*self.b**2 == 5**self.h
        assert self.a % 5 and (self.a-self.x0*self.b) % 5 == 0

    def xy(self, r, m=None):
        x, y = self.x0, 1
        if m:
            x %= m
        u, v = self.a, self.b
        exponent = 2*r
        while exponent:
            if exponent % 2:
                x, y = x*u-self.p*y*v, x*v+y*u
                if m:
                    x, y = x % m, y % m
            u, v = u*u-self.p*v*v, 2*u*v
            if m:
                u, v = u % m, v % m
            exponent //= 2
        return x, y

    def normalized(self, r):
        root = arb(self.p).sqrt()
        start = acb(self.x0, root)/5**self.k0
        step = acb(self.a, self.b*root)**2/5**self.h
        return (start*step**r).real


def split_power(x, p):
    # Track a norm basis divided by 5^h, with coefficients a, 2b, c.
    a, b, c = 1, 0, p
    u, v = (1, 0), (0, 1)
    for h in range(1, 2049):
        if a % 5 == 0 and (b+x) % 5 == 0:
            a, c = a//5, 5*c
            v = 5*v[0], 5*v[1]
        else:
            if a % 5:
                t = (x-b)*pow(a, -1, 5) % 5
            else:
                t = -c*pow(2*b, -1, 5) % 5
            assert (a*t*t+2*b*t+c) % 5 == 0 and (a*t+b-x) % 5 == 0
            a, b, c = (a*t*t+2*b*t+c)//5, -a*t-b, 5*a
            u, v = (t*u[0]+v[0], t*u[1]+v[1]), (-5*u[0], -5*u[1])
        while True:
            q = (2*b+a)//(2*a)
            b, c = b-a*q, c-2*b*q+a*q*q
            v = v[0]-q*u[0], v[1]-q*u[1]
            if a <= c:
                break
            a, b, c = c, -b, a
            u, v = v, (-u[0], -u[1])
        assert a*c-b*b == p
        if a == 1:
            return h, u


def find_orbit():
    checked = 0
    for x in range(1, 5**5*3, 2):
        p = 8*5**10-x*x
        if p <= 2**25:
            break
        if gcd(x, 15) != 1 or not fmpz(p).is_prime():
            continue
        checked += 1
        solution = split_power(x, p)
        if solution:
            h, (a, b) = solution
            print("Prime seeds and successful exponent", checked, h)
            return Orbit(p, x, 5, h, a, b)
    raise AssertionError("No second seed")


def mark(n):
    assert n > 0 and n % 24 == 7
    return int(fmpz(n).divisor_sigma(0))//2 % 2


def orbit_rank(m, x, odd):
    period = m//5
    z = x*x % m
    word = 0
    for i in range(period):
        if z in odd:
            word |= 1 << i
        z = z*31**2 % m
    assert z == x*x % m
    # The cyclic shift span has codimension deg gcd(word, Z^period + 1).
    a, b = (1 << period)+1, word
    while a and b:
        if a.bit_length() < b.bit_length():
            a, b = b, a
        a ^= b << (a.bit_length()-b.bit_length())
    rank = period-(a or b).bit_length()+1
    if period > 1 and ((x*x % m in odd) != ((x+2*period)**2 % m in odd)):
        assert rank >= 4*period//5
    print("Orbit length and binary rank", period, rank)


def actual(orbit, r, complete=True):
    k = orbit.k0+orbit.h*r
    m = 5**k
    center = 8*m*m
    x, y = orbit.xy(r)
    assert x*x+orbit.p*y*y == center and x % 5
    assert orbit.normalized(r).contains(arb(x)/m)
    for q in (3, 31, 49, 121, 16381):
        assert orbit.xy(r, q) == (x % q, y % q)
    targets = [x % m, (x+2*(m//5)) % m]
    if k == 1:
        targets = targets[:1]
    odd = set()
    positions = 0
    limit = isqrt(center-1)
    if complete:
        for w in range(1, limit+1, 2):
            if gcd(w, 15) == 1:
                positions += 1
                if mark(center-w*w):
                    odd ^= {w*w % m}
        bases = [a for a in range(1, m//2+1) if a % 5]
    else:
        bases = targets
        for a in targets:
            for w0 in (a, m-a):
                for w in range(w0, limit+1, m):
                    if gcd(w, 30) == 1:
                        positions += 1
                        if mark(center-w*w):
                            odd ^= {w*w % m}
    counts = [0]*3
    for a in bases:
        signed = [a+i*m for i in range(-4, 4)
                  if abs(a+i*m) <= limit and gcd(a+i*m, 30) == 1]
        assert len(signed) <= 2
        counts[len(signed)] += 1
        assert sum(mark(center-w*w) for w in signed) % 2 == (a*a % m in odd)
    assert counts[1]+2*counts[2] == positions
    print("Small p,k, positions, counts, odd, chosen parities", orbit.p, k, positions,
          counts, len(odd), [int(a*a % m in odd) for a in targets])
    if complete:
        orbit_rank(m, x, odd)


def shifts(k, x3, ratio, child):
    result = []
    for t in range(-28, 29, 2):
        if t % 5 != child or (x3+t*pow(5, k-1, 3)) % 3 == 0:
            continue
        square = (ratio+arb(t)/5)**2
        if square < 8:
            result.append(t)
        else:
            assert square > 8
    return result


def witness(orbit, r, k, t):
    for q in BAD:
        mod = q*q
        u = pow(5, k-1, mod)
        w = orbit.xy(r, mod)[0]+t*u
        n = (200*u*u-w*w) % mod
        if n and n % q == 0:
            return t, q, n


def residues(value, moduli):
    # A reduced prefix below 2^25 can safely append 39 bits at a time.
    out = np.zeros_like(moduli)
    for i in reversed(range((value.bit_length()+38)//39)):
        limb = (abs(value) >> (39*i)) % (1 << 39)
        out = ((out << 39)+limb) % moduli
    return out if value >= 0 else (moduli-out) % moduli


def vector_y(orbit, r, moduli):
    u, v = residues(orbit.a, moduli), residues(orbit.b, moduli)
    x = orbit.x0 % moduli
    y = np.ones_like(moduli)
    squares = moduli*moduli
    exponent = 2*r
    while exponent:
        pv = (orbit.p*v) % moduli
        if exponent % 2:
            x, y = (x*u+squares-pv*y) % moduli, (x*v+y*u) % moduli
        u, v = (u*u+squares-pv*v) % moduli, (2*u*v) % moduli
        exponent //= 2
    return y


def full_screen(orbit, r):
    small = vector_y(orbit, r, np.array(WHEEL, dtype=np.uint64))
    assert list(small) == [orbit.xy(r, q)[1] for q in WHEEL]
    total = len(WHEEL)
    block = 1 << 18
    for start in range(16_385, 2**25, block):
        stop = min(start+block, 2**25+1)
        flags = np.ones((stop-start)//2, dtype=bool)
        for q in WHEEL[1:]:
            if q*q >= stop:
                break
            idx = (-start*pow(2, -1, q)) % q
            flags[idx::q] = False
        moduli = (start+2*np.flatnonzero(flags)).astype(np.uint64)
        total += len(moduli)
        values = vector_y(orbit, r, moduli)
        zero = np.flatnonzero(values == 0)
        if len(zero):
            divisor = int(moduli[zero[0]])
            assert orbit.xy(r, divisor)[1] == 0
            print("Full sieve rejection, r, divisor", r, divisor)
            return False
    print("Full sieve prime count", total)
    assert total == 2_063_689
    return True


def production(orbit):
    first = (71_540_000-orbit.k0+orbit.h-1)//orbit.h
    full_attempts = 0
    for r in range(first, first+2000):
        k = orbit.k0+orbit.h*r
        ratio = orbit.normalized(r)
        if not abs(ratio) < arb(3)/2:
            continue
        x3 = orbit.xy(r, 3)[0]
        if shifts(k, x3, ratio, 0) != [0]:
            continue
        if orbit.xy(r, 31)[0] == 0 or orbit.xy(r, orbit.p)[1] == 0:
            continue
        sibling = shifts(k, x3, ratio, 2)
        proof = [witness(orbit, r, k, t) for t in sibling]
        if not all(proof):
            continue
        if orbit.p > 2**25 and any(orbit.xy(r, q)[1] == 0 for q in WHEEL):
            continue
        base = 2*k*arb(5).log()/arb(2).log()
        logn = base+(8-ratio*ratio).log()/arb(2).log()
        assert 332_192_807 < logn < base+3 < 352_532_833
        print("Production attempts, r, k, x/M, log2 N", r-first+1, r, k, ratio, logn)
        print("Sibling t, prime, label mod prime^2", proof)
        print("x mod 31, y mod p", orbit.xy(r, 31)[0], orbit.xy(r, orbit.p)[1])
        if orbit.p > 2**25:
            full_attempts += 1
            if not full_screen(orbit, r):
                if full_attempts >= 3:
                    raise AssertionError("Three full sieve attempts failed")
                continue
        return
    raise AssertionError("No distinguishing sibling in trial budget")


def proof_class():
    k = 2*ceil(166_096_406/(2*log2(5)))
    logh = k*arb(5).log()/arb(2).log()
    assert 166_096_406 < logh < 166_096_411
    assert logh-2*arb(5).log()/arb(2).log() < 166_096_406
    p = 8*5**10-1
    q = 998_244_353
    assert all(q % d for d in range(2, isqrt(q)+1))
    root = int(fmpz(p+1).sqrtmod(q))
    z = (2+2*root)*pow(p, -1, q) % q

    def sibling(c):
        return p*c*c-4*c-4

    assert sibling(z) % q == 0
    z += q*((1-sibling(z)//q)*pow(2*p*z-4, -1, q) % q)
    assert sibling(z) % (q*q) == q
    assert p % 5 and k > 1
    for prime in WHEEL[3:]:
        assert any(c % prime and sibling(c) % prime and (prime != 31 or (c+2) % prime)
                   for c in range(1, 6))
    lower, upper = Fraction(39, 20), Fraction(21, 10)
    assert (1/lower-1/upper)/3125 > Fraction(1, 2**17)
    assert (2*lower-Fraction(1, 3125))**2 > 8
    assert (8*lower/5-Fraction(1, 3125))**2 > 8
    assert 8/upper**2-(Fraction(2, 5)+1/(3125*lower))**2 > 1
    assert 8/lower**2 < 4
    cap = 117_510_945+2+48_574_161+p.bit_length()+2*q.bit_length()
    assert 166_096_406-17-cap > 11_000
    print("CRT K, log2 H, z mod q^2, modulus cap, lift exponent", k, logh, z,
          cap, 166_096_406-17-cap)


def gap_counts():
    # Count actual failures and reconstruct the signed coprime quotients.
    small = large = 0
    for a in range(5, 14):
        D = 1 << a
        for p in (7, 31, 127):
            for c in range(1, isqrt(D**3//(8*p))+1, 2):
                k, rem = divmod(p*c*c+1, D)
                if rem:
                    continue
                quotient, t = divmod(k+D//2, D)
                t -= D//2
                root = isqrt(t*t+4*quotient)
                if not quotient or root*root != t*t+4*quotient:
                    continue
                left, right = D*((root+t)//2)-1, D*((root-t)//2)+1
                assert left*right == p*c*c
                g = gcd(left, right)
                u, v = left//g, right//g
                if u % p:
                    u, v = v, u
                r, s = isqrt(u//p), isqrt(v)
                assert u == p*r*r and v == s*s and g*r*s == c
                assert gcd(r, s) == 1 and (p*r*r+s*s) % D == 0
                assert g > 1 and g % 8 in (1, 7)
                if g < 64:
                    small += 1
                else:
                    large += 1
    assert small and large
    a = 117_510_945
    assert 2*166_096_410+3 < 3*a
    assert 27+2*58_000_000 < a
    assert 166_096_410-58_000_000 < a
    assert 136_096_410 < 2**28
    assert max(30_000_000+5, 136_096_410-a+4+56+3)+1 < 31_000_000
    assert 48_000_000-2*2_063_689-1 == 43_872_621
    print("Centered gap products by gcd below 64 and at least 64", small, large)


if __name__ == "__main__":
    ctx.prec = 128
    first_orbit = Orbit(31, 13, 1, 3, 1, 2)
    second_orbit = find_orbit()
    print("p, initial x, power h, a and b mod 10^12", second_orbit.p, second_orbit.x0,
          second_orbit.h, second_orbit.a % 10**12, second_orbit.b % 10**12)
    for index in range(4):
        actual(first_orbit, index, index < 3)
    actual(second_orbit, 0)
    production(first_orbit)
    production(second_orbit)
    proof_class()
    gap_counts()
