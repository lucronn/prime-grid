"""Height-supported parts of P-1 and the two CM torsion orders on the signed grid."""

from functools import lru_cache
from math import gcd

import numpy as np
from flint import arb, ctx, fmpz

from gfn_family_four_sign_recount import HEIGHT, M, RADIUS, census, direct_norm


def power(a, b, m):
    while m > 1:
        a, b = a*a+2*b*b, 2*a*b
        m //= 2
    return a, b


def supported(value, base):
    """Small exact controls only. Enlarge the gcd until the support stabilizes."""
    old = gcd(value, base)
    while (new := gcd(value, old*old)) != old:
        old = new
    return old


def controls():
    total = 0
    for m in (32, 64):
        for a in range(1, 9):
            for b in range(1, 8):
                if gcd(a, b) != 1:
                    continue
                u, v, delta = (a, b, 1) if a % 2 else (b, a//2, 2)
                A, B = power(u, v, m)
                assert gcd(A, 2*B) == 1
                assert B & -B == m*(v & -v)
                for s in range(1, 17):
                    if s*a % 2:
                        continue
                    H = s*s*abs(a*a-2*b*b)
                    K, F = H**m, (delta*s*s)**(m//2)
                    x, y = power(s*a, s*b, m)
                    assert (x, y) == (F*A, F*B)
                    for sign in (-1, 1):
                        t = 2*sign*y
                        P = (1+t)**2+(K-t)**2
                        D1, D2 = gcd(t, K), gcd(t-K, x)
                        extra = gcd(A, 1+sign*F*B)
                        assert D1 == 2*F*supported(B, 2*s)
                        assert D2 == F*extra and gcd(extra, H) == 1
                        assert extra % (2*m) == 1
                        assert supported(P-1, 2*s) == 2*D1
                        assert supported(P-1, H) == 2*D1*supported(1+t, H)
                        total += 1
    print("Small signed identities", total)
    # A genuine prime with more full rational torsion on the second curve.
    m, a, b, s = 16, 5, 1, 306
    A, B = power(a, b, m)
    F = s**m
    K = (s*s*(a*a-2*b*b))**m
    t = -2*F*B
    P = (1+t)**2+(K-t)**2
    assert F**8 > 256*P and fmpz(P).is_prime()
    assert gcd(t-K, F*A) == 2593*F and gcd(A, 1-F*B) == 2593
    print("Second-curve prime control, bits, excess", P.bit_length(), 2593)


@lru_cache(maxsize=100_000)
def radical_mod(a, b, support):
    modulus = support**16
    for _ in range(22):
        a, b = (a*a+2*b*b) % modulus, 2*a*b % modulus
    return b


def full_part(residue, support):
    # Equal gcds at successive exponents certify that every supported
    # valuation has stabilized, even if support itself has repeated primes.
    value = gcd(residue, support**16)
    assert gcd(value, support**15) == value
    return value


def check_excess(a, b, g, s):
    """Find odd support beyond F, first on s and then away from s."""
    odd = s//(s & -s)
    x, y = a, b
    for _ in range(22):
        x, y = (x*x+2*y*y) % odd, (2*x*y) % odd
    tag = np.gcd(y, odd)
    on_scalar = np.ones(len(s), dtype=np.uint64)
    for i in np.flatnonzero(tag > 1):
        d = int(tag[i])
        on_scalar[i] = full_part(radical_mod(int(a[i]), int(b[i]), d), d)

    # For l | g not dividing 2s, a split image of alpha is 2sa and the other is zero.
    # A hit on either sign requires (2sa)^(2m) = 2 modulo l.
    x = (2*s*a) % g
    for _ in range(23):
        x = x*x % g
    tag = np.gcd(x.astype(np.int64)-2, g.astype(np.int64))
    off_scalar = np.ones(len(s), dtype=np.uint64)
    for i in np.flatnonzero(tag > 1):
        d = int(tag[i])
        assert gcd(d, 2*int(s[i])) == 1
        modulus = d**16
        t = 2*pow(int(s[i]), M, modulus)*radical_mod(int(a[i]), int(b[i]), d) % modulus
        off_scalar[i] = max(full_part(1-t, d), full_part(1+t, d))
    return on_scalar, off_scalar


def v2(values):
    # The isolated low bit is an exact power of two.
    return np.frexp(values & -values)[1].astype(np.int64)-1


def main():
    controls()
    a, b, norm, _, index, scalar = census()
    assert M == 2**22 and len(index) == 3_532_394
    assert max(int(a.max()), int(b.max()), int(scalar.max()), int(norm.max())) < 2**22
    delta = 2-a % 2
    v = np.where(delta == 1, b, a//2)
    g = norm//delta
    assert np.all(g % 2 == 1)
    largest_base = largest_two = largest_multiplier = 0
    largest_on = largest_off = hits_on = hits_off = 0
    dyadic = []
    for lo in range(0, len(index), 1 << 16):
        block = slice(lo, lo+(1 << 16))
        ix, s = index[block], scalar[block].astype(np.uint64)
        base = s*s*delta[ix]
        largest_base = max(largest_base, int(base.max()))
        vpart = v[ix] & -v[ix]
        two = (M//2)*v2(base)+24+v2(v[ix])
        if int(two.max()) > largest_two:
            largest_two = int(two.max())
            dyadic.clear()
        for i in np.flatnonzero(two == largest_two):
            dyadic.append((int(s[i]*a[ix[i]]), int(s[i]*b[ix[i]])))
        on, off = check_excess(a[ix], b[ix], g[ix], s)
        hits_on += np.count_nonzero(on > 1)
        hits_off += np.count_nonzero(off > 1)
        largest_on = max(largest_on, int(on.max()))
        largest_off = max(largest_off, int(off.max()))
        assert int(on.max())*int(off.max())*int(vpart.max()) < 2**64
        largest_multiplier = max(largest_multiplier, 4*M*int((on*off*vpart).max()))
    print("Odd extra on s and off s, rows and maxima", hits_on, largest_on, hits_off, largest_off)
    print("Largest delta*s^2 and largest (P-1)_[H]/F", largest_base, largest_multiplier)
    print("Maximum v2(P-1), geometries", largest_two, dyadic)
    assert dyadic == [(131072, 655360)] and largest_two == 17*M+24
    hits = [(q, direct_norm(*dyadic[0], q)) for q in (167772161, 10871635969)]
    assert all(fmpz(q).is_prime() and q < 2**34 for q, _ in hits)
    assert [result for _, result in hits] == [(True, False), (False, True)]
    print("Known progression checks, minus/plus retention", hits)
    ctx.prec = 128
    bound = ((M//2)*arb(largest_base).log()+arb(largest_multiplier).log())/arb(2).log()
    print("Upper bound in bits", bound.str(18))
    assert bound < 71_437_089 < arb("0.21505")*99_999_999*arb(10).log()/arb(2).log()
    cap = (RADIUS**2-HEIGHT)//(2*RADIUS)
    assert cap == 160_084
    extra_bits = 22+(cap+3)*(arb(RADIUS)/cap).log()/(2*arb(2).log())
    assert extra_bits < 222_000
    assert 2+extra_bits+M*arb(cap+1).log()/arb(2).log() < 72_750_000


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks must be enabled")
    main()
