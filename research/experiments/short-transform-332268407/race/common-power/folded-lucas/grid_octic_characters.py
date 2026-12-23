"""Sharp character profiles for the octic Prime Grid family."""

from itertools import combinations
from time import process_time

from flint import ctx, fmpz, fmpz_poly, nmod_poly

from grid_octic import COUNT, FIRST, LIMIT, R, STEP, screen, value
from grid_strip_holdout import small_primes

# Ordered by t mod 9, with r a multiple of six for both controls.
PRIMES = ((114, 3609), (102, 739), (42, 11), (102, 4575), (90, 2461),
          (108, 2111), (78, 501), (84, 403), (78, 53))
COMPOSITES_114 = (459, 109, 137, 543, 319, 599, 753, 403, 305)
TRIPLES = ("000", "022", "011", "010", "220", "001", "020", "121", "021")


def field_checks():
    t = fmpz_poly([0, 1])
    f = value(t)
    q = fmpz_poly(list(reversed(list(f))))
    assert q.factor()[1] == [(q, 1)]
    assert q.discriminant() == 2**30*3**4*7**12
    q3 = nmod_poly([int(c) for c in q], 3)
    q7 = nmod_poly([int(c) for c in q], 7)
    u = nmod_poly([0, 1], 3)
    assert q3.factor()[1] == [(u**4+2*u+2, 2)]
    u = nmod_poly([0, 1], 7)
    assert q7 == u*(u+1)*(u+2)*(u+6)*(u+3)**4
    assert [i for i in range(7) if not q7(i) and pow(1-4*i, 3, 7) == 6] == [4, 6]
    a, b = t*(2-t), 1-2*t*t
    for poly, resultant in ((a, 7**4), (b, 2**4*7**4), (a*a+b*b, 3**4*7**8),
                            (1-t+2*t*t, 4*7**4), (1-t, 7), (1+t, 7**3)):
        assert f.resultant(poly) == resultant
    print("Reciprocal polynomial, discriminant", q, q.discriminant())


def reciprocal_roots(t, n):
    """Return all eight oriented conjugates and the selected cube root of unity."""
    a, b = t*(2-t), 1-2*t*t
    r = b*pow(a, -1, n) % n
    s = (r*r+2)*pow(r, -1, n) % n
    omega = -r*pow(s, -1, n) % n
    c = ((r-2)*t-r)*omega % n
    assert (s*s-2) % n == (omega*omega+omega+1) % n == (c*c-s+2) % n == 0
    roots = []
    for x, y in ((s, c), (-s, (1+s)*c % n)):
        for z in (omega, -1-omega):
            for sign in (-1, 1):
                lam = (-x*z+sign*y*z*z) % n
                assert (lam**8-8*lam**5+58*lam**4-96*lam**3+88*lam**2-64*lam+28) % n == 0
                roots.append(lam)
    assert roots[0]*t % n == 1
    return roots, omega


def norm(x, y):
    return x*x-x*y+y*y


def primary(x, y):
    """Return (-1 mod 3) associate and the rotation by omega, up to sign."""
    rotations = 0
    while y % 3:
        x, y = -y, x-y
        rotations += 1
        assert rotations <= 2
    assert x % 3
    if x % 3 == 1:
        x, y = -x, -y
    return x, y, rotations


def cubic_symbol(b, real, imag):
    """Eisenstein Euclidean algorithm for the exponent of omega, primary denominator."""
    a, c, _ = primary(real+imag, 2*imag)
    x, y = b, 0
    exponent = 0
    while True:
        size = norm(a, c)
        if size == 1:
            return exponent % 3
        # Round both coefficients of (x+y omega)/(a+c omega).
        u = (x*(a-c)+y*c+size//2)//size
        v = (y*a-x*c+size//2)//size
        x, y = x-u*a+v*c, y-u*c-v*(a-c)
        assert x or y
        while (x+y) % 3 == 0:
            # Divide by 1-omega and use its supplementary law.
            x, y = (2*x-y)//3, (x+y)//3
            exponent -= (a+1)//3
        x, y, rotation = primary(x, y)
        exponent -= rotation*((size-1)//3)
        x, y, a, c = a, c, x, y


def profile(r, v, sieving, prime):
    """Check the size criterion, trial screen and 39 quadratic and cubic symbols."""
    t = v << r
    n = value(t)
    q = 8 << (3*r)
    assert r % 6 == 0 and v % 14 == 11 and t % 7 == 4
    assert n % q == 1 and n % 7 == 5 and n//(q*q)+1 < (n-1)//q % q
    assert all(n % p for p in sieving)
    assert (pow(fmpz(7), (n-1)//2, fmpz(n)) == n-1) == prime
    assert bool(fmpz(n).is_prime()) == prime

    roots, omega = reciprocal_roots(t, n)
    a, b = t*(2-t), 1-2*t*t
    real, imag = a*a+b*b, a*a
    assert real*real+3*imag*imag == n and (real+imag+2*imag*omega) % n == 0
    probes = roots+[u-w for u, w in combinations(roots, 2)]+[2, 3, 7]
    quadratic = tuple(int(fmpz(c).jacobi(n)) for c in probes)
    assert len(probes) == 39 and 0 not in quadratic
    cubic = tuple(cubic_symbol(c, real, imag) for c in probes)
    assert cubic[-1] == int(t % 3 != 1)
    if prime:
        for c, exponent in zip(probes, cubic, strict=True):
            assert pow(fmpz(c), (n-1)//3, fmpz(n)) == pow(omega, exponent, n)
    return quadratic, cubic


def controls(sieving):
    signs = {}
    assert len(set(TRIPLES)) == 9
    for j, (r, v) in enumerate(PRIMES):
        u = COMPOSITES_114[j]
        assert (v << r) % 9 == (u << 114) % 9 == j
        quadratic, cubic = profile(r, v, sieving, True)
        assert profile(114, u, sieving, False) == (quadratic, cubic)
        key = j % 3 == 1
        assert signs.setdefault(key, quadratic) == quadratic
        triple = "".join(map(str, cubic[:3]))
        assert triple == TRIPLES[j]
        print("t mod 9, cubic exponents, prime (r,v), composite (r,v)",
              j, triple, (r, v), (114, u))
    assert signs[True] != signs[False]


def sixth_test():
    """Cross-multiply the predicted sixth-power residue and compare with Euler."""
    cases = passes = 0
    for r in range(27, 97, 3):
        q = 8 << (3*r)
        for v in range(11, 1100, STEP):
            t = v << r
            n = value(t)
            if 4*n >= q**3:
                continue
            assert n//(q*q)+1 < (n-1)//q % q and n % 6 == 1
            y = int(pow(fmpz(7), (n-1)//6, fmpz(n)))
            if t % 3 == 1:
                accepted = y == n-1
            else:
                a, b = t*(2-t), 1-2*t*t
                accepted = (2*a*a*y+b*b) % n == 0
            assert accepted == (pow(fmpz(7), (n-1)//2, fmpz(n)) == n-1)
            cases += 1
            passes += int(accepted)
    assert (cases, passes) == (785, 12)
    print("Sixth-power checks, accepted", cases, passes)


def count_classes(mask):
    """Count by t mod 9 for a one-byte-per-index octic screen."""
    assert R % 6 == 0 and len(mask) == COUNT
    inverse = pow(STEP, -1, 9)
    return tuple(int(mask[(j-FIRST)*inverse % 9::9].sum()) for j in range(9))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    field_checks()
    sieving = [p for p in small_primes(LIMIT) if p > 7 and p % 48 in (1, 7)]
    controls(sieving)
    sixth_test()
    counts = count_classes(screen(sieving))
    assert min(counts) > 0 and sum(counts) == 8_803_028
    print("Original survivors by t mod 9", counts)
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    main()
