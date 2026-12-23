"""Dyadic conic orientations and factor-free certificates on the reused TF64 pool."""

from collections import Counter
from math import gcd, isqrt, prod

from bank_parameter import BANK
from binary_rank import timed
from character import jacobi
from cubic_lift import centered, pool
from signed_root import factors, run_controls
from structure import primes_through


def auxiliaries():
    return tuple(p for p in primes_through(4095) if p % 8 == 7)[:96]


def conic(n, ell, q):
    sign = jacobi(ell, n)
    assert sign and n % 24 == 7
    if sign == 1:
        return ell, -n
    assert gcd(q, n*ell) == 1 and jacobi(-ell, q) == 1
    return -ell, q*n


def dyadic_roots(d, j):
    if not j:
        return (0,)
    if j == 2:
        return (1, 3)
    z, precision = 1, 3
    while precision < j:
        precision = min(2*precision-2, j)
        z = z*((3-d*z*z)//2) % (1 << precision)
    base = d*z
    return tuple((sign*base+(shift << (j-1))) % (1 << j)
                 for sign in (-1, 1) for shift in (0, 1))


def orientations(d, ell, j):
    """D is 1 mod 8. Only the tiny controls enumerate the roots modulo ell."""
    step = 1 << j
    inverse = pow(step, -1, ell)
    odd = [x for x in range(ell) if (x*x-d) % ell == 0]
    assert len(odd) == 2 and d % 8 == 1
    for residue in dyadic_roots(d, j):
        for x in odd:
            a = residue+step*((x-residue)*inverse % ell)
            yield centered(a, step*ell)


def checked(n, d, x, y):
    assert gcd(y, n) == 1 and (x*x-d*y*y) % n == 0
    return x, y


def box(n, d, disc, counts):
    """Search the Holzer box. The square on X must be nonnegative."""
    limit = isqrt(abs(disc))
    for z in range(1, isqrt(abs(d))+1):
        base = disc*z*z
        if d > 0:
            start, stop = isqrt((-base-1)//d)+1, limit
        else:
            start, stop = 1, min(limit, isqrt(base//(-d)))
        for y in range(start, stop+1):
            counts["square tests"] += 1
            value = base+d*y*y
            x = isqrt(value)
            if x*x == value and gcd(y, n) == 1:
                return checked(n, d, x, y)
    return None


def swapped(n, exponent, d, disc, counts, depth, extra_class=False):
    """Track a square-class multiplier via numerator and denominator without inversion."""
    ell = abs(d)
    sign = 1 if d > 0 else -1
    if extra_class:
        k = (n+1) >> exponent
        radical = prod(p for p, e in factors(2*k) if e % 2)
        known = isqrt((n+1)//radical)
        assert radical*known**2 == n+1
    for j in range(0, exponent+1, 2):
        for root in orientations(disc, ell, j):
            counts["orientations"] += 1
            a, lead = root, ell << j
            numerator, denominator = 1, 1 << (j//2)
            for _ in range(depth):
                b, remainder = divmod(a*a-disc, lead)
                assert not remainder
                counts["coefficients"] += 1
                common = gcd(a, n)
                if common != 1:
                    if common < n:
                        counts["proper factors"] += 1
                        return None
                    break
                # lead/ell is a known square. Transfer a root of sign*b back to d.
                numerator, denominator = numerator*lead % n, denominator*a % n
                if sign*b > 0:
                    s = isqrt(sign*b)
                    if s*s == sign*b:
                        return checked(n, d, numerator*s, denominator)
                    if extra_class and b % radical == 0:
                        s = isqrt(sign*b//radical)
                        if s*s*radical == sign*b:
                            counts["complement used"] += 1
                            return checked(n, d, numerator*s, denominator*known)
                next_a = centered(a, abs(b))
                if next_a == a:
                    break
                lead, a = b, next_a
    return None


def form_controls(n, k, ell, j, a, counts):
    if j < 2 or k % ell == 0:
        return
    lead = ell << j
    step = 1 << (j-1)
    sign = 1 if (a-1) % step == 0 else -1
    w, rem = divmod(a-sign, step)
    assert not rem and w % ell
    g = gcd(2, w)
    u, v = -w//g, 2*ell//g
    assert gcd(u, v) == 1 and lead*u+a*v == sign*v
    assert ((lead*u+a*v)**2+n*v*v)*2**j == lead*(n+1)*ell*(2//g)**2
    counts["planted complements"] += 1
    for u in range(-4, 5):
        for v in range(-4, 5):
            if gcd(u, v) != 1:
                continue
            coord = lead*u+a*v
            value, rem = divmod(coord*coord+n*v*v, lead)
            assert not rem
            cross = 2*ell*u+w*v
            if not v:
                assert value == lead
                counts["original"] += 1
            elif not cross:
                assert value*2**j == (n+1)*ell*(2//g)**2
                counts["complement"] += 1
            else:
                uv = v*cross
                assert (ell*value-sign*uv)**2 >= (n+1)*uv*uv
                assert ell*value-sign*uv > 0
                counts["nontrivial values"] += 1


def audit(cases, bank):
    counts = Counter()
    examples = {}
    for n, (exponent, k) in cases.items():
        fs = factors(n)
        for ell, q in bank:
            d, disc = conic(n, ell, q)
            sign = 1 if d > 0 else -1
            soluble = all(jacobi(d, p) == 1 for p, _ in fs)
            assert jacobi(disc, ell) == 1
            counts["positive" if sign > 0 else "negative"] += 1
            counts["locally soluble"] += soluble
            pair = box(n, d, disc, Counter())
            assert bool(pair) == soluble
            for mode in (1, 8):
                out = swapped(n, exponent, d, disc, Counter(), mode)
                if out:
                    assert soluble
                    counts[f"depth {mode}"] += 1
                    examples.setdefault((sign, mode), (n, ell, out))
            extended = swapped(n, exponent, d, disc, Counter(), 8, extra_class=True)
            if extended:
                assert soluble
                counts["extended"] += 1
            for j in range(0, exponent+1, 2):
                lead = ell << j
                roots = set(orientations(disc, ell, j))
                assert len(roots) == (2 if j == 0 else 4 if j == 2 else 8)
                if lead <= 512:
                    direct = {centered(x, lead) for x in range(lead) if (x*x-disc) % lead == 0}
                    assert roots == direct
                    counts["exhaustive CRT"] += 1
                for a in roots:
                    b, rem = divmod(a*a-disc, lead)
                    assert not rem
                    counts["orientations"] += 1
                    if d > 0:
                        form_controls(n, k, ell, j, a, counts)
                    common = gcd(a, n)
                    if common != 1:
                        counts["proper gcd" if common < n else "whole gcd"] += 1
                        continue
                    assert (a*a-lead*b) % n == 0
                    assert all(jacobi(d, p) == jacobi(sign*b, p) for p, _ in fs)
                    kernel = prod(p for p, e in factors(abs(b)) if e % 2)
                    square = isqrt(abs(b)//kernel)
                    assert square*square*kernel == abs(b)
                    assert all(jacobi(d, p) == jacobi(sign*(1 if b > 0 else -1)*kernel, p)
                               for p, _ in fs)
                    counts["nontrivial square part"] += square > 1
                    if b*sign > 0 and kernel == 1:
                        checked(n, d, (1 << (j//2))*ell*square, a)
                        counts["direct fractions"] += 1
                    if d > 0 and b >= lead:
                        assert abs(a)*2 <= b
                        counts["returns within two swaps"] += 1
    print("control audit", dict(counts))
    print("first fractions (sign, depth) -> (N, ell, (X,Y))", examples)


def singular_controls():
    n = 175
    for d, disc, x, y, z in ((23, -n, 20, 5, 1), (-17, 3*n, 10, 5, 1),
                             (-19, n, 2, 3, 1), (-19, n, 15, 5, 2)):
        assert x*x-d*y*y == disc*z*z and gcd(x, y, z) == 1
        assert (jacobi(d, 5) == 1) == (d == -19)
        assert gcd(y, n) == (1 if y == 3 else 5)
    print("primitive controls at 175", 4)


def benchmark():
    times = Counter()
    with timed(times, "pool"):
        cases = pool()
    with timed(times, "bank"):
        primes = auxiliaries()
        bank = [(ell, next(q for q in primes if jacobi(ell, q) == -1)) for ell in BANK]
    with timed(times, "trial"):
        trial = primes_through(997)
    run_controls(cases, "uniform", lambda n, c: True, times["pool"])
    run_controls(cases, "TF997", lambda n, c: all(n == p or n % p for p in trial),
                 times["pool"]+times["trial"])
    for method in ("powers", "first", "eight", "extended", "box"):
        def keep(n, counts):
            for ell, q in bank:
                counts["requests"] += 1
                if method == "powers":
                    d = ell*jacobi(ell, n)
                    if (pow(ell, (n+1)//4, n)**2-d) % n:
                        return False
                    continue
                d, disc = conic(n, ell, q)
                if method == "box":
                    out = box(n, d, disc, counts)
                else:
                    out = swapped(n, cases[n][0], d, disc, counts,
                                  1 if method == "first" else 8, method == "extended")
                if not out:
                    return False
            return True
        run_controls(cases, method, keep, times["pool"]+(times["bank"] if method != "powers" else 0))
    audit(cases, bank)
    singular_controls()


if __name__ == "__main__":
    benchmark()
