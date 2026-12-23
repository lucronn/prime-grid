"""Test prime-power lifts and two-dimensional reduction on reused conic controls."""

from collections import Counter
from math import gcd, isqrt, prod

from bank_parameter import BANK
from binary_rank import timed
from character import jacobi
from cubic_lift import centered, pool
from root_descent import auxiliaries, checked, conic, dyadic_roots
from root_descent_check import short_root
from signed_root import factors, run_controls
from structure import primes_through


def lift(disc, ell, root, power, counts):
    """Lift a nonzero square root via the inverse square root at the odd prime."""
    inv = pow(root, -1, ell)
    precision = 1
    modulus = ell
    while precision < power:
        precision = min(2*precision, power)
        modulus = ell**precision
        twice_inv = inv*(3-disc*inv*inv) % modulus
        inv = (twice_inv+(twice_inv % 2)*modulus)//2
        counts["Newton steps"] += 1
    value = disc*inv % modulus
    assert (value*value-disc) % modulus == 0 and value % ell == root
    return value, modulus


def reduced(modulus, orientation, weight, counts):
    """Gauss reduction of (a,c) with a congruent to orientation*c modulo modulus."""
    a, c, x, y = modulus, 0, orientation, 1
    while True:
        first = a*a+weight*c*c
        second = x*x+weight*y*y
        if second < first:
            a, c, x, y = x, y, a, c
            first, second = second, first
        inner = a*x+weight*c*y
        if 2*abs(inner) <= first:
            assert abs(a*y-x*c) == modulus
            return (a, c), (x, y)
        shift = (2*inner+first)//(2*first)
        x, y = x-shift*a, y-shift*c
        counts["Gauss steps"] += 1


def certificate(n, d, disc, a, c, j, power, odd, radical, known, counts):
    norm = a*a-disc*c*c
    residual, remainder = divmod(norm, odd << j)
    assert remainder == 0
    counts["norms"] += 1
    if not c or residual*d <= 0:
        return None
    value = abs(residual)
    for r in (1, radical) if radical != 1 else (1,):
        if value % r:
            continue
        s = isqrt(value//r)
        if r*s*s != value:
            continue
        # radical*known^2 = N+1, so multiplying a by known removes radical.
        x = a if r == 1 else a*known
        y = (s << (j//2))*abs(d)**(power//2)
        common = gcd(y, n)
        if common == 1:
            counts["complement"] += r != 1
            return checked(n, d, x, y)
        counts["proper factor" if common < n else "nonunit"] += 1
    return None


def solve(n, exponent, k, ell, q, use_basis, counts):
    d, disc = conic(n, ell, q)
    root = short_root(disc % ell, ell, q)
    radical = prod(p for p, e in factors(2*k) if e % 2)
    known = isqrt((n+1)//radical)
    assert known*known*radical == n+1
    for power in range(1, 16, 2):
        value, odd = lift(disc, ell, root, power, counts)
        for j in range(0, exponent+1, 2):
            inverse = pow(1 << j, -1, odd)
            modulus = odd << j
            for residue in dyadic_roots(disc, j):
                for z in (value, -value):
                    offset = (z-residue)*inverse % odd
                    a = centered(residue+(offset << j), modulus)
                    counts["orientations"] += 1
                    vectors = [(a, 1)]
                    if use_basis:
                        vectors.extend(reduced(modulus, a, abs(disc), counts))
                    for index, (x, c) in enumerate(vectors):
                        out = certificate(n, d, disc, x, c, j, power, odd,
                                          radical, known, counts)
                        if out:
                            counts["reduced answers"] += index > 0
                            return out, power
    return None


def lift_and_basis_controls():
    counts = Counter()
    for ell in primes_through(13)[1:]:
        for disc in (-127, -175, 7*127, 7*175, 1, 4):
            if jacobi(disc, ell) != 1:
                continue
            root = next(x for x in range(ell) if (x*x-disc) % ell == 0)
            for power in range(1, 6):
                value, modulus = lift(disc, ell, root, power, counts)
                if modulus <= 5000:
                    brute = {x for x in range(modulus) if (x*x-disc) % modulus == 0}
                    assert brute == {value, modulus-value}
                    counts["complete lifts"] += 1
                for j in (0, 2, 4):
                    size = modulus << j
                    if size > 5000 or disc % 8 != 1:
                        continue
                    for r in dyadic_roots(disc, j):
                        a = r+(((value-r)*pow(1 << j, -1, modulus) % modulus) << j)
                        weight = abs(disc)
                        (u, v), (x, y) = reduced(size, a, weight, counts)
                        assert (u-a*v) % size == (x-a*y) % size == 0
                        best = u*u+weight*v*v
                        assert best <= size*size
                        # At fixed c the centered representative minimizes the metric.
                        for c in range(1, isqrt(best//weight)+1):
                            assert centered(a*c, size)**2+weight*c*c >= best
                            counts["enumerated rows"] += 1
                        counts["exact minima"] += 1
    print("independent checks", dict(counts))


def benchmark():
    times = Counter()
    with timed(times, "cases"):
        cases = pool()
    with timed(times, "bank"):
        menu = auxiliaries()
        bank = [(ell, next(q for q in menu if jacobi(ell, q) == -1)) for ell in BANK]
    with timed(times, "trial"):
        trial = primes_through(997)
    run_controls(cases, "uniform", lambda n, c: True, times["cases"])
    run_controls(cases, "TF997", lambda n, c: all(n == p or n % p for p in trial),
                 times["cases"]+times["trial"])

    for mode in ("powers", "centered", "with basis"):
        def keep(n, counts):
            for ell, q in bank:
                counts["requests"] += 1
                if mode == "powers":
                    d = ell*jacobi(ell, n)
                    if (pow(ell, (n+1)//4, n)**2-d) % n:
                        return False
                elif not solve(n, *cases[n], ell, q, mode == "with basis", counts):
                    return False
            return True

        setup = times["cases"]+(times["bank"] if mode != "powers" else 0)
        run_controls(cases, mode, keep, setup)

    print("setup seconds", dict(times))
    for use_basis in (False, True):
        counts, first = Counter(), Counter()
        for n, (exponent, k) in cases.items():
            fs = factors(n)
            for ell, q in bank:
                d, _ = conic(n, ell, q)
                ok = all(jacobi(d, p) == 1 for p, _ in fs)
                counts["soluble"] += ok
                out = solve(n, exponent, k, ell, q, use_basis, counts)
                if out:
                    assert ok
                    (x, y), power = out
                    if fs == [(n, 1)]:
                        u = pow(ell, (n+1)//4, n)
                        assert (x-u*y) % n == 0 or (x+u*y) % n == 0
                        counts["prime cross-checks"] += 1
                    first["positive" if d > 0 else "negative", power] += 1
        print("basis", use_basis, dict(counts), "first hits", dict(sorted(first.items())))


if __name__ == "__main__":
    lift_and_basis_controls()
    benchmark()
