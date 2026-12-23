"""Predict the individual p-th characters of factors of cyclotomic values at 2."""

from collections import Counter
from math import gcd, prod
from pathlib import Path
from statistics import median
import sys
from time import process_time

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"cofactor"/"reuse"/"transfer"))
from cyclophase import jacobi, phase


# The exponent h is a convenient principal multiple, not an assertion of minimality.
PANELS = ((11, 1), (28, 1), (23, 3), (35, 1), (29, 2), (37, 37))


def generator(d, ell, h):
    phi = fmpz_poly.cyclotomic(d)
    assert fmpz(ell).is_prime() and (ell-1) % d == 0
    assert pow(2, d, ell) == 1 and all(pow(2, j, ell) != 1 for j in range(1, d))
    root = 2
    for j in range(2, h+1):
        modulus = ell**j
        slope = int(phi.derivative()(root))
        root = (root-int(phi(root))*pow(slope, -1, modulus)) % modulus
    norm = ell**h
    assert int(phi(root)) % norm == 0 and root % ell == 2

    # The lattice kernel is the h-th power of the prime ideal at the specified root.
    n = phi.degree()
    lattice = fmpz_mat(n, n)
    lattice[0, 0] = norm
    for j in range(1, n):
        lattice[j, j] = 1
        lattice[j, 0] = -pow(root, j, norm)
    for row in lattice.lll().tolist():
        gamma = fmpz_poly(row)
        if abs(phi.resultant(gamma)) == norm:
            assert int(gamma(root)) % norm == 0
            return gamma
    raise ArithmeticError(f"no generator found for {ell}^{h}")


def panels():
    out = []
    for d, h in PANELS:
        a = fmpz_poly.cyclotomic(d)(2)
        factors = [int(ell) for ell, power in a.factor() if power == 1]
        assert prod(factors) == a
        panel = {ell: generator(d, ell, h) for ell in factors}
        out.append((d, h, panel))
    return out


def character(p, d, ell, h, gamma):
    """Return the local logarithm sum, using only the auxiliary number field."""
    if p < 5 or (d*h*ell) % p == 0:
        raise ValueError("require a prime p>=5 coprime to d*h*ell")
    ring = fmpz_mod_poly_ctx(p*p)
    phi = fmpz_poly.cyclotomic(d)
    modulus = ring(phi)
    inverse_frob = ring.gen().pow_mod(pow(p, -1, d), modulus)
    twisted = ring(gamma).compose_mod(inverse_frob, modulus)
    diff = twisted.pow_mod(p, modulus)-ring(gamma)
    assert all(int(c) % p == 0 for c in diff.coeffs())

    field = fmpz_mod_poly_ctx(p)
    f = field(phi)
    divided = field([int(c)//p for c in diff.coeffs()])
    delta = divided*field(gamma).inverse_mod(f) % f
    multiplier = (2-field.gen())*(1-field.gen()).inverse_mod(f) % f
    # Trace(y) equals the leading slot of y*f' reduced modulo the monic f.
    trace = (delta*multiplier*f.derivative() % f)[phi.degree()-1]
    return int(trace)*pow(h, -1, p) % p


def local_power(p, ell, factors):
    """Factor-based independent reference at small parent exponents."""
    total = 0
    for q, valuation in factors:
        exp = pow(ell, (q-1)//p, q)
        root = 1
        for j in range(p):
            if root == exp:
                total += j*valuation
                break
            root = 2*root % q
        else:
            raise ArithmeticError("local logarithm missing")
    return total % p


def kernel_check(p, factors):
    """Compare the predicted endpoint, subgroup membership and two PRP tests."""
    n = (1 << p)-1
    c = (n-1)//(2*p)
    assert gcd(c, 2*p) == 1
    roots = {sign*(1 << j) % n for sign in (-1, 1) for j in range(p)}
    assert len(roots) == 2*p
    orders = [q**(v-1)*(q-1) for q, v in factors]
    size = prod(gcd(c, order) for order in orders)
    r = len(factors)
    expected = (prod(orders), 2*p*size, 2*p**r*size, (2*p)**r*size)

    def passes(a):
        phase = local_power(p, a, factors)
        predicted = jacobi(a, n)*(1 << (phase*pow(2, -1, p) % p)) % n
        observed = pow(a, c, n)
        assert (predicted == observed) == (observed in roots)
        strong = pow(a, p*c, n) in (1, n-1)
        fermat = pow(a, n-1, n) == 1
        assert (observed in roots) <= strong <= fermat
        return (1, int(predicted == observed), int(strong), int(fermat))

    if p == 11:
        counts = [passes(a) for a in range(1, n) if gcd(a, n) == 1]
        totals = tuple(map(sum, zip(*counts)))
        assert totals == expected
        print("p=11 units, endpoint, strong, Fermat", totals)

    # Construct bases in the C-kernel, then vary the sign and shift at one
    # factor only. The latter two cases force disagreement between components.
    target = [0, 0, 0]
    for i, ((q, v), order) in enumerate(zip(factors, orders)):
        modulus = q**v
        projector = (n//modulus)*pow(n//modulus, -1, modulus)
        base = pow(3, order//gcd(c, order), modulus)
        for j, shift in enumerate((1, 2, -1)):
            target[j] += projector*base*(shift if i == 0 else 1)
    cases = [passes(a % n) for a in target]
    assert cases == [(1, 1, 1, 1), (1, 0, 1, 1), (1, 0, 0, 1)]


def checks(data):
    stats = Counter()
    for p in list(range(5, 62, 2))+[89, 107, 127, 521, 607, 1279, 2203]:
        if not fmpz(p).is_prime():
            continue
        n = (1 << p)-1
        prime = bool(fmpz(n).is_prime())
        factors = [(n, 1)] if prime else [(int(q), e) for q, e in fmpz(n).factor()]
        assert prod(q**e for q, e in factors) == n
        assert all(fmpz(q).is_prime() and (q-1) % p == 0 for q, _ in factors)
        stats["prime" if prime else "composite"] += 1
        if not prime:
            kernel_check(p, factors)
            stats["structured CRT checks"] += 3
        for d, h, panel in data:
            exponents = []
            for ell, gamma in panel.items():
                if d*h*ell % p == 0:
                    stats["excluded"] += 1
                    continue
                e = character(p,d,ell,h,gamma)
                assert e == local_power(p,ell,factors)
                exponents.append(e)
                sign = jacobi(ell,n)
                predicted = (sign*(1 << (e*pow(2,-1,p) % p))) % n
                observed = pow(ell,(n-1)//(2*p),n)
                if prime:
                    assert predicted == observed
                    stats["prime symbols"] += 1
                else:
                    stats["composite symbols"] += 1
                    stats["composite matches"] += int(observed == predicted)
            if len(exponents) == len(panel):
                assert sum(exponents) % p == phase(p,d)
                stats["panels"] += 1
    print("checks", dict(stats))


def large(data):
    for p in (332268407,337223773):
        assert fmpz(p).is_prime()
        quotient = (pow(2, p-1, p*p)-1)//p
        assert quotient != 0
        print("C mod p", p, quotient)
        times = []
        for trial in range(5):
            start = process_time()
            result = {}
            for d, h, panel in data:
                for ell, gamma in panel.items():
                    e = character(p,d,ell,h,gamma)
                    # M=7 mod 8 and all ell here are odd.
                    sign = jacobi((pow(2,p,ell)-1) % ell,ell)*(-1)**((ell-1)//2)
                    assert sign in (-1, 1)
                    result[ell] = (e,sign,e*pow(2,-1,p) % p)
            times.append((process_time()-start)*1000)
        for d, h, panel in data:
            assert sum(result[ell][0] for ell in panel) % p == phase(p,d)
        print("p, median CPU ms, (full log, sign, half log)", p,
              round(median(times), 4), result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the checks")
    start = process_time()
    data = panels()
    print("generator CPU ms", round(1000*(process_time()-start),4))
    checks(data)
    large(data)
