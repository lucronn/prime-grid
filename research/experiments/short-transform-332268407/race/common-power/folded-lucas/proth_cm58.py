"""The ramified CM edge, its nondual continuations and the Jacobi gates."""

from collections import Counter
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz, fmpz_poly


def invariants(a, b):
    """Numerator and denominator of j on y² = x(x² + ax + b)."""
    return 256*(a*a-3*b)**3, b*b*(a*a-4*b)


def cm_check():
    t = fmpz_poly([0, 1])
    rel = t*t-5*t-1
    a = 396*t**3
    delta = a*a-8
    assert (delta-8*t**12) % rel == 0
    p, q = invariants(a, 2)
    poly = fmpz_poly.hilbert_class_poly(-232)
    assert poly.degree() == 2
    assert (p*p+int(poly[1])*p*q+int(poly[0])*q*q) % rel == 0
    u, v = invariants(-2*a, delta)
    r, s = invariants(396*(5-t)**3, 2)
    assert (u*s-r*v) % rel == 0 and (p*v-u*q) % rel != 0
    print("Maximal order", poly)


def valuation(y):
    return (y & -y).bit_length()-1


def advance(a, r, n):
    return (a+6*r) % n, 4*r*(a+2*r) % n


def all_edges():
    """Inspect both CM conjugates, all kernels and the first obstruction."""
    limit = 8192
    polynomials = [fmpz_poly.hilbert_class_poly(-232*4**k) for k in range(4)]
    counts = Counter()
    for y in range(1, isqrt(limit//58)+1):
        for x in range(1, isqrt(limit-58*y*y)+1, 2):
            p = x*x+58*y*y
            if not fmpz(p).is_prime():
                continue
            counts["primes"] += 1
            root = int(fmpz(29).sqrtmod(p))
            states = []
            squares = {i*i % p for i in range(1, (p+1)//2)}
            for d in (root, -root):
                lam = (5+d)*pow(2, -1, p) % p
                a = 396*lam**3 % p
                states.append((a, 2))
                values = [i*(i*i+a*i+2) % p for i in range(p)]
                trace = sum((v != 0)-2*(v in squares) for v in values)
                assert abs(trace) == 2*x
                counts["traces"] += 1
            for k in range(valuation(y)+1):
                assert len(states) == 2**(k+1)
                assert prod(b for a, b in states) % p == pow(2, 14*2**k-12, p)
                endpoints = set()
                next_states = []
                for a, b in states:
                    delta = (a*a-4*b) % p
                    assert b and delta
                    u, v = invariants(-2*a, delta)
                    j = u*pow(v, -1, p) % p
                    assert polynomials[k](j) % p == 0
                    endpoints.add(j)
                    counts["endpoints"] += 1
                    assert (b in squares) == (k < valuation(y))
                    if b in squares:
                        r = int(fmpz(b).sqrtmod(p))
                        next_states.extend(advance(a, sign*r, p) for sign in (1, -1))
                assert len(endpoints) == len(states)
                states = next_states
            assert not states
    print("Finite CM checks", dict(counts))


def principal_depth(p, S):
    """Cornacchia with the supplied square root of -58 modulo p."""
    a, b = p, pow(S, -1, p)
    while b*b > p:
        a, b = b, a % b
    square, rem = divmod(p-b*b, 58)
    y = isqrt(square)
    if rem or y*y != square:
        return -1
    return valuation(y)


def lifted_root(a, n, factors):
    """A test oracle with supplied primes. Lift only unit roots."""
    total = 0
    assert gcd(a, n) == 1
    for p, e in factors:
        if fmpz(a).jacobi(p) < 0:
            return None
        root = int(fmpz(a % p).sqrtmod(p))
        modulus = p
        for _ in range(e-1):
            root += modulus*((a-root*root)//modulus*pow(2*root, -1, p) % p)
            modulus *= p
        other = n//modulus
        total += root*other*pow(other, -1, modulus)
    root = total % n
    assert (root*root-a) % n == 0
    return root


def composites():
    counts = Counter()
    failures = Counter()
    examples = {}
    for u in range(3, 11):
        for s in range(1, 256, 2):
            if s % 3 == 0:
                continue
            S = s << u
            n = 1+58*S*S
            factors = [(int(p), e) for p, e in fmpz(n).factor()]
            prime = len(factors) == 1 and factors[0][1] == 1
            counts["primes" if prime else "composites"] += 1
            counts["repeated"] += any(e > 1 for _, e in factors)
            depths = []
            for p, _ in factors:
                depth = principal_depth(p, S)
                assert (depth >= 0) == (fmpz(29).jacobi(p) == 1)
                depths.append(depth)
            stop = min(depths)
            assert fmpz(29).jacobi(n) == 1
            d = lifted_root(29, n, factors)
            if d is None:
                assert not prime and stop < 0
                failures[-1] += 1
                continue
            lam = (5+d)*pow(2, -1, n) % n
            a, b = 396*lam**3 % n, 2
            for k in range(u):
                assert fmpz(b).jacobi(n) == 1
                counts["composite gates" if not prime else "prime gates"] += 1
                r = lifted_root(b, n, factors)
                if r is None:
                    assert not prime and k == stop
                    failures[k] += 1
                    examples.setdefault(k, (u, s, n, factors, b))
                    break
                assert k < stop
                a, b = advance(a, r, n)
            else:
                assert stop >= u
                assert fmpz(b).jacobi(n) == -1
                counts["full composite" if not prime else "full prime"] += 1
                if not prime:
                    print("Full composite", u, s, n, factors, depths)
            assert prime == (stop >= u) or n >= (1+58*4**u)**2
    print("Label checks", dict(counts))
    print("First failed square root", sorted(failures.items()))
    print("First failure at each nested level", sorted(examples.items()))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    cm_check()
    all_edges()
    split = process_time()
    composites()
    end = process_time()
    print("CPU field checks, labels and total", split-start, end-split, end-start)
