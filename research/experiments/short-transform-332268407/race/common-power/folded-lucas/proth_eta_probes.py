"""Character probes on the actual Gaussian representations, with a conditional budget."""

from itertools import product
from math import comb, factorial, gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, fmpz, nmod_poly

from proth_eta import CLEAN, EXPONENT, LIMIT


def oriented_points(n):
    """Small oracle using positive coordinates and independent signs modulo three."""
    pairs = []
    for y in range(4, isqrt(n)+1, 4):
        x = isqrt(n-y*y)
        if x*x+y*y == n:
            pairs.append((x if x % 3 == 1 else -x, y if y % 3 == 1 else -y))
    return pairs


def jacobi(x, q):
    return int(fmpz(x).jacobi(q))


def probe(points, a):
    q = a*a+1
    return sum(jacobi(x+a*y, q) for x, y in points)


def theta(points):
    return sum(1 if y % 8 == 0 else -1 for _, y in points)


def passes(n, points, a):
    q = a*a+1
    common = gcd(n, q)
    if common != 1:
        return common == n
    return probe(points, a) % 3 != 0


def predicted_magnitude(factors, chi):
    """Absolute value of a normalized character sum, from rational factorizations."""
    result = 1
    for p, e in factors:
        if p % 4 == 3 or chi(p) == -1:
            if e % 2:
                return 0
        else:
            result *= e+1
    assert result % 2 == 0
    return result//2


def compare_products(size=10_000):
    checks = divisor_checks = 0
    for k in range(size):
        n = 17+24*k
        points = oriented_points(n)
        factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
        assert abs(theta(points)) == predicted_magnitude(factors, lambda p: jacobi(2, p))
        eligible = theta(points) % 3 and all(e == 1 for p, e in factors)
        if eligible:
            divisors = [1]
            for p, _ in factors:
                divisors += [p*d for d in divisors]
        for a in (0, 2, 4, 6, 8, 12, 16, 18, 34, 50):
            q = a*a+1
            if gcd(q, n) > 1:
                continue
            twist = jacobi(n, q) == -1

            def chi(p):
                return jacobi(p, q)*(jacobi(p, 3) if twist else 1)

            value = abs(probe(points, a))
            assert value == predicted_magnitude(factors, chi)
            if eligible:
                assert 2*value == sum(chi(d) for d in divisors)
                square = all(jacobi((3 if twist else 1)*q, p) == 1 for p, _ in factors)
                assert bool(value) == square
                divisor_checks += 1
            checks += 1
    print("Factor checks", size, "coprime probes", checks, "divisor checks", divisor_checks)


def all_shifts():
    # Every even representative 2t, including gcd exceptions and a=0.
    tests = 0
    for primes in ((17, 73), (41, 73), (17, 97), (17, 41, 89)):
        n = prod(primes)
        assert n % 24 == 17 and all(p % 8 == 1 for p in primes)
        points = oriented_points(n)
        observed = sum(passes(n, points, 2*t) for t in range(n))
        first = prod((p-3)//2 for p in primes)
        second = prod((p-3)//2 if p % 3 == 1 else (p-1)//2 for p in primes)
        assert observed == first+second+2**len(primes)
        assert 2**(len(primes)-1)*observed <= n
        tests += n
        print("All shifts", n, "kept", observed, "fraction", round(observed/n, 6))
    print("Total exact shift checks", tests)


def mask_tables(a, residue):
    """Separate the one-dimensional weights on x^2+y^2 = residue mod q."""
    q = a*a+1
    xs = {}
    ys = {}
    for v in range(q):
        xs.setdefault(v*v % q, []).append(v)
        ys.setdefault((residue-v*v) % q, []).append(v)
    left = [0]*q
    right = [0]*q
    for key in xs.keys() & ys.keys():
        x0, y0 = xs[key][0], ys[key][0]
        corner = jacobi(x0+a*y0, q)
        for x in xs[key]:
            left[x] = jacobi(x+a*y0, q)
        for y in ys[key]:
            right[y] = corner*jacobi(x0+a*y, q)
        for x, y in product(xs[key], ys[key]):
            assert left[x]*right[y] == jacobi(x+a*y, q)
    return left, right


def check_masks(size=1500):
    def make_series(indices, weight, modulus):
        values = [0]*size
        for index, coordinate in indices:
            if 0 <= index < size:
                values[index] = weight[coordinate % modulus] % 3
        return nmod_poly(values, 3)

    limit = isqrt(2*size)+2
    odd = [(i*(3*i-1)//2, 1-6*i) for i in range(-limit, limit+1)]
    even = [(6*j*j+4*j, 4*(3*j+1)) for j in range(-limit, limit+1)]
    cases = 0
    for a in (2, 4, 6):
        q = a*a+1
        assert fmpz(q).is_prime()
        for residue in range(1, q):
            left, right = mask_tables(a, residue)
            polynomial = make_series(odd, left, q)*make_series(even, right, q)
            start = (residue-17)*pow(24, -1, q) % q
            for k in range(start, size, q):
                assert int(polynomial[k]) == probe(oriented_points(24*k+17), a) % 3
                cases += 1
    print("Separated coefficient checks", cases)


def held_out(m=15, size=2048):
    """Run the small pipeline before factoring or asking for any primality labels."""
    rng = Random(332_192_807)
    rows = []
    for t in range(size):
        n = 1+((2+3*t) << m)
        if gcd(n, 5*7*11*13) != 1:
            continue
        points = oriented_points(n)
        if theta(points) % 3 == 0:
            rows.append((n, 0))
            continue
        reached = 1
        for _ in range(20):
            if not passes(n, points, 2*rng.randrange(n)):
                break
            reached += 1
        rows.append((n, reached))
    truth = [(n, r, bool(fmpz(n).is_prime())) for n, r in rows]
    assert all(r == 21 for n, r, prime in truth if prime)
    primes = sum(prime for _, _, prime in truth)
    late = [(n, fmpz(n).factor()) for n, r, prime in truth if not prime and r == 21]
    assert all(any(e > 1 for _, e in factors) for _, factors in late)
    counts = [sum(r > j and not prime for _, r, prime in truth) for j in (0, 1, 2, 5, 20)]
    print("Held-out inputs", len(rows), "primes", primes,
          "composites after 0, 1, 2, 5, 20 probes", counts)
    print("Repeated-factor survivors", len(late), "examples", late[:2])


def budget():
    # Explicit hypotheses are in the accompanying note. Use the finite
    # convolution bound, not an asymptotic limit, for the first-stage mean.
    low, high = arb(149)/10**9, arb(151)/10**9
    u = arb(EXPONENT+28)/28
    a = arb(1)/4
    x = u-1
    ratio = (a*(x.log()-arb.const_euler())).exp()/(1+a).gamma()
    ratio *= (x/(x-1))**(a*a)
    first_mean = CLEAN*high*ratio
    assert first_mean < arb("49.314")
    # Inclusion-exclusion of the at-least-one event through an even order.
    lam = CLEAN*high
    error = lam**13/factorial(13)
    for j in range(2, 13):
        error += (lam**j*comb(j, 2))/(factorial(j)*(LIMIT-1))
    found = 1-(1-low)**CLEAN-error
    assert found > arb("0.58028")
    cap, rounds = 1500, 20
    square_risk = arb(CLEAN)/(7*LIMIT)
    total = found-square_risk-first_mean/cap-arb(cap)/2**rounds
    cost = CLEAN*4+cap*rounds*90+2*2_256_001+1000
    assert total > arb("0.5428") and cost < 365*86400
    print("Model, first upper mean", float(first_mean), "at least one", float(found),
          "after losses", float(total), "conditional seconds", cost)


if __name__ == "__main__":
    start = process_time()
    compare_products()
    all_shifts()
    check_masks()
    held_out()
    budget()
    print("CPU seconds", round(process_time()-start, 3))
