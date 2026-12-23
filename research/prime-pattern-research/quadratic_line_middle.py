"""Exact controls for real generator pairs and integer norm shells."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mat, fmpz_poly, nmod_poly

from quadratic_line_ideal import root_table
from quadratic_line_masks import lines
from quadratic_line_power import (ONE, Line, add, adjugate, centered, conjugate, height,
                                  multiply, norm, scale, sub)
from quadratic_line_start import K_BITS
from quadratic_middle import sqrt_pairs
from quadratic_real_companion import (add as plus, conj, mul, neg, positive, region,
                                      same_ideal)

THETA = (0, 1, 0, 0)
T = (0, 0, 1, 0)
SECOND = (0, 0, 0, 1)
BASIS = (ONE, THETA, T, SECOND)


def divisors(n, unitary=False):
    powers = []
    for p, e in fmpz(n).factor():
        exponents = (0, int(e)) if unitary else range(int(e)+1)
        powers.append([int(p)**v for v in exponents])
    return sorted(map(prod, product(*powers)))


def cone(u, v):
    """Full oriented fundamental region in the two real places."""
    if not positive(u):
        return False
    w, z = conj(u), conj(v)
    if not positive(w):
        w, z = neg(w), neg(z)
    twice, other = plus(v, v), plus(z, z)
    limit = mul((1, 1), w)
    if not (positive(plus(u, twice)) and positive(plus(limit, other))
            and positive(plus(limit, neg(other)))):
        return False
    bound = mul((-1, 1), u)
    if positive(plus(w, neg(other))):
        return positive(plus(bound, neg(twice)))
    return positive(plus(neg(bound), neg(twice)))


def lifts(r, stats):
    """Enumerate all generators in the relative unit section for this base element."""
    a, b = r
    radius = 3*a-1
    found = []
    for i in range(-isqrt(radius), isqrt(radius)+1):
        limit = isqrt(radius-i*i)
        stats["relative trials"] += 2*limit+1
        for j in range(-limit, limit+1):
            v = i-j, j
            square = a+2*(i*i+j*j), b+i*i+2*i*j-j*j
            for u in sqrt_pairs(square):
                if not positive(u):
                    continue
                stats["cone checks"] += 1
                use = cone(u, v)
                assert use == region((u, v), r)[1]
                if use:
                    assert all(not same_ideal((u, v), y, r) for y in found)
                    found.append((u, v))
                    yield u[0], i, u[1], j


def bases(a, d, n, stats, indexed):
    """r=e+ft in the positive base cone with r dividing a+dt."""
    root = isqrt(n)
    if indexed:
        for q in divisors(n):
            if q > root:
                break
            for f in range(-isqrt(q//2), isqrt(q//2)+1):
                value = q+2*f*f
                e = isqrt(value)
                stats["indexed trials"] += 1
                if e*e == value and 2*abs(f) < e:
                    u, v = mul((a, d), (e, -f))
                    if u % q == v % q == 0:
                        yield q, (e, f), (u//q, v//q)
    else:
        for e in range(1, isqrt(2*root)+1, 2):
            stats["base trials"] += e
            for f in range(-(e//2), e//2+1):
                q = e*e-2*f*f
                if q > root or n % q:
                    continue
                u, v = mul((a, d), (e, -f))
                if u % q == v % q == 0:
                    yield q, (e, f), (u//q, v//q)


def coprime(alpha, beta):
    rows = [multiply(element, basis) for element in (alpha, beta) for basis in BASIS]
    return fmpz_mat(rows).hnf().tolist()[:4] == [list(row) for row in BASIS]


def inverse_partner(alpha, sign, modulus):
    inverse = scale(adjugate(alpha), pow(norm(alpha), -1, modulus))
    return centered(multiply(inverse, (1, sign, 0, 0)), modulus)


def project(alpha, beta, k):
    value = multiply(alpha, beta)
    if (value[0], value[2], value[3]) != (2*k+1, k, 0):
        return None
    check = multiply(sub(THETA, SECOND), value)
    assert check == (2*value[1], 2*k+1, 0, -1)
    return value[1]


def generators():
    stats = Counter()
    for bits in (7, 8, 12):
        j = 5 if bits == 12 else bits-2
        k = 1 << bits
        for sign in (-1, 1):
            for m in range(2**(j-3)+1, 2**(j-2), 2):
                line = Line(bits, j, m, sign)
                n, a, b, d, den = line.candidate()
                c = b-k
                target = 2*k+1, c, k, 0
                assert norm(target) == -n
                eligible = gcd(a, d) == gcd(den, c) == 1
                rational = [q for q in divisors(n) if q*q < n]
                rational_unit = [q for q in rational if gcd(q, n//q) == 1]
                base, quartic, chosen = [], [], []
                for q, r, s in bases(a, d, n, stats, bits == 12):
                    assert mul(r, s) == (a, d)
                    base.append(q)
                    for alpha in lifts(r, stats):
                        assert norm(alpha) == q
                        raw = multiply(adjugate(alpha), target)
                        if any(x % q for x in raw):
                            continue
                        beta = tuple(x//q for x in raw)
                        assert project(alpha, beta, k) == c
                        assert norm(beta) == -n//q
                        quartic.append(q)
                        if coprime(alpha, beta):
                            chosen.append(q)
                        modulus = 1 << line.shift
                        recovered = inverse_partner(alpha, sign, modulus)
                        assert recovered == centered(beta, modulus)
                        stats["short exact"] += recovered == beta
                        if recovered == beta and q > 1:
                            stats["short nontrivial"] += 1
                        if q > (96 << j)**4:
                            assert recovered == beta
                if eligible:
                    assert sorted(base) == sorted(quartic) == rational
                    assert sorted(chosen) == rational_unit
                else:
                    stats["failed filters"] += 1
                    stats["base changes"] += sorted(base) != rational
                    stats["quartic changes"] += sorted(quartic) != rational
                    stats["unitary changes"] += sorted(chosen) != rational_unit
                stats["base pairs"] += len(base)
                stats["quartic pairs"] += len(quartic)
                stats["unitary pairs"] += len(chosen)
                stats["labels"] += 1
                stats["primes"] += int(fmpz(n).is_prime())
                assert len(chosen) % 2 == len(rational_unit) % 2 == int(fmpz(n).is_prime())
    print("Exact sections", dict(stats))


def planted():
    stats = Counter()
    for j, sign in product((5, 6, 7, 8), (-1, 1)):
        bits = 4*j+8
        modulus = 1 << (bits-j)
        step = 1 << ((bits-j+1)//2)
        for u in product((-1, 0, 1), repeat=4):
            alpha = add(ONE, scale(u, step))
            beta = multiply(sub(ONE, scale(u, step)), (1, sign, 0, 0))
            assert 2*height(beta) < modulus
            recovered = inverse_partner(alpha, sign, modulus)
            assert recovered == beta
            wrapped = add(beta, scale(ONE, modulus))
            assert centered(wrapped, modulus) == recovered != wrapped
            stats["short matches"] += 1
            stats["rejected by trace"] += project(alpha, beta, 1 << bits) is None
    assert stats["rejected by trace"] > 0
    print("Planted", dict(stats))


def positive_example():
    tried = lifted = 0
    stats = Counter()
    for bits, j, sign in product(range(13, 19), (5, 6), (-1, 1)):
        k = 1 << bits
        for m in range(2**(j-3)+1, 2**(j-2), 2):
            line = Line(bits, j, m, sign)
            n, a, b, d, den = line.candidate()
            tried += 1
            if gcd(a, d) != 1 or gcd(den, b-k) != 1:
                continue
            middle = {q for q in divisors(n, True) if q*q < n <= 4*q*q}
            if not middle:
                continue
            for q, r, _ in bases(a, d, n, stats, True):
                if q not in middle:
                    continue
                lifted += 1
                target = 2*k+1, b-k, k, 0
                for alpha in lifts(r, stats):
                    beta = inverse_partner(alpha, sign, 1 << line.shift)
                    if project(alpha, beta, k) == b-k:
                        assert multiply(alpha, beta) == target and coprime(alpha, beta)
                        print("Actual short match", bits, j, sign, m, q, alpha, beta,
                              tried, lifted, dict(stats))
                        return
                if lifted == 4:
                    print("No actual short match", tried, lifted, dict(stats))
                    return
    print("Exhausted known controls", tried, lifted, dict(stats))


def rational():
    stats = Counter()
    for _, rows in lines():
        for n, keep, label in rows:
            factors = fmpz(n).factor()
            choices = [(1, int(p)**int(e)) for p, e in factors]
            small = [q for q in map(prod, product(*choices)) if q*q < n]
            assert len(small) % 2 == label
            stats["raw"] += 1
            stats["repetitions"] += any(e > 1 for _, e in factors)
            if not keep:
                continue
            stats["accepted"] += 1
            stats["primes"] += label
            stats["unitary"] += len(small)
            for name, count in (("one bit", sum(4*q*q >= n for q in small)),
                                ("cube", sum(q**3 >= n for q in small))):
                stats[name+" terms"] += count
                stats[name+" affected"] += bool(count)
                stats[name+" parity changes"] += count % 2
                assert not label or count == 0
    assert stats["one bit parity changes"] and stats["cube parity changes"]
    print("Rational shells", dict(stats))


def norm_polynomial(line):
    high, p, t = line.coefficients()
    j = (1 << (2*line.j))+2*t*t
    return fmpz_poly([1, 0, -4*j, -8*p*t, 2*high])


def joint():
    stats = Counter()
    for bits in (13, 44):
        entries = [Line(bits, 9, m, sign) for sign in (-1, 1) for m in range(65, 128, 2)]
        values = [e.candidate()[0] for e in entries]
        polynomials = [norm_polynomial(e) for e in entries]
        for i, j in combinations(range(len(entries)), 2):
            u, v = entries[i].w, entries[j].w
            discriminant = 1
            for _ in range(4):
                delta = abs(norm(sub(u, v)))
                assert 0 < delta < 89**2*2**(4*entries[i].j)
                discriminant *= delta
                v = conjugate(v)
            assert discriminant == abs(int(polynomials[i].resultant(polynomials[j])))
            common = gcd(values[i], values[j])
            assert discriminant % common == 0
            stats["pairs"] += 1
            stats["shared"] += common > 1
            stats["repeated"] += any(e > 1 for _, e in fmpz(common).factor())
            stats["largest shared bits"] = max(stats["largest shared bits"], common.bit_length())
        for u in entries:
            v = u.w
            for _ in range(3):
                v = conjugate(v)
                assert 0 < abs(norm(sub(u.w, v))) < 2**(4*(u.j+4))
                stats["nontrivial stabilizer tests"] += 1
    print("Common norms", dict(stats))


def polynomial_checks():
    # Hermite interpolation at distinct fiber roots permits genuine double zeros.
    prime = 17
    t = nmod_poly([0, 1], prime)
    checks = 0
    for roots in ((2, 15), (5, 8, 9, 12)):
        polynomials = [t-r for r in roots]
        for move in range(len(roots)):
            f = prod(polynomials)**2
            for j, root in enumerate(roots):
                linear = polynomials[j]
                others = prod(p for p in polynomials if p != linear)
                cardinal = others*pow(int(others(root)), -1, prime)
                basis = (1-2*int(cardinal.derivative()(root))*linear)*cardinal**2
                f += roots[(j+move) % len(roots)]*basis
            for i, root in enumerate(roots):
                output = f-root
                for exponents in product(range(-2, 3), repeat=len(roots)):
                    forced = prod(p**abs(e) for p, e in zip(polynomials, exponents))
                    admissible = all(not e or (j+move) % len(roots) == i
                                     for j, e in enumerate(exponents))
                    assert bool(output % forced) != admissible
                    checks += 1
    # A generator-dependent shear preserves the line but moves its parameter.
    shears = 0
    for sign in (-1, 1):
        u = (1, sign, 0, 0)
        for c in range(-13, 4):
            target = (17, c, 8, 0)
            v = scale(multiply(adjugate(u), target), norm(u))
            assert multiply(u, v) == target
            for h in (-3, 1, 5):
                shifted = add(v, scale(multiply(THETA, adjugate(u)), h))
                assert project(u, shifted, 8) == c+h*norm(u)
                shears += 1
    print("Polynomial supports, exact shears", checks, shears)


def multiplicity(width_bits):
    # Dirichlet majorant at 1+delta for split primes up to 2 K^2.
    log_height = (2*K_BITS+1)*arb(2).log()
    delta = 1/(20*log_height)
    mass = (delta*log_height).exp()*(2*(1+1/delta)).log()/4
    assert mass < 6
    for threshold in (100, 128, 160):
        # Ten consecutive r's account for every floor(7r/10) rounding.
        tail = Q()
        for r in range(threshold, threshold+10):
            h = 7*r//10
            initial = Q(30*4**r*6**h*factorial(r-h), factorial(r))
            ratio = Q(4**10*6**7*(r-h+3)**3, (r+1)**10)
            assert ratio < Q(1, 2)
            tail += 2*initial
        print("Split mass cap, threshold, tail fraction cap, norm exponent",
              float(mass), threshold, float(tail), width_bits-10-2*(threshold-1))
        assert tail < Q(1, 1024)


def table():
    # Above the new wheel, the mass and the number of excluded prime ideals
    # still fit the deliberately loose absolute bounds.
    assert 2.622+0.038 < 3 and 4*(2**27+4*K_BITS+4) < 2**31
    assert 3**64*2**160 < factorial(64)
    # Every pair of endpoints costs <2^76 T^(3/4) / Norm(V)^(3/4).
    assert 2*10**5*2*(1+2*K_BITS+2)**2 < 2**76
    width_bits = 2*K_BITS-41_519_000
    error_bits = 3*K_BITS//2+76+1960
    assert error_bits+100 < width_bits
    assert 10*2**6 < 2**27
    # Distinct integer norms via a divisor second moment and Cauchy.
    multiplicity_bits = 1+15*28
    distinct_bits = 2*(width_bits-9)-2*K_BITS-multiplicity_bits
    assert distinct_bits > 83_000_000
    limit = 4096
    counts = Counter(q for q, _ in root_table(limit))
    matches = 0
    for n in range(1, limit+1, 2):
        factors = fmpz(n).factor()
        if any(e > 1 or int(p) % 16 not in (1, 15) for p, e in factors):
            continue
        assert counts[n] == 4**len(factors)
        matches += 1
    assert sum(x*x for x in counts.values()) <= limit*(1+limit.bit_length())**15
    print("Width, sieve error, distinct norm bits, squarefree small norms",
          width_bits, error_bits, distinct_bits, matches)
    multiplicity(width_bits)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 112
    start = process_time()
    generators()
    planted()
    positive_example()
    rational()
    joint()
    polynomial_checks()
    table()
    print("CPU excluding imports", process_time()-start)
