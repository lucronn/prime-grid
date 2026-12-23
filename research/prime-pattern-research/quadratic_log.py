"""Exact scalar and quadratic logarithm controls for quadratic_log.md."""

from fractions import Fraction
from itertools import combinations
from math import factorial, gcd, isqrt, prod
import sys
from time import process_time

from flint import ctx, fmpz

from quadratic_band import PREVIOUS
from quadratic_queries import SMALL, SIZE, is_prime, reduced_rows

sys.path.append(str(PREVIOUS))
from proth_diffusion_fareywhole import shortest

M = 332_192_807
FIRST = 3073
LAST = FIRST + 6*(SIZE-1)
P = 9_281
PRIMES = (20_483, P)
OUTPUT = 3**17


def scalar_certificate(p):
    """Return all relevant high-valuation scalar exceptions without scanning labels."""
    assert is_prime(p) and 6*SMALL < p**2
    scale = 29*pow(2, M, p**3) % p**3
    units = raised = singular = 0
    exceptional = set()
    for r in range(1, p):
        n = 1 + scale*r*r
        if n % p == 0:
            singular += 1
            continue
        # The Teichmuller representative of n mod p, lifted to p squared.
        teich = pow(n, p, p**2)
        offset = ((teich-n)//p) * pow(2*scale*r, -1, p) % p
        root = r + p*offset
        assert pow(1+scale*root*root, p-1, p**2) == 1
        units += 1
        for s in range(root, LAST+1, p**2):
            if s >= FIRST and s % 6 == 1:
                raised += 1
                if pow(1+scale*s*s, p-1, p**3) == 1:
                    exceptional.add((s-FIRST)//6)
    multiples = [s for s in range(p, LAST+1, p) if s % 6 == 1]
    exceptional.update((s-FIRST)//6 for s in multiples if s % (p*p) == 0)
    witnesses = {14_355_648: 101, 33_824_631: 61} if p == P else {}
    assert exceptional == set(witnesses)
    for index, divisor in witnesses.items():
        assert (1+29*pow(2, M, divisor)*(FIRST+6*index)**2) % divisor == 0
    print("p, scale, units, excluded classes, lifts, multiples, exceptional",
          p, scale, units, singular, raised, len(multiples), sorted(exceptional))


def ternary_certificate():
    # Lift s directly, then convert to the unique odd slope in the prescribed class.
    root = 1
    for j in range(2, 20):
        modulus = 3**j
        a = 29*pow(2, M-1, modulus) % modulus
        candidates = [root + digit*(modulus//3) for digit in range(3)]
        root, = [s for s in candidates if (1 + a*s*s) % modulus == 0]
        s = root if root % 2 else root + modulus
        index = (s-FIRST)//6 % (modulus//3)
        if j >= 16:
            print("3-adic level, first raw index, count", j, index,
                  len(range(index, SIZE, modulus//3)))
            assert (index < SIZE) == (j <= 18)
            for i in range(index, SIZE, modulus//3):
                n = 1+29*pow(2, M, 3**35)*(FIRST+6*i)**2
                ell = (pow(n, 2*3**33, 3**68)-1)//3**34
                assert ell % 3**(j-1) == 0 and ell % 3**18


def scalar_log(d, p=P):
    """log(d^(P-1))/P, reduced modulo P cubed."""
    assert d % p
    z = (pow(d, p-1, p**4)-1)//p
    return (z - p*z*z*pow(2, -1, p**3) + p**2*z**3*pow(3, -1, p**3)) % p**3


def product(x, y, m):
    a, b = x
    c, d = y
    return (a*c-58*b*d) % m, (a*d+b*c) % m


def power(x, exponent, m):
    value = (1, 0)
    while exponent:
        if exponent & 1:
            value = product(value, x, m)
        x = product(x, x, m)
        exponent >>= 1
    return value


def coefficients():
    result = []
    for j in range(1, 21):
        unit = j
        coefficient = (-3)**(j-1)
        while unit % 3 == 0:
            unit //= 3
            coefficient //= 3
        result.append(coefficient*pow(unit, -1, OUTPUT) % OUTPUT)
    return result


LOG = coefficients()


def orientation(z):
    """Real part after multiplying the normalized logarithm by 1-T."""
    a, b = power(z, 8, 3*OUTPUT)
    assert a % 3 == 1 and b % 3 == 0
    v = ((a-1)//3, b//3)
    u = (0, 0)
    for coefficient in reversed(LOG):
        u = product(((u[0]+coefficient) % OUTPUT, u[1]), v, OUTPUT)
    return (u[0] + 58*u[1]) % OUTPUT


def lifted_orientation(z):
    a, b = power(z, 8*3**16, OUTPUT**2)
    assert (a-1) % OUTPUT == b % OUTPUT == 0
    return ((a-1 + 58*b)//OUTPUT) % OUTPUT


def ideal_log(y, d):
    a, b, k = shortest(y, d)
    z = ((a*a-58*b*b)//k, 2*a*b//k)
    assert z[0]**2+58*z[1]**2 == d*d
    assert (y*z[0]-z[1]) % d == 0
    value = orientation(z)
    assert value == lifted_orientation(z)
    return value*pow(2, -1, OUTPUT) % OUTPUT


def check_logs():
    count = 0
    for a in range(-12, 13):
        for b in range(-12, 13):
            if (a*a+58*b*b) % 3:
                z = (a, b)
                assert orientation(z) == lifted_orientation(z)
                assert orientation(z) == orientation((-a, -b))
                count += 1
    for y in (2, 5, 8):
        assert orientation((1, y)) % 3 == 2
    for p in PRIMES:
        for d in range(1, 256):
            assert scalar_log(d, p) == (pow(d, (p-1)*p**2, p**6)-1)//p**3
    print("Quadratic and scalar power checks", count, 255*len(PRIMES))


def control(y, factors):
    n = 1+58*y*y
    assert y % 3 == 2
    total = orientation((1, y))
    assert total % 3 == 2
    squarefree = [(1, 1)]
    for p in factors:
        squarefree.extend([(p*d, -sign) for d, sign in squarefree])
    quadratic = 0
    for d, sign in squarefree:
        ideal = ideal_log(y, d)
        assert (ideal + ideal_log(y, n//d)) % OUTPUT == total
        quadratic -= sign*ideal
    quadratic = quadratic*pow(total, -1, OUTPUT) % OUTPUT
    for p in PRIMES:
        multiplier = scalar_weight(n, p)
        ordinary = -sum(sign*scalar_log(d, p) for d, sign in squarefree)
        assert ordinary*multiplier % p**3 == p*quadratic
    return quadratic


def scalar_weight(n, p):
    scalar = scalar_log(n, p)
    assert scalar % p**2
    loss = p if scalar % p == 0 else 1
    return (p//loss)*pow(scalar//loss, -1, p**3) % p**3


def subset_checks():
    rows = []
    for i, length, defect in reduced_rows():
        y = (FIRST+6*i) << 147
        n = 1+length
        factors = [n]
        if defect:
            s = defect+2
            p = (s-isqrt(s*s-4*n))//2
            factors = [p, n//p]
        assert all(fmpz(p).is_prime() for p in factors)
        hit = control(y, factors)
        assert hit == int(defect == 0)
        rows.append((i, hit, int(defect == 0)))
    checks = 0
    for b, a in [(14, 17), (17, 7), (30, 7)]:
        weights = [0] + [pow(a, j, SMALL) for j in range(b-1)]
        for h in range(1, len(rows)+1):
            for group in combinations(rows, h):
                total = sum(weights[i % b]*hit for i, hit, _ in group)
                oracle = sum(weights[i % b]*label for i, _, label in group)
                assert total % OUTPUT == total % P**2 == oracle
                checks += 1
    print("Eight verified labels, three alphabets, subset sums", checks)


def mobius(limit):
    values = [1]*(limit+1)
    crossed = bytearray(limit+1)
    for p in range(2, limit+1):
        if crossed[p]:
            continue
        for k in range(p, limit+1, p):
            values[k] = -values[k]
            crossed[k] = 1
        for k in range(p*p, limit+1, p*p):
            values[k] = 0
    return values


def small_aggregate():
    # Compute whole weighted responses directly from oriented norm rows.
    start = process_time()
    ys = list(range(2, 72, 3))
    top = 1+58*ys[-1]**2
    signs = mobius(top)
    weights = [0] + [pow(7, j, SMALL) for j in range(16)]
    scaled = [weights[j % 17]*pow(orientation((1, y)), -1, OUTPUT) % OUTPUT
              for j, y in enumerate(ys)]
    # Output modulo OUTPUT covers six hits. Check two 12-label groups separately.
    answers = [0, 0]
    rows = incidences = 0
    for g in (1, 29):
        h = 58//g
        for b in range(1, isqrt(top//g)+1, 2):
            for c in range(1, isqrt((top-g*b*b)//h)+1):
                d = g*b*b+h*c*c
                if not signs[d] or gcd(g*b, d) != 1:
                    continue
                rows += 1
                root = c*pow(g*b, -1, d) % d
                for sign in (1, -1):
                    first = (sign*root-2)*pow(3, -1, d) % d
                    if first >= len(ys):
                        continue
                    z = (g*b*b-h*c*c, sign*2*b*c)
                    value = orientation(z)*pow(2, -1, OUTPUT) % OUTPUT
                    for index in range(first, len(ys), d):
                        assert (1+58*ys[index]**2) % d == 0
                        assert value == ideal_log(ys[index], d)
                        answers[index//12] -= signs[d]*value*scaled[index]
                        incidences += 1
    elapsed = process_time()-start
    scalar_start = process_time()
    scaled = {1+58*y*y: (j//12, weights[j % 17]*scalar_weight(1+58*y*y, P))
              for j, y in enumerate(ys)}
    ordinary = [0, 0]
    probes = 0
    for d in range(2, top+1):
        if not signs[d] or d % P == 0:
            continue
        for n in range(d, top+1, d):
            probes += 1
            if n in scaled:
                group, weight = scaled[n]
                ordinary[group] -= signs[d]*scalar_log(d)*weight
    scalar_elapsed = process_time()-scalar_start
    direct_start = process_time()
    labels = [is_prime(1+58*y*y) for y in ys]
    trial = process_time()-direct_start
    for j, y in enumerate(ys):
        n = 1+58*y*y
        factors = [int(p) for p, _ in fmpz(n).factor()]
        assert control(y, factors) == labels[j]
    for block in range(2):
        indices = range(12*block, 12*(block+1))
        expected = sum(weights[j % 17] for j in indices if labels[j])
        assert expected < OUTPUT and answers[block] % OUTPUT == expected
        assert ordinary[block] % P**3 == P*expected
    print("Form rows, incidents, primes, exact sums", rows, incidences, sum(labels),
          [v % OUTPUT for v in answers])
    print("Form aggregate with checks, trial CPU", elapsed, trial)
    print("Scalar multiple probes and CPU with supplied Mobius table", probes, scalar_elapsed)


def triples():
    limit = 4095
    counts = [0]*(limit+1)
    primitive = [0]*(limit+1)
    for a in range(1, limit+1):
        for b in range(1, limit//a+1):
            common = gcd(a, b)
            for c in range(1, limit//(a*b)+1):
                n = a*b*c
                counts[n] += 1
                primitive[n] += gcd(common, c) == 1
    signs = mobius(limit)
    uncorrected = []
    roots = eligible = 0
    for n in range(2, limit+1):
        exponents = [int(e) for _, e in fmpz(n).factor()]
        corrected = sum(signs[d]*counts[n//d**3] for d in range(1, 16)
                        if n % d**3 == 0)
        assert corrected == primitive[n] == 3**len(exponents)*prod(exponents)
        if n % 2 and n <= 255:
            assert sum((a**3-a) % n == 0 for a in range(n)) == 3**len(exponents)
            roots += 1
        if gcd(n, 6) == 1 and gcd(*exponents) == 1:
            eligible += 1
            pairs = sum(n % d == 0 and gcd(d, n//d) == 1
                        for d in range(1, isqrt(n)+1))
            assert corrected//3 % 3 == pairs % 2 == is_prime(n)
            if counts[n]//3 % 3 != is_prime(n):
                uncorrected.append(n)
    print("Triple identities, odd root checks, nonpowers, uncorrected errors",
          limit-1, roots, eligible, uncorrected)


def support():
    # The dyadic primorial bound uses no table of the actual primes.
    s = sum(Fraction(4, j) for j in range(4, 25))
    assert s*31/29 < Fraction(84, 10)
    assert s**64/factorial(64) < Fraction(1, 2**100)
    t = Fraction(84, 10)
    partial = sum(t**j/factorial(j) for j in range(32))
    assert partial + t**32/factorial(32)/(1-t/33) < 4500
    k = 83_048_195
    assert 63*26+2 < k-40
    assert Fraction(2, 2**25) + Fraction(256, k+5) + Fraction(1, 2**40) < Fraction(1, 2**18)
    assert Fraction(2, 3*4500) - Fraction(1, 2**18) - Fraction(1, 2**38) > Fraction(1, 2**13)
    assert 2*k + 10 < M//2
    print("Universal nonzero support exceeds 2^", k-13)
    total = both = 0
    for j in range(1, 1025):
        c = 3*j-1
        d = 1+58*c*c
        if all(p > 64 and e == 1 for p, e in fmpz(d).factor()):
            assert orientation((1, c)) % 3 == 2
            assert orientation((1, -c)) % 3 == (0, 1, 2)[j % 3]
            both += j % 3 != 0
            total += 1
    print("Tiny support with squarefree norms and cutoff 64, plus and both", total, both)


def extended_support():
    # This uses only bit lengths, short rational inequalities and tiny Pell cases.
    bits = 1 << 18
    assert 1 + 4*16*Fraction(7, 10) < 46
    assert Fraction(46*31, 29) < 50
    # Atanh at 1/3 bounds log(2) on both sides.
    partial = sum(Fraction(2, (2*j+1)*3**(2*j+1)) for j in range(3))
    assert 50 < 73*partial and partial + Fraction(2, 7*3**7)*Fraction(9, 8) < Fraction(7, 10)
    assert 46**256 * 2**260 < factorial(256)
    assert Fraction(2, 3*2**73) - Fraction(1, 2**100) > Fraction(1, 2**74)
    for k, ceiling in ((83_048_195, M//2), (166_096_395, M)):
        assert 2*k+10 < ceiling
        assert (bits+1)*255+2 < k-120
        assert min(bits-1, k//4-1) > 120
        assert k//2+11+(2*k+12).bit_length() < k-120
        main_bits = k-74
        incident_bits = 332_192_870//bits+24
        print("Large sieve support, incident cap, rarity exponent",
              main_bits, incident_bits, main_bits-incident_bits)
    checked = 0
    for c in range(1, 33):
        a = 1+58*c*c
        # Multiply the seed by the unit (2a-1) + 2c sqrt(58a).
        p, y = 1, c
        for _ in range(3):
            next_p = (2*a-1)*p + 116*c*y
            next_y = (2*a-1)*y + 2*a*c*p
            assert a*next_p**2 - 58*next_y**2 == 1
            real = a*next_p*p - 58*next_y*y
            imag = p*next_y - next_p*y
            assert real >= 2 and imag > 0 and real**2-58*a*imag**2 == 1
            checked += 1
            p, y = next_p, next_y
    print("Pell quotient checks", checked)


def rectangle():
    modulus = 9*prod(p for p in range(2, 30) if p != 3 and is_prime(p))
    assert modulus < 2**35 and gcd(233, modulus) == 1
    local = 0
    for p in range(31, 98):
        if is_prime(p):
            roots = sum((b*b+58*c*c) % p == 0 for b in range(p) for c in range(p))
            assert roots == 1 + (p-1)*(1+int(fmpz(-58).jacobi(p)))
            local += 1
    counts, oriented = {}, set()
    for b in range(1, 65):
        if gcd(b, 58) > 1:
            continue
        for c in range(1, 65):
            n = b*b+58*c*c
            counts[n] = counts.get(n, 0)+1
            if gcd(b, c) == 1:
                for sign in (-1, 1):
                    r = sign*c*pow(b, -1, n) % n
                    assert (1+58*r*r) % n == 0 and (n, r) not in oriented
                    oriented.add((n, r))
    for n, count in counts.items():
        factors = fmpz(n).factor()
        bound = prod(int(e)+1 for p, e in factors)
        assert count <= bound
        assert bound == prod(sum(2**int(e > 2*j) for j in range(int(e)//2+1))
                             for p, e in factors)
    print("Local counts, representations, norms, distinct signed roots",
          local, sum(counts.values()), len(counts), len(oriented))
    for k in (83_048_195, 166_096_395):
        assert 66_846_980 < k-200 and k//4 > 220
        assert 8*59*6*8 < 2**15
        for cutoff in (25, 1 << 18):
            incidence = 332_192_870//cutoff+24
            print("Rectangle support, cutoff bits, incident cap, rarity exponent",
                  2*k-180, cutoff, incidence, 2*k-180-incidence)


if __name__ == "__main__":
    ctx.threads = 1
    for prime in PRIMES:
        scalar_certificate(prime)
    ternary_certificate()
    check_logs()
    subset_checks()
    small_aggregate()
    triples()
    support()
    extended_support()
    rectangle()
