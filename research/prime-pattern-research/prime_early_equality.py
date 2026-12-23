"""Whole-modulus equality screens in uniformly translated binary prime searches."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, gcd, isqrt, lcm, prod
from time import process_time_ns


S = 166_096_404
E = S-2
B = 2*S-1
BLOCK = 100_000_000
JOBS = 4_972_340
PRODUCT = Q("0.0066899224")
FULL = Q("26.11")*86_400
PRICE = FULL/PRODUCT
YEAR = 31_557_600
CONVERSION = Q(BLOCK, JOBS)/Q(".999319")
SIEVE = (3, 5, 7, 11, 13, 17)


def rare_events():
    linear = 2**40
    products = 915
    height_exponent = products+123
    assert linear*(2*2**products*(linear+linear**2)+1) < 2**height_exponent
    assert 2*2**height_exponent+1 < 2**1040
    assert 2**1040 < 1844**96
    log_product = Q(3, 2)*(1843*48+1)
    log_large = height_exponent+1-Q(E, 80)
    log_small = 1+log_product-Q(79*E, 7680)
    assert max(log_large, log_small) < -1_575_845
    assert 2*BLOCK < 2**28
    print("915 products, raw log2 terms", float(log_large), float(log_small))

    # One bound for the entire lower interval of product counts and menu budgets.
    q = 600_000+10_000_000+123+80
    delta = Q(4, q)
    assert 2*delta < Q(1, 100) and 3**99 > 2**100
    # Sum_{odd n>=3} n^(-2+2 delta) <= integral from 2 to infinity < 1.
    assert 2**99 > (Q(100, 99))**100
    assert 2*sum(Q(1, (2*j+1)*3**(2*j+1)) for j in range(3)) > Q(".69")
    smooth = 1-delta*(E-q)+(15*(1+Q(2, q))+1)/Q(".69")
    assert smooth < -34 and q < E
    ratio = CONVERSION*(PRICE+1)*(Q(1, 2**34)+Q(1, 2**79))
    assert ratio < Q(".396")
    print("Through 600000, smooth log2 and relative credit", float(smooth), float(ratio))


def prices():
    assert Q(19**129, factorial(129)) < Q(1, 10**50)
    assert Q(".068")+Q(1, 10**50) < Q(".0681")
    assert Q(".00068")+Q(1, 2**255) < 1-Q(".999319")
    assert Q(2**26+1, 2**26-1)*Q(2**26, 2**26-1) < Q("1.0000001")
    assert 2*S < 2**29
    assert 2*(83_000_123+29)+2+26*128 < E-90_000
    assert Q("1.0000001")*Q(1, 2) < Q(".500001")
    assert Q("1.0000001")*9 < 20*Q(".500001")
    assert Q(2**26, 2**26-1)*83_000_126 < 83_000_128
    print("Full-test product equivalent and baseline T4-years",
          float(PRICE), float(FULL*(JOBS+1)/YEAR))
    for t, b in ((600_000, 10_000_000), (73_000_000, 10_000_000),
                 (83_000_000, 0), (10_000_000, 0), (915, 0)):
        h = t+b+123
        # E(W) <= (h+3)/(1-2^-26) < h+5 over the entire range.
        variance = Q(".500001")*(h+10)**2
        raw = Q(".0681")*variance/(B-h-5)**2
        selected = raw*CONVERSION
        ratio = selected*(PRICE+t)/t
        years = JOBS*(t*PRODUCT)*(1-ratio)/YEAR
        assert ratio < Q(".428")
        print("t, b, raw bound, selected bound, credit, extra T4-years",
              t, b, *(float(x) for x in (raw, selected, ratio, years)))


def compare_seeds(s, sign):
    """The independent pilot used integer homogeneous polynomials. Use fractions here."""
    m = 2**s
    seeds = []
    for a in range(1, 9):
        value = a+Q(1, 2)-Q(sign, m)
        for j in range(1, 5):
            value *= value
            for b in (1, -1):
                numerator = (value-b).numerator
                assert numerator
                seeds.append((a, 2**j, b, numerator))
    product = prod(entry[-1] for entry in seeds)
    counts = Counter()
    for k in range(m//2+1, m, 2):
        n = m*k+sign
        counts["raw"] += 1
        hit = False
        for a, exponent, b, numerator in seeds:
            row = pow(k+a+(n+1)//2, exponent, n) == b % n
            assert row == (numerator % n == 0)
            counts["prefixes"] += 1
            if row:
                hit = True
                break
        divisible = product % n == 0
        assert not hit or divisible
        counts["hit"] += hit
        counts["divides"] += divisible
        if all(n % p for p in SIEVE):
            prime = all(n % d for d in range(3, isqrt(n)+1, 2))
            counts["survivors"] += 1
            counts["primes"] += prime
            counts["survivor hits"] += hit
            counts["survivor divides"] += divisible
            counts["prime divides"] += divisible and prime
    return counts


def adaptive(s, sign):
    """Use both true identities and unequal probes before a planted deviation."""
    m = 2**s
    symbolic = -Q(sign, m)
    targets = (m//2+1, m//2+3)
    counts = Counter()
    for k in range(m//2+1, m, 2):
        n = m*k+sign
        for target in targets:
            residue, rational = k, symbolic
            diverged = False
            for shift in (0, 1, 2):
                expected = rational*m+sign == shift
                observed = (residue*m+sign-shift) % n == 0
                assert expected == observed
                counts["identities" if expected else "misses"] += 1
                direction = 1 if observed else -1
                residue = (residue+direction) % n
                rational += direction
            # Both paths have applied the same signed translations to k.
            residue = (residue+1-target)*(n+1)//2 % n
            rational = (rational+1-target)/2
            for _ in range(3):
                residue = residue**2 % n
                rational *= rational
                assert rational
                if residue == 0:
                    assert rational.numerator % n == 0
                    diverged = True
                    break
                assert rational.numerator % n
            counts["planted"] += k == target and diverged
            counts["other"] += k != target and diverged
            assert k != target or diverged
        # Choosing a fresh target from the very input forces a deviation every time.
        assert (symbolic-k).numerator % n == 0
        counts["copied"] += 1
    return counts


def local_systems():
    """Compare separate field witnesses with projected and actual ring solutions."""
    primes = [p for p in range(3, 256, 2) if all(p % j for j in range(3, isqrt(p)+1, 2))]
    constant = prod(p for p in primes if p <= 47)
    counts = Counter()
    for s in range(4, 9):
        m = 2**s
        for sign in (1, -1):
            for k in range(m//2+1, m, 2):
                n = k*m+sign
                remaining = n
                fields = []
                for p in primes:
                    if n % p == 0:
                        fields.append(p)
                        while remaining % p == 0:
                            remaining //= p
                if remaining > 1:
                    assert remaining >= 257 and remaining < 257**2
                    fields.append(remaining)
                support = prod(fields)
                units = {z*z % n for z in range(1, n) if gcd(z, n) == 1}
                projected = {value % support for value in units}
                local = {p: {z*z % p for z in range(1, p)} for p in fields}
                for a in range(1, 9):
                    rhs = k+a
                    witnesses = all(constant % p == 0 and rhs % p in local[p] for p in fields)
                    assert witnesses == (constant % support == 0 and rhs % support in projected)
                    ring = constant % n == 0 and rhs % n in units
                    assert not ring or witnesses
                    if witnesses and not ring:
                        assert n != support and constant % n
                        counts["field only"] += 1
                    counts["systems"] += 1
                    counts["local"] += witnesses
                    counts["ring"] += ring
    assert counts["field only"] > 0
    # 143 = 9*16-1, locally different lifted branches at 11 and 13.
    assert 143 == 11*13 and 143 % 8 == 7
    assert 3**2 % 11 == -2 % 11 and 5**2 % 13 == -1 % 13
    print("Local systems", dict(counts))


def moments(s, sign):
    """Exact integer weights. Compare centered squares to progression counts and CRT."""
    m = 2**s
    inputs = [k*m+sign for k in range(m//2+1, m, 2)]
    size = len(inputs)
    powers = {19: 3, 23: 2, 29: 2, 31: 1, 43: 1}
    terms = {p**j: p.bit_length() for p, e in powers.items() for j in range(1, e+1)}
    a = prod(p**e for p, e in powers.items())
    mu = sum(Q(w, d) for d, w in terms.items())
    terms[1] = -mu
    polynomial = Counter()
    for d, w in terms.items():
        for f, z in terms.items():
            polynomial[lcm(d, f)] += w*z
    variance = sum(Q(w, d) for d, w in polynomial.items())
    diagonal = sum(Q(w*z, lcm(d, f))-Q(w*z, d*f)
                   for d, w in terms.items() for f, z in terms.items() if gcd(d, f) > 1)
    assert variance == diagonal
    total = 0
    repeated = 0
    for n in inputs:
        common = gcd(n, a)
        mass = sum(w for d, w in terms.items() if d != 1 and n % d == 0)
        assert mass == sum(w for d, w in terms.items() if d != 1 and common % d == 0)
        repeated += any(common % (p*p) == 0 for p in powers)
        if all(n % p for p in SIEVE):
            total += (mass-mu)**2
    exact = 0
    main = 0
    for degree in range(len(SIEVE)+1):
        for subset in combinations(SIEVE, degree):
            r = prod(subset)
            main += Q((-1)**degree, r)*variance*size
            for d, w in polynomial.items():
                modulus = r*d
                first = (-inputs[0]*pow(2*m, -1, modulus)) % modulus
                count = (size+modulus-1-first)//modulus
                assert abs(count*modulus-size) < modulus
                exact += (-1)**degree*w*count
        if degree % 2 == 0:
            error = (sum(abs(w) for w in terms.values()))**2
            subsets = sum(1 for j in range(degree+1) for _ in combinations(SIEVE, j))
            assert total <= exact <= main+subsets*error
    assert total == exact
    return repeated


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all equality and cost checks")
    start = process_time_ns()
    rare_events()
    prices()
    print("Price checks ms", (process_time_ns()-start)/1e6)
    local_systems()
    all_rows = Counter()
    controls = Counter()
    for interval in (range(5, 9), range(9, 13)):
        for sign in (1, -1):
            group = Counter()
            for s in interval:
                group.update(compare_seeds(s, sign))
                controls.update(adaptive(s, sign))
                controls["repeated"] += moments(s, sign)
            print(interval, sign, dict(group))
            all_rows.update(group)
    print("All rows", dict(all_rows), "controls", dict(controls))
    assert (all_rows["hit"], all_rows["divides"], all_rows["survivor hits"],
            all_rows["survivor divides"], all_rows["prime divides"]) == (5, 63, 0, 5, 0)
    assert (all_rows["raw"], all_rows["survivors"], all_rows["primes"]) == (4080, 1475, 563)
    assert controls["planted"] == 32 and controls["repeated"] > 0
    print("Checks total ms", (process_time_ns()-start)/1e6)
