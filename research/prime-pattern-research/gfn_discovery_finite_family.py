"""Rational ceilings and small finite grids for an actual prime-fraction bound."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import ceil, factorial, gcd, isqrt, prod


HEIGHT = 340_000_000
DEGREE = 4096
BITS = 84
B = 2**BITS
L2 = F(69, 100)
U2 = F(70, 100)
EPSILON = F(1, 10**14)
LOSS = F(1, 10**9)
COEFFICIENT = F(47, 100)
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def exp_bounds(x):
    terms = [F(1)]
    for i in range(1, 97):
        terms.append(terms[-1]*x/i)
    lower = sum(terms)
    return lower, lower + terms[-1]*x/(97-x)


def preliminary():
    assert exp_bounds(L2)[1] < 2 < exp_bounds(U2)[0]
    assert exp_bounds(F(236, 100))[0] > F(84, 8)
    initial = 1 + 9*U2/2
    later = F(512, 511)*(F(472, 100) + 2/(69*L2))
    assert initial + later < 9
    log_ratio = ((BITS+2)*U2 + 1 + 3*U2/2)/60
    assert 61*exp_bounds(log_ratio)[1] < 180
    assert 180*32 < exp_bounds(F(9))[0] and exp_bounds(F(18))[1] < 2**26
    assert prod(PRIMES[:6]) > 10000
    error = F(159, 2**(20000-96*159)) + F(18**159, factorial(159))
    primitive = F(HEIGHT+2, BITS)*(F(1, B) + F(1, 2**20000))
    assert (error + primitive)*2**26 < LOSS
    s = BITS*L2
    assert F(DEGREE,160)*(1/s + 7/(2*s*s)) < COEFFICIENT
    exceptional = F(3*HEIGHT+5*DEGREE, BITS*B)
    assert exceptional + F(2**21*DEGREE, B) < EPSILON
    # Lower endpoint 2^80 and upper endpoint 2^84 in the literal screen.
    factor = F(15, 16) - F(DEGREE, 160)*(1/s + 1/(16*80*L2))
    count = factor*B/(DEGREE*BITS*U2)
    assert count - F(3*HEIGHT+5*DEGREE, 80) > 2**64
    print("Relative finite loss below", LOSS, "literal split-prime checks >", 2**64)


def band(j):
    return F(2, 2*j-1) - COEFFICIENT/(j*(j-1)) - EPSILON


def recurrence(n):
    # Fixed-point lower bounds on exp(sum_j band(j) x^j).
    scale = 10**15
    weights = [0, 0] + [int(scale*j*band(j)) for j in range(2, n+1)]
    coefficients = [scale]
    for k in range(1, n+1):
        total = sum(weights[j]*coefficients[k-j] for j in range(2, k+1))
        coefficients.append(total//(scale*k))
    return F(sum(coefficients), scale)


def sharper(bands, available):
    s = BITS*L2
    assert F(DEGREE,840)*(1/s + 7/(2*s*s)) < F(9,100)
    assert F(1,3) - F(9,100) > EPSILON*2**42
    gain = sum(F(1,j*(2*j-1)) - F(9,100*j*(j-1)) - EPSILON for j in range(2,84))
    assert gain > F(29,100)
    moment = U2*(2*bands-1).bit_length()/2
    return (available-moment)/exp_bounds(1-gain)[1]


def expected_prefix():
    small = F(18*33, BITS)
    single = F(BITS+2, BITS)
    split = (1+DEGREE/(840*33*L2))*(1+51*U2)/(BITS*L2)
    assert 2**33 > 8*10**9
    assert small + single + split < 9
    return 9


def conditional_trials(p):
    # Downward log(2) and upward -log(1-p), both by positive power series.
    log_two = sum(F(2,i*3**i) for i in range(1,32,2))
    hazard = sum(p**i/i for i in range(1,5)) + p**5/(5*(1-p))
    return ceil(log_two/hazard)


def target():
    preliminary()
    assert 2**1000 > 10**301
    for s,d in ((81120,2048), (1300000,128), (83100000,2)):
        assert (2*s-1)*d*301 > 1000*99_999_999
        assert 2*s*d < HEIGHT and 2*d <= 10000
    assert 2**20*DEGREE*2**100 < 2**(20000-27)
    prefix_loss = F(18**18*factorial(18), factorial(36))
    correction = 1 + sum(max(F(0), F(1,j)-band(j)-EPSILON) for j in range(2,9))
    assert F(8,17) > COEFFICIENT
    assert correction + 2**21*EPSILON < F(1086,1000)
    multiplier = exp_bounds(F(1086,1000))[1]
    for length in (20_000, 81_118, 1_000_000, 80_000_000):
        budget = F(length//2 - 20, BITS)
        bands = int(budget) - 35
        assert 83 <= bands and int(budget) < 2**21
        denominator = (bands+1)/multiplier
        if length <= 81_118:
            lower = recurrence(bands)
            assert lower > denominator
            print("Coefficient sum lower", int(lower*10**6), "/1e6")
        cap = (1+F(1,2**40))/((1-prefix_loss)*(1-LOSS)*denominator)
        cap /= 1-F(1,2**100)
        tests = ceil(1/(2*cap))
        if length == 81_118:
            assert cap < F(1,150)
            assert 12*6*cap < F(1,2)
        print("Bits, bands, cap up in 1e-12, tests, T4-years down in 1e-6",
              length, bands, ceil(cap*10**12), tests,
              int((tests+1)*F(2611,36525)*10**6))
        improved = cap*denominator/sharper(bands, bands+1)
        outward = F(ceil(improved*10**12),10**12)
        paid = conditional_trials(outward)
        if length == 81_118:
            assert outward < F(465,100000) and (1-12*outward)**12 > F(1,2)
            print("Twelve attempts, twelvefold bias, cap in 1e-10",
                  ceil((1-(1-12*outward)**12)*10**10))
        print("Sharper cap up in 1e-12, conditional tests, T4-years down in 1e-6",
              int(outward*10**12), paid, int((paid+1)*F(2611,36525)*10**6))
        averaged = sharper(int(budget), budget-expected_prefix())
        final = cap*denominator*(1-prefix_loss)/averaged
        outward = F(ceil(final*10**12),10**12)
        paid = conditional_trials(outward)
        assert paid < 2**20
        if length == 81_118:
            assert (1-12*outward)**13 > F(1,2)
            print("Thirteen attempts, twelvefold bias, cap in 1e-10",
                  ceil((1-(1-12*outward)**13)*10**10))
        print("Averaged cap up in 1e-12, conditional tests, T4-years down in 1e-6",
              int(outward*10**12), paid, int((paid+1)*F(2611,36525)*10**6))


def polynomials():
    known = {}
    for m in range(1,49):
        f = [-1] + [0]*(m-1) + [1]
        for j, divisor in known.items():
            if m % j:
                continue
            quotient = [0]*(len(f)-len(divisor)+1)
            for i in reversed(range(len(quotient))):
                x = f[i+len(divisor)-1]
                quotient[i] = x
                for k, coeff in enumerate(divisor):
                    f[i+k] -= x*coeff
            assert not any(f)
            f = quotient
        known[m] = f
    return {m:tuple(reversed(f)) for m,f in known.items()}


def homogeneous(coeffs, x, y):
    out = coeffs[0]
    power = 1
    for a in coeffs[1:]:
        power *= y
        out = x*out + a*power
    return out


def root(x, y, q, m):
    if y % q == 0:
        return x % q == 0
    if x % q == 0:
        return False
    while m % q == 0:
        m //= q
    a = x*pow(y,-1,q) % q
    return next(j for j in range(1,q) if pow(a,j,q)==1) == m


def products(items):
    for k in range(len(items)+1):
        yield from combinations(items,k)


def denominator(roots, z, stats):
    weights = {1:F(1)}
    for q, r in roots.items():
        for value, mass in tuple(weights.items()):
            if value*q <= z:
                weights[value*q] = mass*F(r,q-r)
    direct = F(0)
    for k in range(1,z+1):
        if any(k % (q*q) == 0 for q in roots):
            continue
        direct += prod(F(r,q-r) for q,r in roots.items() if not k%q)
    assert direct == sum(weights.values())
    late = [F(r,q) for q,r in roots.items() if q>11]
    for k in (1,2,3):
        lower = max(F(0),sum(late)-(k-1)*max(late))**k/factorial(k)
        assert sum(prod(row) for row in combinations(late,k)) >= lower
        stats["symmetric"] += 1
    return direct


def panel(coeffs, m, u, v, stats):
    x0,y0 = u
    a,c = v
    det = x0*c - y0*a
    assert det != 0
    d = len(coeffs)-1
    roots = {}
    for q in PRIMES:
        local = [t for t in range(q) if root(x0+a*t,y0+c*t,q,m)]
        exact = [t for t in range(q) if homogeneous(coeffs,x0+a*t,y0+c*t)%q==0]
        assert local == exact
        r = len(local)
        roots[q] = r
        if det % q:
            if m % q:
                assert r == d*int((q-1)%m==0)-int(root(a,c,q,m))
            else:
                assert 2*r <= q
        else:
            assert r in (0,1,q)
        stats["local"] += 1
    length = 4096 if m<=5 else 257
    points = [(x0+a*t,y0+c*t) for t in range(length)]
    values = [homogeneous(coeffs,x,y) for x,y in points]
    if m & (m-1) == 0:
        assert max(Counter(values).values()) <= 2
    early = PRIMES[:5]
    masks = {q:sum(1<<t for t,n in enumerate(values) if n%q==0) for q in early}
    inclusion = 0
    for selected in products(early):
        mask = (1<<length)-1
        for q in selected:
            mask &= masks[q]
        hits = mask.bit_count()
        term = prod(roots[q] for q in selected)
        modulus = prod(selected)
        assert abs(hits*modulus - length*term) <= term*modulus
        inclusion += (-1)**len(selected)*hits
        stats["crt"] += 1
    assert inclusion == sum(gcd(n,prod(early))==1 for n in values)
    if gcd(*u,*v) == 1:
        lost = sum(gcd(n,prod(early))==1 and gcd(x,y)>1
                   for n,(x,y) in zip(values,points))
        bad = [q for q in PRIMES if q>11 and det%q==0]
        assert lost <= sum(ceil(F(length,q)) for q in bad)
    valid = sum(gcd(n,prod(PRIMES))==1 for n in values)
    if any(r==q for q,r in roots.items()):
        assert not valid
        stats["fixed"] += 1
    else:
        assert valid * denominator(roots,37,stats) <= length+37**2
        stats["large_sieve"] += 1
    for n in values:
        if 37<n<=100000:
            prime = all(n % i for i in range(2,isqrt(n)+1))
            if prime:
                assert gcd(n,prod(PRIMES))==1
            stats["trial"] += 1
            stats["prime"] += prime


def miniatures():
    known = polynomials()
    lines = (((2,1),(1,0)), ((1,0),(0,2)), ((0,1),(3,1)), ((4,-3),(2,5)),
             ((1,1),(1,6)), ((2,1),(1,-2)), ((5,0),(0,5)), ((1,0),(1,13)))
    for indices in (range(3,25),range(25,49)):
        stats = Counter()
        for m in indices:
            assert len(known[m])-1 == sum(gcd(j,m)==1 for j in range(1,m))
            for u,v in lines:
                panel(known[m],m,u,v,stats)
        print("Indices",indices.start,indices.stop-1,dict(stats))
    survivors = [t*t+1 for t in range(4,7) if gcd(t*t+1,prod(PRIMES[:5]))==1]
    assert survivors == [17,37]
    print("Short interval survivors",survivors)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the arithmetic checks")
    miniatures()
    target()
