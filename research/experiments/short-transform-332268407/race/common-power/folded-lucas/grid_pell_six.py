"""A negative Pell family with a six-residue screen and an exact base-five test."""
from hashlib import sha256
from math import ceil, expm1, factorial, isqrt, log, log1p
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly, nmod_poly

from grid_companion_powers import viewer_sieve
from grid_parallel_sqjointgoldsanity import primes_through
from mersenne_grid_selection import LAST

S = 55_365_436
FIRST = 1_000_000_001
WIDTH = 1 << 25
LIMIT = 1 << 20
SEXTIC = [1, 0, -44, 0, 0, 0, 21296]


def value(b):
    return 1-44*b*b+21296*b**6


def identities():
    b = fmpz_poly([0, 1])
    z = 44*b*b
    x = 2*b*(22*b*b+1)*(z-1)
    assert value(b) == fmpz_poly(SEXTIC)
    assert value(b).factor()[1] == [(value(b), 1)]
    assert (1+z)**2*value(b) == 1+11*x*x
    assert value(b) == (z-1)**2+11*(44*b**3-2*b)**2
    assert fmpz_poly([2, 0, -2, 1]).discriminant() == -44
    assert value(1) % 5 == 3 and S % 4 == 0
    largest = FIRST+10*(WIDTH-1)
    assert 12*(11*largest**2)**6 < 1 << 512
    assert 2*S+2 > 512
    for u in [FIRST, largest]:
        t = (6*S*arb(2).log()+arb(21296*u**6).log())/arb(10).log()
        # The subtracted term is less than one part in 2^100 of the leading term.
        assert t-arb(2)**-99 > 100_000_000 and t < 100_000_001
        print("log10 of leading term", u, t)


def prime_pixels(limit=LIMIT):
    raw = viewer_sieve(LAST, f"""
        const row=primeProgression({limit}-1,{limit//2},2);
        process.stdout.write(row.reverse());
    """)
    primes = [2]+[2*i+1 for i, v in enumerate(raw) if v]
    assert primes == primes_through(limit)
    return primes


def forms(limit=LIMIT):
    # The square root of -11 is x/y mod p at every represented prime.
    points = {}
    for y in range(1, isqrt(limit//11)+1):
        for x in range(1+y%2, isqrt(limit-11*y*y)+1, 2):
            points[x*x+11*y*y] = (x, y)
    return points


def six_roots(p, point):
    x, y = point
    delta = x*pow(y, -1, p) % p
    scale = delta*pow(22, -1, p) % p
    roots = nmod_poly([2, 0, -2, 1], p).roots()
    assert len(roots) == 3
    positive = [scale*int(w)*(1-int(w)) % p for w, _ in roots]
    return tuple(sorted(positive+[p-r for r in positive]))


def scan(primes, points, s, first, width, cutoff):
    flags = bytearray(b"\1")*width
    for p in primes:
        if p > cutoff:
            break
        if p not in points:
            continue
        inverse = pow(10*pow(2, s, p), -1, p)
        offset = -first*pow(10, -1, p)
        for root in six_roots(p, points[p]):
            start = (inverse*root+offset) % p
            flags[start::p] = bytes(1+(width-1-start)//p)
    return flags


def independent(primes, points, expected):
    """Run all sextics directly, including every prime skipped by the form."""
    flags = bytearray(b"\1")*WIDTH
    count = 0
    for p in primes:
        roots = sorted(int(a) for a, _ in nmod_poly(SEXTIC, p).roots())
        if not roots:
            assert p not in points
            continue
        assert tuple(roots) == six_roots(p, points[p])
        assert len(set(roots)) == 6
        count += 1
        inv_step = pow(10, -1, p)
        shift = pow(2, -S, p)
        for root in roots:
            i = ((shift*root-FIRST)*inv_step) % p
            assert value(pow(2, S, p)*(FIRST+10*i) % p) % p == 0
            flags[i::p] = bytes(1+(WIDTH-1-i)//p)
    assert flags == expected
    print("all primes, represented primes, strike classes", len(primes), count, 6*count)


def regulator():
    # Exclude a smaller unit whose positive power is the real root rho.
    for a in range(-3, 4):
        for b in range(-3, 4):
            f = fmpz_poly([-1, b, a, 1])
            disc = int(f.discriminant())
            if disc >= 0 or disc % 44 or isqrt(-disc//44)**2 != -disc//44:
                continue
            assert f(1)*(343+245*a+175*b-125) > 0
    def cubic(x):
        return x**3-x**2-x-1
    center = arb("1.839286755214161132551852564653287")
    radius = arb("1e-32")
    assert cubic(center-radius) < 0 < cubic(center+radius)
    return arb(center, radius).log()


def splitting(p, points):
    """Residue degree and number of prime ideals in the splitting field."""
    if p == 2:
        return 2, 1
    if p == 11:
        return 1, 3
    if p in points:
        return 1, 6
    if p % 11 in (1, 3, 4, 5, 9):
        return 3, 2
    return 2, 3


def local_factors(primes, points):
    """Compute the singular series using the splitting field's zeta residue."""
    arch = arb.pi()/arb(11).sqrt()
    residue = arch**3*regulator()**2
    correction = 1/residue
    finite = arb(1)
    survival = arb(1)
    for p in primes:
        inv = 1/arb(p)
        degree, multiplicity = splitting(p, points)
        local = (1-inv**degree)**multiplicity
        factor = 1-6*inv if p in points else arb(1)
        correction *= factor/local
        finite *= factor/(1-inv)
        survival *= factor
    tail = 16*2*arb("1.25506")/(LIMIT*arb(LIMIT).log())
    lower = correction*(-tail).exp()
    upper = correction*tail.exp()
    print("finite product, fraction", finite, survival)
    print("limiting multiplier bounds", lower, upper)
    print("remaining ratio bounds", lower/finite, upper/finite)
    assert lower/finite > arb("1.000260") and upper/finite < arb("1.000267")
    partial_zeta = correction*residue/survival
    assert partial_zeta < arb("7.8")
    return float(correction), float(survival), residue


def ideal_sum(primes, points, residue):
    cutoff = 1 << 16
    ideals = [0]*(cutoff+1)
    ideals[1] = 1
    for p in primes:
        if p > cutoff:
            break
        degree, multiplicity = splitting(p, points)
        power = p**degree
        for _ in range(multiplicity):
            for i in range(1, cutoff//power+1):
                ideals[i*power] += ideals[i]
    for bits in range(1, 17):
        limit = 1 << bits
        weighted = sum(arb(a)*(limit-n)**7/n for n, a in enumerate(ideals[:limit]) if a)
        smooth = weighted/limit**7
        assert smooth < residue*(bits-1)*arb(2).log()+1
    error_scale = factorial(7)*729*21296/(2*arb.pi())**6
    bound = abs(smooth-residue*arb(cutoff).log())+2*error_scale/2**24
    print("S(65536), bound on deviation above 65536", smooth, bound)
    assert bound < 1
    return error_scale


def deep_sieve(primes, points, residue):
    """Uniform wide interval, including free sieving through 2^128."""
    extra = 7_700_000
    size_bits = extra+25
    # 10^9 times 2^extra plus one, with the same step 10.
    assert (S-extra) % 4 == 0
    assert FIRST-1 == 10**9 and FIRST+10*WIDTH < 2**31
    lower = (6*S*arb(2).log()+arb(21295*(FIRST-1)**6).log())/arb(10).log()
    upper = (6*S*arb(2).log()+arb(21296*(FIRST+10*WIDTH)**6).log())/arb(10).log()
    assert lower > 100_000_000 and upper < 100_000_001
    assert 4+6*(4+2*(extra+31)) < 2*(S-extra)+2
    error_scale = ideal_sum(primes, points, residue)
    log_b = 128*arb(2).log()
    error = error_scale/2**33
    mean = (150*arb(2).log()+1)*(residue+2*error)/(residue-2*error)
    mean += 24*log_b/(1 << 64)
    assert mean < 106
    deep_product = arb(1).exp()*(106*residue+1)
    for j in range(1, 8):
        deep_product *= 1+1/arb(106*j)
    print("deep log moment and Euler product upper bounds", mean, deep_product)
    assert deep_product < 97
    assert arb(97).log() < 5
    assert 5**512*2**1000 < factorial(512)
    assert 10+511*131 < size_bits-1000
    z_bits = 3_780_000
    large_bits = z_bits+128*511
    assert 2*large_bits+10*large_bits.bit_length() < size_bits-1000
    harmonic = residue*z_bits*arb(2).log()-1
    assert harmonic > 826_895
    for bits, cap in [(20, arb("7.8")), (128, arb(97))]:
        missed = (arb(3)/(1 << bits)).exp()
        rate = cap*missed/harmonic*(1+arb(2)**-500)
        print("screen bits, fraction cap, tests for half lower", bits, rate,
              (arb(2).log()/(-(1-rate).log())).ceil())
        assert rate < (arb("0.00000944") if bits == 20 else arb("0.000118"))


def controls(primes, points):
    # Two windows with different shifts. Compare the candidates with direct
    # primes and with the same sieve-depth density for ordinary integers.
    cutoff = 4096
    width = 1 << 15
    inv_survival = 1.
    for p in primes:
        if p > cutoff:
            break
        inv_survival *= p/(p-1)
    for s in (0, 4):
        first = 100_001
        flags = scan(primes, points, s, first, width, cutoff)
        primes_found = 0
        expected = 0.
        for i in range(width):
            m = value((first+10*i) << s)
            prime = bool(fmpz(m).is_prime())
            assert not prime or flags[i]
            primes_found += prime
            if flags[i]:
                expected += inv_survival/log(m)
        print("scaled s, total, selected, primes, local expectation",
              s, width, flags.count(1), primes_found, expected)
    for s in (80, 100):
        labels = []
        for i in range(256):
            u = 1+10*i
            assert 12*(11*u*u)**6 < 1 << (2*s+2)
            labels.append(fmpz(value(u << s)))
        start = process_time()
        via_euler = [pow(fmpz(5), (n-1)//2, n) == n-1 for n in labels]
        elapsed = process_time()-start
        start = process_time()
        direct = [bool(n.is_prime()) for n in labels]
        assert via_euler == direct
        print("Euler s, count, primes, Euler ms, FLINT ms",
              s, len(labels), sum(direct), elapsed*1000, (process_time()-start)*1000)


def main():
    ctx.prec = 150
    identities()
    primes = prime_pixels()
    start = process_time()
    points = forms()
    flags = scan(primes, points, S, FIRST, WIDTH, LIMIT)
    elapsed = process_time()-start
    count = flags.count(1)
    assert sha256(flags).hexdigest() == "663022c51ee0e1737164cce8473760364227e404059d6693a6770b729390f4f2"
    print("sieve CPU seconds, unresolved, removed, mask SHA-256",
          elapsed, count, WIDTH-count, sha256(flags).hexdigest())
    independent(primes, points, flags)
    constant, fraction, residue = local_factors(primes, points)
    deep_sieve(primes, points, residue)
    probability = constant/fraction/(100_000_001*log(10))
    trials = ceil(log(.5)/log1p(-probability))
    print("model odds denominator, batch probability, tests, sec per test",
          1/probability, -expm1(count*log1p(-probability)), trials, 365*86400/trials)
    controls(primes, points)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
