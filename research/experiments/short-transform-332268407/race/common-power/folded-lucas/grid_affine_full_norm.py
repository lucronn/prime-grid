"""Finite sieve bounds and reduced controls for a 128-coefficient norm sampler."""
from itertools import product
from math import factorial, gcd
from random import Random

from flint import arb, ctx, fmpz, fmpz_mat, fmpz_poly

from grid_affine_distinct import N, TWO, split_moments, split_sieve


DEGREE = 128
WIDTH = N // DEGREE
BOX_BITS = WIDTH - 18
LEVEL = 166_070_000
MAX_BITS = 3_760_000
ROUNDING = TWO**-350


def global_bounds():
    """Check the geometric error, sieve remainders and two Euler product bounds."""
    assert N == 128*WIDTH+42
    assert 6*129+4 < 1024
    assert 322**128 > 1 << 1066
    assert 324**128 < 3 << 1066
    assert N*TWO.log() > 100_000_000*arb(10).log()
    assert (N+2)*TWO.log() < 100_000_001*arb(10).log()
    assert 3*LEVEL > N+2
    assert 128*127*(WIDTH+2) < 1 << 36
    assert TWO**28*128*(TWO**-256 + TWO**(-BOX_BITS)) < TWO**-220

    # Twice a covering-radius bound divided by the side of the box.
    relative = 2*arb(128)**arb("1.5")*TWO**(arb(2*LEVEL)/128-BOX_BITS)
    assert 256*relative < ROUNDING
    assert 66*max(MAX_BITS, 64*256) < 2*LEVEL
    assert 66*(64*256) < LEVEL
    assert 14**66/arb(factorial(66)) < TWO**-56
    assert TWO**101/factorial(101) < TWO**-430
    assert arb(64).exp()*TWO**-256 < TWO**-160
    assert arb(54).exp()*ROUNDING < TWO**-270

    # Above odd p the residue degree is ord_256(p). Only three classes
    # have residue degree two. The others of degree >1 have degree >=4.
    assert [a for a in range(3, 256, 2) if a*a % 256 == 1] == [127, 129, 255]
    nonsplit = sum(64*(arb(1)/p**2+arb(1)/(256*p)) for p in (127, 129, 255))
    nonsplit += arb(32)/(3*4**3)
    assert nonsplit < arb("0.2")
    assert (arb(-14)*25/24).exp() > TWO**-22
    assert (arb(-2)*25/24).exp() > arb(1)/9
    assert TWO**-56 + arb(14).exp()*ROUNDING < TWO**(-22-32)

    flags = split_sieve()
    harmonic, moment, integral = split_moments(flags, 28)
    assert harmonic > arb("0.16415") and moment > arb("3.45634")
    assert integral > arb("0.23491")
    low = 33*TWO.log()
    error = arb(128)/840*(1/low+2/low**2)
    first = arb("1.27")+arb("0.406")
    assert first+nonsplit < 2
    assert first+nonsplit+(arb(MAX_BITS)/33).log()+error < 14
    assert first+nonsplit+(arb(LEVEL)/33).log()+error < 18
    mean_extra = arb("1.27")*22*TWO.log()+arb("0.406")*low-low
    assert mean_extra+arb(128)/840*((arb(MAX_BITS)/33).log()+2/low) < 8


def upper_chance(bits):
    """Upper prime probability per surviving cyclic coefficient vector."""
    trial = bits*TWO.log()
    lower = max(bits, 33)*TWO.log()
    if bits == 28:
        inverse_survival = 9
        charged = 100*bits
        retained = 1-TWO**-430
        moment = arb("3.45634")
        extra = arb("0.23491")+arb("0.16415")*lower
    else:
        assert 76 <= bits <= MAX_BITS
        inverse_survival = 1 << 22
        charged = 6*bits
        mu = 1+8/trial
        retained = 1-(6-mu-6*(6/mu).log()).exp()
        moment = extra = arb(0)
    upper = (LEVEL-1024-charged)*TWO.log()
    assert upper > 2*lower
    gap = lower-moment+arb(128)/840*((upper/lower).log()+2/lower)
    if bits == 28:
        assert gap > arb("20.2")
    constant = gap+128**2*(trial*TWO**(-2*bits)+(trial+1)*TWO**(-bits-8))
    error = arb(128)/840*(1/lower+2/lower**2)
    area = lower*(1+2*TWO.log()-error)+extra
    large = 2*area*(upper+constant)/(2*lower+constant)**2
    prime = 1/(large*retained*(1-TWO**-160))+TWO**(-270+22)
    bad = TWO**-220+8128*(TWO**(-2*bits)+TWO**(-bits-8))*(1+ROUNDING)
    kept = 1-TWO**-32-inverse_survival*bad
    assert kept > arb("0.999998")
    return (1+TWO**-100)*prime/kept


def table():
    print("b, reciprocal lower, 14 and 731 draws upper, necessary draws for 50%")
    for bits in (28, 76, 256, 4096, 14600, 1_000_000, MAX_BITS):
        chance = upper_chance(bits)
        miss = 1-chance
        necessary = int((-TWO.log()/miss.log()).ceil().unique_fmpz())
        assert miss**(necessary-1) > arb("0.5") > miss**necessary
        print(bits, (1/chance).str(14), (1-miss**14).str(13),
              (1-miss**731).str(13), necessary)
    assert 1-(1-upper_chance(MAX_BITS))**14 < arb("0.49997")
    mean = 2+18*(1+TWO**-32)/arb("0.999998")
    assert mean < 21
    assert arb("0.999998")/9 > arb(1)/16
    print("Lower bound on log2 distinct qualified labels at b=28",
          DEGREE*BOX_BITS-4-7*20)


def coefficients(draw, width):
    """Use the prize-size construction at any reduced box width."""
    side = 1 << (width-18)
    center = 323 << (width-8)
    values = [6*h for h in draw]
    values[0] += center+(1-center) % 6
    values[1] += 6*side+4
    return values


def norm_cofactor(poly, degree):
    """Take successive relative norms. Return the norm and the conjugate cofactor."""
    if degree == 1:
        return int(poly[0]), fmpz_poly([1])
    modulus = fmpz_poly([1]+[0]*(degree-1)+[1])
    conjugate = fmpz_poly([(-1)**i*poly[i] for i in range(degree)])
    combined = (poly*conjugate) % modulus
    assert all(combined[i] == 0 for i in range(1, degree, 2))
    child = fmpz_poly([combined[i] for i in range(0, degree, 2)])
    n, sub = norm_cofactor(child, degree//2)
    embedded = fmpz_poly([sub[i//2] if i % 2 == 0 else 0 for i in range(degree)])
    return n, (conjugate*embedded) % modulus


def check(values, smith):
    degree = len(values)
    poly = fmpz_poly(values)
    modulus = fmpz_poly([1]+[0]*(degree-1)+[1])
    n, beta = norm_cofactor(poly, degree)
    assert n == poly.resultant(modulus)
    assert (poly*beta) % modulus == n
    cyclic = gcd(n, int(beta[0])) == 1
    if smith:
        columns = [(poly*fmpz_poly([0]*i+[1])) % modulus for i in range(degree)]
        matrix = fmpz_mat([[column[i] for column in columns] for i in range(degree)])
        assert cyclic == (matrix.snf()[degree-1, degree-1] == n)
    if not cyclic:
        return n, None
    root = -int(beta[degree-1])*pow(int(beta[0]), -1, n) % n
    assert pow(root, degree, n) == n-1
    value = 0
    for coefficient in reversed(values):
        value = (value*root+coefficient) % n
    assert value == 0
    return n, root


def reduced(degree, width):
    pairs = set()
    primes = set()
    labels = set()
    rejected = 0
    for draw in product(range(1 << (width-18)), repeat=degree):
        n, root = check(coefficients(draw, width), smith=True)
        assert n % 12 == 5
        prime = fmpz(n).is_prime()
        if root is None:
            assert not prime
            rejected += 1
            continue
        assert (n, root) not in pairs
        pairs.add((n, root))
        labels.add(n)
        if prime:
            assert n not in primes
            primes.add(n)
    print("Degree, all inputs, cyclic pairs, distinct labels, proven primes",
          degree, rejected+len(pairs), len(pairs), len(labels), len(primes))


def full_degree():
    rng = Random(2310)
    passed = 0
    for _ in range(32):
        draw = [rng.randrange(8) for _ in range(128)]
        n, root = check(coefficients(draw, 21), smith=False)
        assert n % 12 == 5 and 2**2730 < n < 3*2**2730
        passed += root is not None
    print("Degree 128 cyclic pairs among 32 reduced inputs", passed)
    assert check([2, 1]+[0]*126, smith=False)[1] is not None
    assert check([2, 0, 1]+[0]*125, smith=False)[1] is None


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    global_bounds()
    table()
    reduced(4, 21)
    reduced(8, 19)
    full_degree()
