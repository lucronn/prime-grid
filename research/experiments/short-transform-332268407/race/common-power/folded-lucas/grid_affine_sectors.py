"""Uniform upper bound on prime norms in one residue pair and one angular sector."""
from fractions import Fraction
from math import factorial, gcd, isqrt, lcm, prod

from flint import arb, ctx, fmpz

from grid_affine_depth import BITS, FACTORS, LEAVES, N, TWO, W
from grid_affine_point_rate import CUTOFF, K_BITS, WHEEL_BITS, wheel_products
from grid_strip_holdout import small_primes


LEVEL_BITS = 54_147_000
ANGLE_BITS = 1_000_000


def prize_bounds():
    # Relative to sector area divided by the area of one base tile.
    log_z = LEVEL_BITS*TWO.log()
    tile_bits = 2 + LEAVES*BITS + (W//2).bit_length()
    span = N//2-tile_bits
    assert span == 55_147_516 and N % 2 == 0
    ratio = TWO**(LEVEL_BITS-span)
    error = 512*TWO**ANGLE_BITS*(1+2*log_z)**8*(ratio**2+2*ratio)
    assert error < TWO**-296
    print("Selberg relative error, log2", error.log()/TWO.log())

    # Recover the point survival fraction and the Gaussian harmonic factor.
    assert CUTOFF == 75_800_000 and W == 9_699_690
    f_all, c_screen = wheel_products()
    c_w = arb(W)/prod(p-1 for p in FACTORS)
    odd = [p for p in FACTORS if p > 2]
    f_w = arb(prod(p-(2-p % 4) for p in odd))/prod(odd)
    # Bernoulli bounds C(q)/F_q by 1/(1-2*LEAVES/2^511).
    assert 2*LEAVES*(1+TWO**-492) < TWO**(BITS-1-492)
    survival = f_all/(f_w*c_screen)
    assert survival > arb(1)/6 and 2*c_screen.log() < arb("3.42")
    assert arb("3.42")**60/factorial(60) < TWO**-165
    assert 512*TWO**(ANGLE_BITS-span+60*CUTOFF.bit_length())*arb("3.42").exp() < TWO**-1000
    screened = survival-TWO**-164

    # Every extra common divisor has a prime factor exceeding the wheel.
    cutoff = 20_000_000
    assert 512*TWO**(ANGLE_BITS-span+cutoff) < TWO**-1000
    assert 9*cutoff > N//2+1
    large = 48*TWO**ANGLE_BITS*(2*TWO**-cutoff+TWO**-span)
    assert large < TWO**-1000
    primitive = screened-1/(2*arb(CUTOFF-1))-TWO**-990
    assert primitive > 0

    inverse = 4*c_w*(1+TWO**-492)/(arb.pi()*f_w*(log_z-4))
    upper = (inverse+error)/primitive
    assert TWO**(WHEEL_BITS-K_BITS)*c_screen < TWO**-1000
    baseline = c_w*c_screen*(1-TWO**-26)/(N*TWO.log()*(1+TWO**-1000))
    assert upper < arb("8.611e-7") and upper/baseline < arb("6.13505")
    print("Screen density, prime upper, screened label lower, gain upper",
          *(v.str(15) for v in (survival, upper, baseline, upper/baseline)))


def generators(primes):
    """Expand a norm divisor into signed principal Gaussian ideals."""
    terms = [(1, 0, 1)]
    for p in primes:
        factors = [(p, 0, 1)]
        if p % 4 == 1:
            a = next(i for i in range(1, isqrt(p)+1) if isqrt(p-i*i)**2 == p-i*i)
            b = isqrt(p-a*a)
            factors = [(a, b, 1), (a, -b, 1), (p, 0, -1)]
        terms = [(x*a-y*b, x*b+y*a, sign*s)
                 for x, y, sign in terms for a, b, s in factors]
    return terms


def control(x0, y0, above):
    """Count one small sector independently by ideals and by direct divisibility."""
    tile = 12
    level = 65
    k = (2**20+23)//24
    lo, hi = 13+24*k, 13+48*k
    assert x0 % 2 and y0 % 4 == 2 and (x0*x0+y0*y0) % 3 == 1

    def norms(a, b):
        # Invert a+ib modulo the tile to get the residue of its multiplier.
        m = a*a+b*b
        inv = pow(m, -1, tile)
        limit = isqrt((hi-1)//m)
        start_u = ((a*x0+b*y0)*inv+limit) % tile-limit
        start_v = ((a*y0-b*x0)*inv+limit) % tile-limit
        for u in range(start_u, limit+1, tile):
            for v in range(start_v, limit+1, tile):
                x, y = a*u-b*v, a*v+b*u
                n = m*(u*u+v*v)
                if x > 0 and y > 0 and (y > x) == above and lo <= n < hi:
                    yield n

    primes = [p for p in small_primes(level) if tile % p]
    h = {p: Fraction(2*p-1 if p % 4 == 1 else 1, p*p) for p in primes}
    factors = {1: ()}
    for p in primes:
        factors.update({d*p: ps+(p,) for d, ps in factors.items() if d*p <= level})
    g = {d: prod(h[p]/(1-h[p]) for p in ps) for d, ps in factors.items()}
    total = sum(g.values())
    weights = {}
    for d, ps in factors.items():
        partial = sum(g[j] for j in g if j*d <= level and gcd(j, d) == 1)
        weights[d] = (-1)**len(ps)*partial/total/prod(1-h[p] for p in ps)
    assert weights[1] == 1 and all(abs(v) <= 1 for v in weights.values())
    harmonic = sum(Fraction(1, x*x+y*y) for x in range(1, isqrt(level)+1)
                   for y in range(isqrt(level-x*x)+1))
    assert harmonic <= total*Fraction(9, 4)  # omitted rational primes 2 and 3

    limit = isqrt(hi-1)
    direct = [x*x+y*y for x in range(x0, limit+1, tile) for y in range(y0, limit+1, tile)
              if (y > x) == above and lo <= x*x+y*y < hi]
    coefficients = {}
    for d, a in weights.items():
        for e, b in weights.items():
            key = lcm(d, e)
            coefficients[key] = coefficients.get(key, 0)+a*b
    main = actual = 0
    for d, coefficient in coefficients.items():
        ps = [p for p in primes if d % p == 0]
        count = sum(sign for a, b, sign in generators(ps) for _ in norms(a, b))
        assert count == sum(n % d == 0 for n in direct)
        actual += coefficient*count
        main += coefficient*prod(h[p] for p in ps)
    wheel = prod(primes)
    survivors = sum(gcd(n, wheel) == 1 for n in direct)
    prime_count = sum(int(fmpz(n).is_prime()) for n in direct)
    assert main*total == 1 and prime_count <= survivors <= actual
    print("Residue, above diagonal, lcms, points, survivors, primes, Selberg square",
          (x0, y0), above, len(coefficients), len(direct), survivors, prime_count, actual)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 160
    control(1, 6, False)
    control(3, 2, True)
    prize_bounds()
