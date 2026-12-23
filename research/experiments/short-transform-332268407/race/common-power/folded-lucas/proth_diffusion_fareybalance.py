"""Prime divisor cutoff, split-prime comparison and optimal count-moment losses."""

from fractions import Fraction
from math import comb, gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_fareypool import FIRST, SIZE, U


M = 2*U+64
PENDING = 16_670_209
SCALE = 1 << 60
GRID = 1 << 15
PLANS = (
    (U-33, 1, 4),
    (163_000_000, 1, 4),
    (152_000_000, 1, 1),
    ((M+2)//3, 8, 4),
    (88_000_000, 12, 4),
    (58_000_000, 12, 2),
    (34_000_000, 12, 1),
)
RATIOS = (Fraction(41, 20), Fraction(5, 2), Fraction(3), Fraction(15, 4),
          Fraction(23, 4), Fraction(39, 4))


def ball(x):
    return arb(x.numerator)/x.denominator


def charge(r):
    return Fraction(2*(2*r-1), 3*(3*r-2)*(3*r-1))


def minorant(h):
    return max(Fraction(h*(5-h), 6), Fraction(h*(7-h), 12))


def moments():
    checked = 0
    for r in range(1, 13):
        beta = charge(r)
        for h in range(1, 8):
            for f in range(8*r+1):
                success = 1-Fraction(comb(f, r), comb(f+h, r)) if f >= r else Fraction(1)
                assert success >= minorant(h)-beta*f
                checked += 1
        # Sharp example at the false-positive budget.
        f = 3*r-2
        loss = Fraction(comb(f, r), comb(f+2, r))
        assert loss == f*beta
        rho = Fraction(7, 80)/loss
        assert rho <= Fraction(21, 80)
        assert Fraction(47, 80)-rho*loss == Fraction(1, 2)
        assert rho*f/Fraction(3, 2) == Fraction(7, 120)/beta
        assert Fraction(2*21+3*26, 80) == Fraction(3, 2)
        assert Fraction(2*21+6*26, 80) == Fraction(11, 10)*Fraction(3, 2)**2
    print("Hypergeometric checks, sharp examples", checked, 12)


def buchstab():
    """B(x)=x*omega(x)-1 at the grid 1+j/GRID. Exact outward integer rounding."""
    low = [0]*(GRID+1)
    high = [0]*(GRID+1)
    for i in range(1, 8*GRID+1):
        low.append(low[-1]+(SCALE+low[i-1])//(GRID+i))
        den = GRID+i-1
        high.append(high[-1]+(SCALE+high[i]+den-1)//den)
    assert len(low) == len(high) == 9*GRID+1
    for j in range(GRID+1, 2*GRID+1, 128):
        exact = (arb(j)/GRID).log()*SCALE
        assert low[j] < exact < high[j]

    def bounds(x):
        if x <= 3:
            exact = ball(x-1).log()
            return exact, exact
        z = (x-1)*GRID
        return arb(low[z.__floor__()])/SCALE, arb(high[z.__ceil__()])/SCALE

    return bounds


def abel(K):
    a = K*arb(2).log()
    eps = arb(7)/(10*a)
    delta = 2*eps/a+arb(4)/(2**60-1)
    return eps, delta


def central():
    """Uniform-label average of the continuous ratio, enclosing each block by endpoints."""
    K = U-33
    low = high = arb(0)
    blocks = 4096
    width = SIZE//blocks
    for j in range(blocks):
        for index, extra in ((j*width, 0), (j*width+width-1, 1)):
            s = FIRST+6*index
            bits = 2*U+1+arb(29*s*s+extra).log()/arb(2).log()
            area = ((bits-K)/K).log()
            if extra:
                high += area
            else:
                low += area
    eps, delta = abel(K)
    area = (arb(M-K)/K).log()
    print("Central split sum and uniform-label continuous mean",
          ((1-eps)*area-delta).str(14), ((1+eps)*area+delta).str(14),
          (low/blocks).str(14), (high/blocks).str(14))


def estimates(bounds):
    assert M == 332_192_870 and 29*(FIRST+6*(SIZE-1))**2 < 2**63
    assert sum(fmpz(-58).jacobi(i) == 1 for i in range(1, 232, 2)) == 56
    eps, delta = abel(M//10)
    assert (1+eps)**9 < arb("1.000001")
    assert (1+eps)*arb(10).log()+delta < 3
    assert 10*arb(3).exp()*delta < arb("1e-12")
    for K, r, inflation in PLANS:
        lower, upper = bounds(Fraction(M, K))
        if 3*K >= M:
            eps, delta = abel(K)
            divisor_bound = (1+eps)*upper+delta
            squares = arb(0)
        else:
            divisor_bound = arb("1.000001")*upper+arb("1e-12")
            squares = arb(2)**-100
        beta = ball(charge(r))
        price = beta*inflation*divisor_bound
        assert price < arb(7)/120
        safety = (arb(7)/120-beta*squares)/(beta*divisor_bound)
        floor = arb(47)/80-arb(3)/2*price-beta*squares
        assert floor > arb(1)/2
        budget = 365*86400-1000-(r+1)*2_300_000
        print("K, r, multiplier, B interval, split upper, max inflation, floor, s/label",
              K, r, inflation, *(v.str(12) for v in (lower, upper, divisor_bound, safety, floor)),
              round(budget/PENDING, 6))
        if K == U-33:
            print("Maximum expected central false hits", (divisor_bound*inflation*11/5).str(14))


def controls(bounds):
    """Complete small factorizations and a separate primorial test at the widest cut."""
    cache = {}
    for first_u in (12, 20):
        prime = screened = checks = 0
        false = [0]*len(RATIOS)
        repeated = [0]*len(RATIOS)
        for u in range(first_u, first_u+8):
            for i in range(1024, 1536):
                n = 1+58*((FIRST+6*i) << u)**2
                factors = [(int(p), e) for p, e in fmpz(n).factor()]
                assert prod(p**e for p, e in factors) == n
                assert all(fmpz(p).is_prime() for p, _ in factors)
                p = min(q for q, _ in factors)
                omega = sum(e for _, e in factors)
                has_square = omega > len(factors)
                prime += omega == 1
                screened += p > 32
                assert n > 32**10
                for j, x in enumerate(RATIOS):
                    pass_cut = p**x.numerator > n**x.denominator
                    if pass_cut:
                        assert omega < x
                        false[j] += omega > 1
                        repeated[j] += has_square
                    if x == RATIOS[-1]:
                        root = int(fmpz(n**x.denominator).root(x.numerator))
                        if root not in cache:
                            cache[root] = int(fmpz.primorial_ui(root))
                        assert pass_cut == (gcd(n, cache[root]) == 1)
                        checks += 1
        print("Exponent start, labels, >32, primes, gcd checks", first_u, 4096, screened, prime, checks)
        for x, f, sq in zip(RATIOS, false, repeated):
            low, high = bounds(x)
            print("x, false, repeated, false/prime, B range",
                  x, f, sq, round(f/prime, 6), low.str(8), high.str(8))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    moments()
    bounds = buchstab()
    central()
    estimates(bounds)
    middle = process_time()
    controls(bounds)
    print("CPU seconds estimates, controls", round(middle-start, 4), round(process_time()-middle, 4))
