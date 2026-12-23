"""Limits for special multiplier families and finite split-prime checks."""

from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx

from proth_diffusion_fareymix import DEN, offset, split_table
from proth_diffusion_fareypool import FIRST, SIZE, U


B = 1 << 20
M = 2*U+1
CAP = U-1
DEGREES = (1, 2, 3, 4, 8, 16, 31)


def budget(counts):
    """Upper envelope of additive log gains, with fractional use of each bin."""
    assert M < 2*CAP+4
    assert FIRST+6*(SIZE-1) < 2**29
    print("Fixed-pool gain ceiling", (arb(B)/(B-2)).str(12))
    capacity = CAP*DEN
    spent = 0
    gain = arb(0)
    best = arb(M+63)/M
    top = 0
    for i, count in enumerate(counts, start=17*DEN):
        if i < 20*DEN:
            continue
        lower = 2*offset(i)+1
        use = min(capacity-spent, count*i)
        gain += arb(2)*use/(i*(lower-3))
        spent += use
        corrected = gain.exp()*(M+63)/(M+arb(2)*spent/DEN)
        if corrected > best:
            best = corrected
            top = spent
        else:
            assert corrected <= best
        if spent == capacity:
            break
    assert spent == capacity
    print("Proth gain ceiling, length-corrected, bin endpoint in bits",
          gain.exp().str(14), best.str(14), top/DEN)


def prime_band():
    """One byte per odd number. Use the period of the discriminant for splitting."""
    stop = 1 << 22
    flags = bytearray([1])*(stop//2)
    for p in range(3, isqrt(stop)+1, 2):
        if flags[p//2]:
            first = p*p//2
            flags[first::p] = bytes((len(flags)-1-first)//p+1)
    split = [fmpz(-58).jacobi(j) == 1 for j in range(1, 232, 2)]
    pairs = []
    for j in range(B//2, stop//2):
        if flags[j] and split[j % 116]:
            p = 2*j+1
            pairs.append((p, -58*pow(4, U, p) % p))
    return pairs


def roots(p, value, degree):
    """Number of solutions of x^(2d)=1/value in the multiplicative group."""
    order = gcd(2*degree, p-1)
    if order == 2:
        return 2
    return order if pow(value, (p-1)//order, p) == 1 else 0


def controls(pairs):
    checks = 0
    for p, value in pairs[::2048]:
        x = fmpz_mod_poly_ctx(p).gen()
        for d in DEGREES:
            polynomial = 1+58*pow(2, 2*U, p)*x**(2*d)
            reference = polynomial.gcd(pow(x, p, polynomial)-x).degree()
            assert roots(p, value, d) == reference
            checks += 1
    print("Polynomial gcd checks", checks)


def finite(pairs):
    """Enclose log(1+z) by z-z²/2 plus or minus |z|³ for |z|<1/2."""
    scale = 1 << 64
    for d in DEGREES:
        support = total = center = 0
        for p, value in pairs:
            rho = roots(p, value, d)
            support += rho != 0
            total += rho
            diff = 2-rho
            divisor = p-2
            if diff:
                center += (scale*diff*(2*divisor-diff))//(2*divisor**2)
        radius = len(pairs)*((arb(2*d-2)/(B-2))**3+arb(1)/scale)
        low = (arb(center)/scale-radius).exp()
        high = (arb(center)/scale+radius).exp()
        print("Power, support, total roots, local ratio endpoints",
              d, support, total, low.str(13), high.str(13))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    assert gcd(M, 7*29) == 1 and M % 31 == 0
    assert M > 2*(1 << 20)*(64+2*20)
    table = split_table()
    budget(table)
    middle = process_time()
    pairs = prime_band()
    assert len(pairs) == sum(table[3*DEN:5*DEN])
    controls(pairs)
    finite(pairs)
    print("CPU seconds bounds and finite band",
          round(middle-start, 4), round(process_time()-middle, 4))
