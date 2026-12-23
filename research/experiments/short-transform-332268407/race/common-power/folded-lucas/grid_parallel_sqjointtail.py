"""Population bound for odd circle counts on the common square-shift grid."""
from fractions import Fraction
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_parallel_sqjointtwelve import A as SHIFT_BITS, COUNT, W, Z_BITS
from grid_strip_holdout import small_primes


SMALL_BITS = 256
PELL_BITS = 125_000_000
AUX_COUNT = 500
LOG_R = 26_000_000


def wheel_estimates():
    """Sieve only 1 mod 4. Round reciprocal sums upward on an integer grid."""
    limit = 16*W
    base = list(small_primes(isqrt(limit)))[1:]
    scale = 1 << 46
    step = 1 << 17
    assert step*(1+(scale-1)//W)**2 < 1 << 63
    assert step*(2*(1+(scale-1)//5)+1+(scale-1)//20) < 1 << 63
    count = split_cubes = log_product = tail = 0
    for low in range(1, limit//4+1, step):
        high = min(low+step, limit//4+1)
        flags = np.ones(high-low, np.uint8)
        for p in base:
            first = (p*p-1)//4
            if first >= high:
                break
            if first < low:
                first = low+(first-low) % p
            flags[first-low::p] = 0
        primes = 4*(np.flatnonzero(flags)+low)+1
        q = primes[primes <= W]
        count += len(q)
        split_cubes += int(np.count_nonzero(q % 3 == 1))
        log_product += int((2*(1+(scale-1)//q)+1+(scale-1)//(q*(q-1))).sum())
        q = primes[primes > W]
        tail += int(((1+(scale-1)//q)**2).sum())
    small = list(small_primes(131072))
    cubes = split_cubes+sum(p % 12 == 7 and p <= 65536 for p in small)
    aux = [p for p in small if p > 65536 and p % 12 == 11][:AUX_COUNT]
    aux_bits = prod(aux).bit_length()
    assert (count, split_cubes, cubes) == (841_363, 420_385, 422_021)
    assert len(aux) == AUX_COUNT and aux_bits == 8112
    print("Split wheel, split cube primes, all cube primes, auxiliary product bits",
          count, split_cubes, cubes, aux_bits)
    print("Rounded log product and reciprocal square numerators", log_product, tail)
    density = prod(Fraction(p-1, p) for p in small[1:16])/4
    bound = Fraction(tail, scale**2)+density/limit+Fraction(2**15, limit**2)
    return count, cubes, aux_bits, (arb(log_product)/scale).exp(), bound


def small_multipliers(product_bound, reciprocal):
    """Upper-bound sieve on each h² root progression for h through 2^256."""
    log2 = arb(2).log()
    log_length = (Z_BITS-2*SMALL_BITS-1)*log2
    assert 11*arb(W).log() > SMALL_BITS*log2
    assert (332_192_818-2*SMALL_BITS)*log2 > LOG_R
    assert W > 4**10 and log_length-arb("2.2")*LOG_R > 500_000
    ramified_inert = arb.pi()**2/4*24/25
    excluded = product_bound*(arb(20)/(W-1)).exp()
    inverse_g = ramified_inert*excluded/(arb.pi()/4*LOG_R-1)
    square_sum = arb(reciprocal.numerator)/reciprocal.denominator
    mass = (2*square_sum/(1-arb(1)/W**2)).exp()-1
    rounding = (-arb(500_000)).exp()
    risk = COUNT*mass*(1+rounding)*(inverse_g+rounding)
    assert product_bound < arb("10.287203")
    assert square_sum < arb("1.127342e-9") and inverse_g < arb("1.193289e-6")
    assert risk < arb("1.885373e-6")
    assert risk+arb(2)**-198 < arb("1.886e-6") < arb(2)**-19
    print("Wheel product cap, reciprocal square cap, inverse G, small-h risk",
          *(float(x) for x in (product_bound, square_sum, inverse_g, risk)))


def large_multipliers(count, cubes, aux_bits):
    log2 = arb(2).log()
    low_a = SHIFT_BITS+19_611_656+5
    high_a = SHIFT_BITS+19_611_657+33
    assert (low_a, high_a) == (82_611_661, 82_611_690)
    assert COUNT < 2**30
    direct = COUNT*(2*(2+SMALL_BITS*log2)+1+Z_BITS*log2)*arb(2)**-SMALL_BITS
    assert direct < arb(2)**-200
    assert cubes*arb(3).log() < 668_888*log2
    divisor_bits = count+142_744+33+SHIFT_BITS.bit_length()+AUX_COUNT
    assert PELL_BITS+divisor_bits < 2*low_a
    assert 1+2*(high_a+aux_bits)*log2 < 2**27
    assert PELL_BITS-(Z_BITS-SMALL_BITS) < 2**26
    main = 290*COUNT*arb(2)**(SMALL_BITS-AUX_COUNT)
    error_bits = 30+26+85+high_a+3*aux_bits+668_888-Z_BITS
    assert main < arb(2)**-205 and error_bits < -179_000
    upper_y = high_a+Z_BITS+4
    assert upper_y+2 < 2**28
    pell_bits = 30+28+2*(upper_y-PELL_BITS)-Z_BITS
    assert pell_bits < -1_290_000
    assert direct+main+arb(2)**error_bits+arb(2)**pell_bits < arb(2)**-198
    print("Direct tail, Fourier main, Fourier error log2 cap, Pell log2 cap",
          float(direct), float(main), error_bits, pell_bits)


def check_modes(m, multiplier):
    """Verify complete sums by exact arithmetic in a finite field with q-th roots."""
    q = m*m
    assert gcd(multiplier, q) == 1
    field = next(k*q+1 for k in range(1, 1000) if fmpz(k*q+1).is_prime())
    factors = [int(p) for p, _ in fmpz(m).factor()]
    roots = (pow(b, (field-1)//q, field) for b in range(2, field))
    w = next(x for x in roots if all(pow(x, q//p, field) != 1 for p in factors))
    powers = np.array([pow(w, j, field) for j in range(q)], dtype=np.int64)
    freqs = np.arange(q) if q < 200 else np.unique(np.arange(4*m)*m//3 % q)
    units = [u for u in range(1, q) if gcd(u, m) == 1]
    images = [multiplier*pow(u, -2, q) % q for u in units]
    assert q*field*field < 1 << 63
    left = powers[np.outer(freqs, units) % q]
    right = powers[np.outer(freqs, images) % q]
    direct = (left @ right.T) % field
    r, s = freqs[:, None], freqs[None, :]
    stationary = np.zeros_like(direct)
    counts = np.zeros_like(direct)
    for u, v in zip(units, images):
        if u >= m:
            break
        selected = (r*u**3-2*s*multiplier) % m == 0
        counts += selected
        stationary += selected*powers[(r*u+s*v) % q]
    assert np.array_equal(direct, m*stationary % field)
    cube_factor = 3**sum(p % 3 == 1 for p in factors)
    assert np.all(counts <= cube_factor*np.gcd(np.gcd(r, 2*s), m))
    return direct.size


def controls():
    modes = sum(check_modes(m, 1) for m in (4, 5, 7, 8, 11, 13))
    modes += check_modes(44, 1+16*9)
    residues = {v*v % 121 for v in range(121)}
    assert len(residues) == 56
    visits = 0
    for z in range(1, 500):
        y = 4*(6*z+1)
        n = y*y+1
        h = prod(int(p)**(e//2) for p, e in fmpz(n).factor())
        if h > 1:
            residue = (6*z+1)**2 % 121
            assert residue in residues and gcd(h, 44) == 1
            assert (n//(h*h)-(1+16*residue)*pow(h, -2, 44**2)) % 44**2 == 0
            visits += 1
    print("Finite-field modes and exact lifted pairs", modes, visits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    split, cubes, bits, wheel, reciprocal = wheel_estimates()
    small_multipliers(wheel, reciprocal)
    large_multipliers(split, cubes, bits)
    controls()
    print("CPU seconds", round(process_time()-start, 3))
