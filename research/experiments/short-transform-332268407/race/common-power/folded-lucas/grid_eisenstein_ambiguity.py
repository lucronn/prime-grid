"""Certify the number of bits needed to distinguish nearby square outputs."""
from fractions import Fraction
from time import process_time

from flint import arb, ctx
from gmpy2 import gcd, mpz

from grid_eisenstein_bias import rows
from grid_eisenstein_slice import LAST, P, WIDTH
from grid_eisenstein_strikes import common_divisors, screen
from grid_eisenstein_window import EXPONENT, MODULUS as H, RADIX as K, ends

LIMIT = mpz(1) << 155_390
BITS = 155_306


def rotation():
    """Enclose alpha on a dyadic grid and certify two rational approximations."""
    precision = 320_000
    scale = mpz(1) << precision
    with ctx.workprec(975_000):
        t = arb(5)**EXPONENT
        u = arb(3)**P
        assert t < arb(2)**332_795_527 and u > arb(2)**332_192_875
        alpha = 2*K**2*t/(u*int(H))
        fixed = (alpha*arb(2)**precision).floor().unique_fmpz()
        assert fixed is not None
        fraction = mpz(int(fixed)) % scale

    # Work with the fractional part. The integer part only rotates by full turns.
    a, b = scale, fraction
    prev, coeff = mpz(0), mpz(1)
    for threshold, ceiling, error_scale in ((8*H, 32*H, 8*H), (LIMIT, 2048*H, 2*LIMIT)):
        while abs(coeff) <= threshold:
            step, remainder = divmod(a, b)
            a, b = b, remainder
            prev, coeff = coeff, prev-step*coeff
        q = abs(coeff)
        n = (q*fraction + scale//2)//scale
        assert threshold < q < ceiling and gcd(n, q) == 1
        # The true scaled alpha differs from its floor by less than one.
        error = abs(q*fraction-n*scale) + q
        assert error*error_scale < scale
        print("Denominator / H, scaled error upper bound", float(q/H), float(error*error_scale/scale))
    assert 32*H < LIMIT


def mesh(original):
    """Check a chain of divisors that still exists after the period screen."""
    selected = [row for i, row in enumerate(original) if i % 256 == 0 or i in (1, 4093, 4094, 4095)]
    selected = screen(selected, common_divisors())
    cap = 16_374
    assert selected[-1][0] == LAST and selected[-1][1].bit_length() == cap
    assert selected[-3][0] == LAST-12 and selected[-3][1].bit_length() == WIDTH
    assert selected[0][0] == P and selected[0][1] & (1 << 5)
    buckets = set()
    for p, bits in selected:
        base = (mpz(3)**(p-P)).bit_length()-1
        bits &= (1 << cap)-1
        while bits:
            j = (bits & -bits).bit_length()
            buckets.add(base+2*j)
            bits &= bits-1
    ordered = sorted(buckets)
    gap = max(b-a for a, b in zip(ordered, ordered[1:]))
    assert gap < 60 and (K << 60)+K+4 < K*K
    print("Occupied binary exponents, endpoints, maximum gap", len(buckets), ordered[0], ordered[-1], gap)

    # The extra column fixes the wrap of the largest period in the mesh.
    minimum = 4**6
    largest = mpz(3)**(LAST-P) << (2*cap)
    extra = mpz(3)**(LAST-12-P) << (2*WIDTH)
    shared = gcd(largest, extra)
    assert K**2*shared > K*(extra+minimum)+4
    assert K**2*largest*(extra//shared) == H
    radius = K*minimum+2
    assert H > 3*radius and H > (mpz(radius+1) << (BITS-1))
    print("Lower bound exceeds 2 to the power", BITS-1)


def upper_bound(original):
    """Bound the number of word changes during one full turn of the middle window."""
    p, first = original[0]
    assert p == P and first % (1 << 14) == 1 << 5
    assert original[1][0] == P+10
    # Keep j=6, allow all j>=15 in row P and all columns from row P+10.
    reciprocal_sum = Fraction(1, 4**6) + Fraction(4, 3*4**15) + Fraction(1, 2*3**10)
    assert H*reciprocal_sum.numerator < (mpz(K*reciprocal_sum.denominator) << BITS)
    print("Upper bound below 2 to the power", BITS)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the certificates")
    ctx.threads = 1
    start = process_time()
    ends()
    rotation()
    original = list(rows())
    mesh(original)
    upper_bound(original)
    print("Fixed width in bits for the perturbed family", BITS)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
