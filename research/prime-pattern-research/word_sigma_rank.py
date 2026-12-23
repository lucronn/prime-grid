"""A full-rank matrix of reachable bisection queries. No target-sized integers."""

from fractions import Fraction
from math import gcd, prod

from binary_rank import lucas_trace
from cf_sieve import prime_quotients
from cubic_orientation import crt
from probe import HI
from word_sigma import (BLOCK, DEPTH, HIGH_BITS, J, MIN_BLOCK_BITS, Q, SMALL,
                        TAKE, constants)


CUT = 50_000_000
WIDTH = 160
SENTINEL = 90_000


def auxiliaries(order=Q, count=WIDTH+1, *, max_bits=80):
    # A Fermat prefilter saves time only. Every accepted p gets an order proof.
    result = []
    for a in range(2, 2**16, 2):
        p = a*order-1
        if pow(2, p-1, p) != 1:
            continue
        for z in range(3, 32):
            if lucas_trace(z, p+1, p) != 2 or gcd(lucas_trace(z, a, p)-2, p) != 1:
                continue
            assert (order-1)**2 > p and p.bit_length() <= max_bits
            result.append(p)
            break
        if len(result) == count:
            print("certified auxiliary primes, first, last, largest multiplier",
                  len(result), result[0], result[-1], a)
            return result
    raise ArithmeticError("Insufficient certified primes")


def mask_counts():
    counts, _ = prime_quotients(DEPTH+1)
    bound = sum(i*(counts[2**i]-counts[2**(i-1)]) for i in range(2, DEPTH+1))
    band = counts[2*BLOCK]-counts[BLOCK]
    assert band > SENTINEL
    fixed = 2*80*(WIDTH+1)
    assert bound+fixed < CUT
    free_bits = MIN_BLOCK_BITS-CUT-fixed-(DEPTH+1)*SENTINEL-2
    half = (HIGH_BITS+1)//2
    assert free_bits > max(bound, half)+128
    print("TF25 primorial ceiling, upper band, low CRT bits, free bits",
          bound, band, bound+fixed, free_bits)
    return band, half


def diagonal_mass():
    band, half = mask_counts()
    step = prod(Fraction(p, p-1) for p in SMALL)
    low = Fraction(62, 1000)*step
    high = Fraction(1, 16)*step/(1-Fraction(band, BLOCK))
    # At each free sieve prime the two distinguished slots lose at most two classes.
    pair = low**2*(1-Fraction(1, 41))
    minimum = TAKE//512
    maximum = TAKE//256-1
    whole = BLOCK*low/(BLOCK*low-TAKE)**2
    early = SENTINEL*low
    late = SENTINEL*high
    assert minimum < early < late < maximum
    prefix = late/min(early-minimum, maximum-late)**2
    harmonic = 1+half*HI
    coprime = 2*harmonic/(Q-1)
    shared = 2*(Fraction(2*BLOCK, Q-1)+harmonic/Q)
    diagonal = SENTINEL*(coprime+shared+Fraction(1, 2**128))
    mass = pair-whole-prefix-diagonal-Fraction(1, 2**128)
    assert mass > Fraction(4, 100)
    print("density interval, both survive, global shortage, prefix loss, divisor loss, left",
          *map(float, (low, high, pair, whole, prefix, diagonal, mass)))
    print("sentinel prefix range and mean interval", minimum, maximum, float(early), float(late))


def grids(primes):
    # Physical CRT swaps at small cut sizes using the certified >64-bit primes.
    # The global supply and diagonal nonvanishing are separate bounds above.
    sentinel = primes[-1]
    rows = swaps = forced = 0
    for width in (1, 3, 5):
        auxiliary = primes[:width]
        h = Q << 12
        b = 32
        j_star = 13
        a = h*J*b
        small_product = 43*47*53
        initial = small_product*sentinel**2
        split = 1 << (initial*prod(p*p for p in auxiliary)).bit_length()
        lows = []
        highs = []
        for code in range(1 << width):
            low, period = 0, initial
            for i, p in enumerate(auxiliary):
                residue = ((code >> i) & 1)-1
                low = crt(low, period, residue, p*p)
                period *= p*p
            assert 0 <= low < split
            lows.append(low)
            base = h*(1+J*b*low)-1
            congruences = [(sentinel, sentinel-h*J*j_star)]
            for i, p in enumerate(auxiliary):
                sign = 2*((code >> i) & 1)-1
                congruences.append((p, p+sign*a))
            high = 0
            period = 1
            for p, target in congruences:
                need = (target-base)*pow(a*split, -1, p*p)
                high = crt(high, period, need, p*p)
                period *= p*p
            highs.append(high)
        assert len(set(highs)) == len(set(lows)) == 1 << width
        for code, high in enumerate(highs):
            diagonal = h*(1+J*b*(high*split+lows[code]))-1
            for column, low in enumerate(lows):
                anchor = h*(1+J*b*(high*split+low))-1
                assert (anchor-diagonal) % small_product == 0
                assert (anchor+h*J*j_star) % (sentinel**2) == sentinel
                swaps += 1
                for i, p in enumerate(auxiliary):
                    differs = ((code ^ column) >> i) & 1
                    if differs:
                        assert anchor % (p*p) == p
                        forced += 1
                    else:
                        assert all((anchor+h*J*j) % p for j in range(b))
                if code == column:
                    rows += 1
    print("small CRT rows, grid entries, forced first powers", rows, swaps, forced)


if __name__ == "__main__":
    constants()
    primes = auxiliaries()
    diagonal_mass()
    grids(primes)
