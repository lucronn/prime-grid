"""Central return probabilities, exact odd units and the shared dyadic product."""

from math import comb, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz

from proth_cm58wrapcolumn import odd_product_function, odd_unit
from proth_cm58wrapfirst import BITS, J, M, Q
from proth_cm58wrapshared import cover, steps


def unit(t, e, odd):
    """Odd part of binom(2^(t+e), 2^t), from odd factorials."""
    top = 1 << (t+e)
    bottom = 1 << t
    den = odd_unit(bottom, odd)*odd_unit(top-bottom, odd)
    return odd_unit(top, odd)*pow(den, -1, Q) % Q


def reduced_unit(t, e, odd):
    assert t >= 1 and e >= 1
    if e+1 >= BITS:
        return Q-1
    cutoff = (BITS-e+1)//3
    return unit(min(t, cutoff), e, odd)


def full_product(b, odd):
    return prod(reduced_unit(b-s, s-r, odd) for r, s in steps(b)) % Q


def stabilization_controls():
    odd = odd_product_function(7)
    other = odd_product_function(4)
    count = 0
    for e in (1, 2, 3, 4, 8, 16, 32, 64, 126, 127, 128):
        previous = (1 << (1+e))-1
        for t in range(2, 9):
            current = comb(1 << (t+e), 1 << t) >> e
            diff = current-previous
            assert diff & -diff == 1 << (3*t+e-2)
            assert reduced_unit(t, e, odd) == current % Q
            previous = current
            count += 1
    for b in range(2, 16):
        assert full_product(b, odd) == int(cover(b) % Q)
    constant = full_product(J, odd)
    assert constant == full_product(J, other)
    central = reduced_unit(J-1, 1, odd)
    assert central == unit(128, 1, other)
    for b in (149, 150, 255, 256, 257, 511, 512, 513, J, M+11, M+37):
        expected = constant*(-1)**((b-1).bit_length() % 2)
        assert full_product(b, odd) == expected % Q
    for e in (1, 2, 4, 8, 16, 32, 64):
        assert reduced_unit(128, e, odd) == unit(128, e, other)
    print("Exact valuation checks", count)
    print("Central odd part mod 2^128", format(central, "032x"))
    print("Whole product mod 2^128", format(constant, "032x"))
    print("Larger cuts", format(full_product(M+11, odd), "032x"))


def nearest(value, exact, small):
    """Nearest in the known low-bit class after excluding small prime factors."""
    low = exact % Q
    index = ((value-low)/Q+arb(1)/2).floor().unique_fmpz()
    assert index is not None
    center = low+Q*index
    assert value > center or value < center
    direction = 1 if value > center else -1
    offset = 0
    while True:
        for guess in (center+offset, center-offset):
            if guess.gcd(small) == 1:
                return guess
        offset += direction*Q


def check_return(b):
    k = 1 << b
    ctx.prec = k+96
    exact = fmpz.bin_uiui(k, k//2)//2
    small = fmpz.primorial_ui(k//2)
    primorial = fmpz.primorial_ui(k)
    band = primorial//small
    prior, remainder = divmod(exact, band)
    assert not remainder and prior.gcd(band) == 1
    sieve = bytearray([1])*(k+1)
    for d in range(2, isqrt(k)+1):
        if sieve[d]:
            sieve[d*d::d] = bytes((k-d*d)//d+1)
    prime_count = sum(sieve[k//2+1:])
    gaussian = arb(2)**(k-1)*(2/(arb.pi()*k)).sqrt()
    correction = (1-arb(1)/(4*k)+arb(1)/(32*k**2)
                  +arb(5)/(128*k**3)-arb(21)/(2048*k**4))
    metrics = []
    for estimate in (gaussian, gaussian*correction):
        rounded = nearest(estimate/prior, band, small)
        assert (prior*rounded-exact) % Q == 0
        common = rounded.gcd(band)
        assert common == 1 or common.is_prime()
        correct_bits = (abs(estimate-exact)/exact).log()/arb(2).log()
        bits = int((-correct_bits).floor().unique_fmpz())
        metrics.append((bits, int(common)))
    step = 1
    while (band+Q*step).gcd(primorial) != 1:
        step += 1
    alternative = prior*(band+Q*step)
    assert (alternative-exact) % Q == 0
    assert alternative.gcd(band) == 1
    assert (alternative//prior).gcd(small) == 1
    relative_bits = int((band//(Q*step)).bit_length()-1)
    print("K, primes, band bits, Gaussian (bits,gcd), corrected (bits,gcd), t, close bits",
          k, prime_count, band.bit_length(), *metrics, step, relative_bits)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    stabilization_controls()
    for b in (10, 12, 14, 16):
        check_return(b)
    print("CPU seconds", process_time()-start_time)
