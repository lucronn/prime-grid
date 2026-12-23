"""Minimum-width Euler exponent and a deterministic seed for every odd quotient."""

from math import gcd, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import iroot, jacobi, powmod, primorial

from grid_strip_holdout import small_primes

COUNT = 5_120_000
LIMIT = 50_000_000
DIGITS = 100_000_000
SHIFT = 170_000_000
WRITE_BITS = 8 * 320_000_000_000 * 31_557_600


def wheel(last, limit):
    """Factor the odd LCM by prime powers, including repeated small primes."""
    assert limit >= 2*last + 1
    primes = primorial(limit) // 2
    odd_lcm = 1
    for exponent in range(1, last.bit_length()):
        root = int(iroot(last, exponent)[0])
        odd_lcm *= primorial(root) // 2
    return primes, odd_lcm


def reduced():
    last, limit = 15, 31
    divisors = range(1, last+1, 2)
    primes, odd_lcm = map(int, wheel(last, limit))
    assert primes == prod(p for p in small_primes(limit) if p > 2)
    assert odd_lcm == lcm(*divisors)
    seed = 4*primes + 1
    rows = []
    for digits in range(72, 104):
        target = last * 10**digits
        shift = 2*digits - 3
        unit = (primes * odd_lcm) << shift
        lower = (target + unit-1) // unit
        first_odd = lower | 1
        residue = pow(2*unit, -1, seed)
        multiplier = first_odd + 2*((residue-first_odd)*pow(2, -1, seed) % seed)
        common = multiplier * unit
        assert target <= common < target + 2*unit*seed
        assert common < 1 << (2*shift) and (2*common-1) % seed == 0
        exponent = common // 2
        assert exponent.bit_length() == (target // 2).bit_length()
        labels = [1 + common//d for d in divisors]
        modulus = prod(labels)
        assert modulus == lcm(*labels)
        result = gcd(powmod(seed, exponent, modulus) + 1, modulus)
        expected = []
        for d, n in zip(divisors, labels):
            assert (n-1)*d == common and n % primes == 1
            assert jacobi(seed, n) == -1
            prime = bool(fmpz(n).is_prime())
            assert (result % n == 0) == prime
            if prime:
                expected.append(n)
        assert result == prod(expected)
        rows.append(len(expected))
    assert min(rows) == 0 and max(rows) >= 2
    print("Reduced rows, labels, primes, prime counts", len(rows), len(rows)*len(divisors),
          sum(rows), rows)


def model():
    ctx.prec = 160
    last = 2*COUNT - 1
    primes, odd_lcm = wheel(last, LIMIT)
    seed_bits = primes.bit_length() + 2
    wheel_bits = (primes*odd_lcm).bit_length()
    print("P, L, W, g bits", primes.bit_length(), odd_lcm.bit_length(), wheel_bits, seed_bits)
    # No full-size modular inverse or Euler power is needed to bound C.
    x_bits = DIGITS * arb(10).log() / arb(2).log()
    target_bits = x_bits + arb(last).log() / arb(2).log()
    margin = int(target_bits.floor().unique_fmpz()) - (1 + SHIFT + wheel_bits + seed_bits)
    assert margin > 1_000_000
    exponent_bits = int(target_bits.floor().unique_fmpz())
    assert target_bits + arb(2)**(-100) < exponent_bits+1 < 2*SHIFT
    print("X log2, RX log2, relative margin bits, E bits",
          x_bits.str(20), target_bits.str(20), margin, exponent_bits)
    # N <= C+1 < 2^(exponent_bits+1), and N > X.
    assert (exponent_bits+1)*arb(2).log() < (DIGITS+8)*arb(10).log()
    state = COUNT*x_bits
    years = state*exponent_bits / WRITE_BITS
    print("Minimum state TB and years of writes", (state/(8*10**12)).str(13), years.str(13))
    for bits in [x_bits, arb(exponent_bits+1)]:
        probability = arb.const_euler().exp()*arb(LIMIT).log() / (bits*arb(2).log())
        median = int((-arb(2).log()/(1-probability).log()).ceil().unique_fmpz())
        print("Heuristic median and chance", median, (1-(1-probability)**COUNT).str(14))
    # Uniform bound for any split of COUNT labels into direct Euler powers.
    size = int(x_bits.floor().unique_fmpz())
    limit = (COUNT*size**3 - WRITE_BITS*size - 1) // (WRITE_BITS*(COUNT-1))
    for overhead in [400_000, limit, limit+1]:
        year_cost = arb(COUNT)*size**3 / (WRITE_BITS*(size + (COUNT-1)*overhead))
        print("Overhead and lower bound in years", overhead, year_cost.str(14))
        assert (year_cost > 1) == (overhead <= limit)


if __name__ == "__main__":
    start = process_time()
    reduced()
    model()
    print("CPU seconds", process_time()-start)
