"""Extend the existing common exponent to a triangular grid of prime pairs."""
from itertools import combinations_with_replacement
from math import gcd, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_transfer import smooth_constant
from grid_strip_holdout import small_primes


def digits(m, L, j):
    high = (12*j*L*L)**2
    shift = high.bit_length()-96
    top = high >> shift
    # The remaining base-R digits together are positive and below R^2.
    estimates = [((2*m+shift)*arb(2).log()+arb(t).log())/arb(10).log()
                 for t in (top, top+1)]
    floors = [z.floor().unique_fmpz() for z in estimates]
    assert floors[0] == floors[1]
    return int(floors[0])+1


def full_size():
    primes = [p for p in small_primes(65536) if p >= 17]
    assert len(primes) == 6536 and primes[0] == 17 and primes[-1] == 65521
    L0 = smooth_constant()
    assert L0 % prod(primes) == 0
    wheel = fmpz.primorial_ui(2_000_000)//6
    L = wheel*L0
    m, s = 160_044_210, 110_730_957
    assert L.bit_length() == 3026094 and m % 4 == 2
    lo, hi = primes[0]**2, primes[-1]**2
    assert (lo-1)**2 < lo**2-576 and hi < 1 << 32
    assert 2*(m-s)+4*L.bit_length()+73 <= s
    assert (m-s)+2*L.bit_length()+64 < s
    assert digits(m, L, lo) == 100_000_003
    assert digits(m, L, hi) == 100_000_017
    count = len(primes)*(len(primes)+1)//2
    assert count == 21_362_916
    total = count + 6_723_555
    log_lcm = count*332_192_810-33*2**33
    assert log_lcm > 887*8*10**12
    assert 386*332_192_810-175*(386*385//2) > 8*16*10**9
    writes = total*(332_192_810-175*384//2)*(332_763_771-1)
    years = writes/(8*320*10**9*365*86400)
    print("Pairs, combined, lcm lower bound in bits and decimal TB, write years",
          count, total, log_lcm, log_lcm/8e12, years)
    print("Common exponent D bits, exponent of Y bits",
          m+((12*L**2*L0**2)**2).bit_length(),
          2*m-2+((12*L**2*L0**2)**2).bit_length())


def controls():
    # Positive d=1,5 from the old family and all 15 new pairs use one power.
    primes = (17, 19, 23, 29, 31)
    labels = [a*b for a, b in combinations_with_replacement(primes, 2)]
    L0 = lcm(*primes, 5, 7, 31)
    counts = [0, 0]
    multiple = common = 0
    separate_time = aggregate_time = 0.
    seen = set()
    for i in range(64):
        L = 35*L0*(6*i+1)
        m = 4*L.bit_length()+42+4*(i % 4)
        R = 1 << m
        W = 1+R*(12*L)**2
        upper = L*L0**2
        odd = W*upper**2
        values = [L//d*(6*d+1)**2 for d in (1, 5)] + [L*j for j in labels]
        assert all(upper % w == 0 and (upper//w)%2 for w in values)
        numbers = [1+R*W*w*w for w in values]
        assert len(set(numbers)) == 17 and seen.isdisjoint(numbers)
        seen.update(numbers)
        assert all(n%24 == 17 and 2*n < R**3 for n in numbers)
        known = [bool(fmpz(n).is_prime()) for n in numbers]
        expected = prod(n for n, check in zip(numbers, known) if check)
        counts[0] += sum(known[:2])
        counts[1] += sum(known[2:])
        multiple += sum(known) > 1

        start = process_time()
        modulus = fmpz(lcm(*numbers))
        y = pow(fmpz(3), fmpz(odd) << (m-2), modulus)
        result = (y*y+1).gcd(modulus)
        aggregate_time += process_time()-start
        assert result == expected
        common += modulus < prod(numbers)
        start = process_time()
        tests = [pow(fmpz(3), fmpz(n//2), fmpz(n)) == n-1 for n in numbers]
        separate_time += process_time()-start
        assert tests == known

        # Different implementation of the real norm and its first derivative.
        # At level i evaluate z+1/z with z the 2^i-th power of the original root.
        a = pow(3, odd, int(modulus))
        constant, trace, derivative = a*a+1, -a, 1
        for _ in range(m-2):
            derivative = (2*constant*derivative) % int(modulus)
            constant, trace = ((constant*constant-2*trace*trace) % int(modulus),
                               -trace*trace % int(modulus))
        assert constant == (y*y+1) % modulus
        assert gcd(derivative, expected) == 1
    print("Distinct labels, old and new primes, multiprime groups, noncoprime groups",
          len(seen), *counts, multiple, common)
    print("CPU seconds aggregate, separate", round(aggregate_time, 5), round(separate_time, 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    ctx.threads = 1
    full_size()
    controls()
