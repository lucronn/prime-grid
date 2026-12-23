"""Measure rational state sharing on the first fully lifted affine line."""
from fractions import Fraction
from math import gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import mpz

from grid_affine_projection import (LIMIT, N, SEED, SHRINK, W, WIDTH, flags,
                                    inverse_draw, recover, saved_step, small_primes)
from grid_affine_depth import D_BITS
from grid_affine_support import LINES
from grid_axis_prefix import BUDGET, partition_cost, repeated_windows, split_options
from grid_parallel_regroup import shortest


def first_line():
    """Use the same interior lifts as grid_affine_projection.materialize."""
    primes = np.fromiter(small_primes(LIMIT), dtype=np.int64)[8:]
    rng = np.random.default_rng(SEED)
    hits = rng.integers(primes)
    slopes = rng.integers(primes)
    keep, _ = flags(primes, hits, slopes)
    indices = np.flatnonzero(keep)
    assert LIMIT == WIDTH == 1 << 22 and len(indices) == 907_461
    a0 = recover(primes, inverse_draw(primes, hits, slopes))
    b0 = recover(primes, slopes)
    period = fmpz.primorial_ui(LIMIT)//W
    scale = 128*W*saved_step()
    third = scale//3
    offset = 1+third*pow(third, -1, fmpz(3))
    x = fmpz(1) << N
    k = (x+scale-1)//scale
    d = k//(SHRINK*WIDTH)
    a = 3*k//2
    b = d//2
    a += (a0-offset*pow(scale, -1, period)-a) % period
    b += (b0-b) % period
    base = offset+scale*a
    step = scale*b
    assert x < base < base+(WIDTH-1)*step < 3*x
    assert base % 512 == 257 and step % 512 == 0
    assert base % 12 == 5 and step % 12 == 0
    assert base % period == a0*scale % period and step % period == b0*scale % period
    print("Start minus one and step modulo 2^28", (base-1) % 2**28, step % 2**28)
    for exponent in ((base-1)//2, step//2):
        windows = repeated_windows(mpz(int(exponent)), 5)
        print("Exponent bits, constant six-bit windows", exponent.bit_length(), windows[-1])

    # A 406-bit product check covers every power 3^(2^j) on the survivors.
    modulus = 3**256-1
    first = int(base % modulus)
    delta = int(step % modulus)
    residue = 1
    for i in indices.tolist():
        residue = residue*(first+i*delta) % modulus
    print("Small modulus bits, product gcd", modulus.bit_length(), gcd(residue, modulus))
    assert gcd(residue, modulus) == 1

    # A divisor common to survivors must divide b, since their index gaps
    # are below the complete sieve cutoff and the scale is coprime to base.
    assert offset.gcd(scale) == 1
    assert base.gcd(b) == 1
    print("Pairwise coprime survivors", len(indices))
    return len(indices)


def fresh_lines():
    """Bound the event that any prime-bearing line has too few active labels."""
    period = (fmpz.primorial_ui(LIMIT)//W) << 10
    assert period.bit_length()+1001 < D_BITS and LINES == 16
    mean = arb(WIDTH)
    for p in small_primes(LIMIT):
        if p > 19:
            mean *= 1-arb(1)/p
    floor = 902_940
    assert mean > floor
    target = 878_000
    print("Complete-period lower mean without common primes", mean.str(12))
    # Charge the entire tail with both normalized coefficients multiples of 32.
    failure = arb(4)**-5
    for d in range(5):
        t = 15+(d+1)//2
        fraction = arb(2)**(7+d-t)
        exceptions = (3**(1 << t)-1).bit_length()//22
        margin = floor*(1-fraction)-target-exceptions
        assert margin > 0
        variance = floor*(1+fraction.sqrt())**2
        bound = variance/(variance+margin**2)
        failure += 3*bound/4**(d+1)
        print("d, t, potential exceptions, conditional upper", d, t, exceptions, bound.str(10))
    total = LINES*(failure+arb(2)**-1000)
    assert total < arb("0.08497")
    print("Any prime-bearing line with fewer than", target, "active labels", total.str(12))
    return target


def costs(count, cap_size, degree):
    """Exact rational inequalities in the one-write-per-state model."""
    states = 4*((N-1)//4)
    assert states == N-2 and N < 2**29 and count*N < 2**49 and count < 2**20
    assert 20*Fraction(694, 1000) < 14  # ln(2) < 0.694
    for k in (28, 48):
        alpha = Fraction(k, k+2)
        for r in range(1, k+1):
            assert min(alpha, 1-(1+alpha)/2**r) >= Fraction(r, k+2)
        assert Fraction(2**(k+1)-2, 2**(k+1)) >= Fraction(k+1, k+2)

    dense = count*N*states
    split = count*(Fraction((N-1)*states, 50)-15*N)
    cap = count*(Fraction((N-1)*states, 30)-N)
    loss = Fraction(191, 10_000)
    churn = count*(Fraction((N-1)*states, 50)-N*(1+(states-1)*loss))
    window = 44
    block = Fraction(count*(N-1), degree)
    assert 2**window-1 >= block
    mixing = (states//window)*block
    assert split > 24*BUDGET
    assert cap > cap_size*BUDGET and churn > BUDGET and mixing > BUDGET
    for label, bits in (("Dense", dense), ("Split only", split),
                        (f"Group cap {cap_size}", cap/cap_size),
                        ("Mean loss at most 1.91%", churn), (f"2*out+in at most {degree}", mixing)):
        print(label, "write years", round(float(bits/BUDGET), 8))


def reduced(bits):
    """Optimize all partitions of eight screened labels at every square."""
    base = 1+256*((1 << (bits-8))+3)
    step = 3*1024
    wheel = prod(small_primes(127))
    indices = [i for i in range(128) if gcd(base+i*step, wheel) == 1][:8]
    labels = [base+i*step for i in indices]
    assert len(labels) == 8 and all(n % 512 == 257 and n % 12 == 5 for n in labels)
    assert gcd(prod(labels), 3**256-1) == 1
    size = 1 << len(labels)
    options = split_options(size)
    moduli = [prod(n for i, n in enumerate(labels) if mask >> i & 1)
              for mask in range(size)]
    full = moduli[-1]
    current = 3
    start = ratio = 1
    u, v = (base-1)//2, step//2
    costs_by_frame = []
    for j in range(u.bit_length()):
        if u >> j & 1:
            start = start*current % full
        if v >> j & 1:
            ratio = ratio*current % full
        if j+1 == u.bit_length():
            break
        current = current*current % full
        assert all(current % n == pow(3, 1 << (j+1), n) for n in labels)
        row = [0]
        for modulus in moduli[1:]:
            num, den = shortest(current % modulus, modulus)
            assert gcd(den, modulus) == 1 and (num-current*den) % modulus == 0
            row.append(max(abs(num), den).bit_length())
        costs_by_frame.append(row)
    primes = 0
    for i, n in zip(indices, labels, strict=True):
        value = start*pow(ratio, i, n) % n
        assert value == pow(3, (n-1)//2, n)
        prime = bool(fmpz(n).is_prime())
        assert not prime or value == n-1
        primes += prime

    totals = [sum(column) for column in zip(*costs_by_frame, strict=True)]
    separate = sum(totals[1 << i] for i in range(len(labels)))
    fixed = partition_cost(totals, options)[-1]
    split = [0]*size
    free = 0
    for row in reversed(costs_by_frame):
        free += partition_cost(row, options)[-1]
        continuation = [a+b for a, b in zip(row, split, strict=True)]
        split = partition_cost(continuation, options)
    assert free <= split[-1] <= fixed <= min(separate, totals[-1])
    print("Bits, primes, separate / single / fixed / split / free", bits, primes,
          separate, totals[-1], fixed, split[-1], free)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    for bits in (32, 48, 64, 96):
        reduced(bits)
    print("Reduced CPU seconds", round(process_time()-started, 3))
    costs(fresh_lines(), 40, 27)
    costs(first_line(), 41, 28)
    print("Single-thread CPU seconds", round(process_time()-started, 3))
