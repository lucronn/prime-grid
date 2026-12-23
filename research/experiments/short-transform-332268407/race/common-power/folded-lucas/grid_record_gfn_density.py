"""Test the information in a fixed prime-multiplier sieve, preserving the quartic."""

from math import ceil, exp, expm1, gcd, isqrt, log, log1p, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_census import YEAR, checked_ms
from grid_record_gfn_stream import ALL, GROUP, OTHER, check_order, proth_cost
from grid_strip_holdout import small_primes

LIMIT = 1 << 26
SURVIVORS = 8_855_345
SHIFT_BITS = 27_000_000


def sieve_constants():
    """Bound the shift size and small Euler factors. The model uses floats separately."""
    odd = np.ones(LIMIT // 2, dtype=bool)
    odd[0] = False
    for p in small_primes(isqrt(LIMIT)):
        if p > 2:
            odd[p*p//2::p] = False
    assert odd.sum() == 3_957_808

    # At p=2 the local factor is 2. Split and inert factors differ at odd p.
    cutoff = 1 << 14
    euler = arb(2)
    for p in small_primes(cutoff):
        if p % 8 == 1:
            euler *= (arb(p) / (p-1))**4
        elif p != 2:
            euler *= (arb(p*p) / (p*p-1))**2

    scale = 1 << 40
    step = 4096
    buckets = np.zeros(LIMIT // step, dtype=np.int64)
    reciprocal_upper = 0
    log_mertens = log(2)
    log_retention = 0
    for start in range(0, len(odd), 1 << 19):
        indices = np.flatnonzero(odd[start:start+(1 << 19)])
        primes = 2*(indices+start)+1
        log_mertens -= np.log1p(-1.0/primes).sum()
        split = primes[primes % 8 == 1]
        log_retention += np.log1p(-4.0/(split-1)).sum()
        buckets += np.bincount(split // step, minlength=len(buckets))
        large = split[split > cutoff]
        reciprocal_upper += int(np.sum((scale-1)//(large-1)+1))

    assert buckets.sum() == 988_915
    log_two = arb(2).log()
    low = high = arb(2_000_000)
    for i, count in enumerate(buckets.tolist()):
        low += count * arb(max(1, i*step)).log() / log_two
        high += count * arb((i+1)*step).log() / log_two
    assert low > 26_100_000 and high < 26_300_000
    # -log(1-1/p) <= 1/(p-1). For inert factors sum 2/(p²-1) over all n > cutoff.
    euler *= ((arb(4)*reciprocal_upper)/scale + arb(2)/cutoff).exp()
    assert euler < arb("17.48")
    print("Bounds on log2 M, upper bound on small Euler product", low, high, euler)
    print("Local model for survivor count", 54_400_027*exp(log_retention))
    return exp(log_mertens)


def sizes():
    def bits(rows):
        assert all(e > 250 for e, k in rows)
        return sum(e + arb(k).log()/arb(2).log() for e, k in rows) + arb(0, arb(2)**-200)

    log_b, log_s = bits(OTHER), bits(GROUP)
    assert 54_203_775 < log_b < arb("54203775.2")
    assert 115_377_725 < 4*log_s < 115_377_726
    assert 26_300_000+SHIFT_BITS < 54_203_775-900_000
    # The perturbation changes the logarithm of each label by less than 2^-180.
    for w in (1, 7, 1_073_741_651):
        logarithm = 4*(log_s + log_b + arb(2*w).log()/arb(2).log())
        digits = logarithm * arb(2).log() / arb(10).log() + arb(0, arb(2)**-180)
        print("Multiplier and integer digits", w, int(digits.floor().unique_fmpz())+1)

    quotient_bits = 216_815_105 + 120 - 115_377_725
    assert quotient_bits == 101_437_500
    assert quotient_bits + 3 < 4*26_100_000
    assert 10*1_000_000 + 4*(31+26_300_000) + 1 < 115_377_725


def character_sum():
    """Certify the harmonic lower bound for the convolution of the four characters."""
    values = []
    derivatives = []
    for signs in ((1,-1,1,-1), (1,-1,-1,1), (1,1,-1,-1)):
        # Values of chi_-4, chi_8, chi_-8 respectively on 1,3,5,7 modulo 8.
        prefix = np.cumsum([0, *signs])
        assert prefix[-1] == 0 and np.ptp(prefix) <= 2
        partial = sum(arb(signs[(i % 8)//2])/i for i in range(1, 16384, 2))
        values.append(partial + arb(0, arb(2)/16384))
        derivative = -sum(arb(signs[(i % 8)//2])*arb(i).log()/i for i in range(1, 512, 2))
        derivatives.append(derivative + arb(0, 2*arb(512).log()/512))
    coefficient = prod(values)
    constant = coefficient * sum(slope/value for slope, value in zip(derivatives, values))
    assert coefficient > arb("0.543") and constant > arb("0.4")
    assert 6*(1+13_500_000)**3 * 10**7 < 2**100
    assert 2*2**300 * 10**7 < 2**1450


def selection_bound(r, z_bits, extra, loss):
    """Uniform within one arithmetic progression of length at least 2^r."""
    large_loss = (arb(4)*(extra+9)/LIMIT + arb(2)/LIMIT).exp()
    assert arb("17.48")*large_loss < arb(loss)
    log_z = z_bits * arb(2).log()
    error = arb(2)**(2*z_bits-r) * (1+log_z)**6
    assert error < arb("1e-12")
    single = arb(loss)/(arb("0.543")*log_z) + error
    print("Remaining bits, upper probability per pick and for 14", r, single, 14*single)
    return single


def model(mertens):
    """An extrapolation for the actual t=0 list, separate from the uniform bounds."""
    probability = mertens/(332_192_900*log(2))
    tests = ceil(log(.5)/log1p(-probability))
    seconds = checked_ms()["checked_ms"]/1000
    products = 4 + 4*proth_cost(ALL)
    assert products == 332_193_376 and tests == 4_972_309
    print("Mertens, modeled rate, mean hits, tests and allowed seconds",
          mertens, probability, SURVIVORS*probability, tests, YEAR/tests)
    for count in (14, tests, SURVIVORS):
        print("Count, independent chance, optimistic T4-years",
              count, -expm1(count*log1p(-probability)), count*products*seconds/YEAR)


def controls():
    """Hold every small-prime decision fixed, including those for excluded positions."""
    s, b = 7_340_033, 998_244_353
    assert s == 1+(7 << 20) and fmpz(s).is_prime() and fmpz(b).is_prime()
    primes = list(small_primes(73))
    modulus = prod(primes)
    shift = 32*prod(p for p in primes if p % 8 == 1)
    d = s**4
    counts = {}
    changed = []
    for w in small_primes(127):
        if w == 2:
            continue
        original = 1+(2*s*w*b)**4
        pattern = gcd(original, modulus)
        hits = []
        for t in range(256):
            f = (2*w*(b+shift*t))**4
            n = 1+d*f
            assert gcd(n, modulus) == pattern and n % 32 == original % 32
            if pattern != 1:
                continue
            quotient, remainder = divmod(f, d)
            assert remainder > quotient+1
            prime = bool(fmpz(n).is_prime())
            u = pow(3, f, n)
            assert check_order(n, [(20, 7)], u) == prime
            assert (pow(u, d, n) == 1) == prime
            if prime:
                hits.append(t)
        if pattern == 1:
            counts[w] = len(hits)
            if (0 in hits) != (1 in hits):
                changed.append((w, 0 in hits, 1 in hits))
    assert len(counts) == 16 and sum(counts.values()) == 206
    assert all(0 < count < 256 for count in counts.values())
    print("Prime counts by surviving position", counts)
    print("Position, prime at t=0 and t=1", changed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    ctx.prec = 120
    ctx.threads = 1
    sizes()
    model(sieve_constants())
    character_sum()
    full = selection_bound(SHIFT_BITS, 13_499_900, 0, "17.5")
    partial = selection_bound(3000, 1450, SHIFT_BITS // 26, "18.7")
    assert 14*full < arb("0.00004822") and 145_173*full < arb("0.5")
    assert 14*partial < arb("0.48")
    controls()
    print("CPU seconds", round(process_time()-start, 3))
