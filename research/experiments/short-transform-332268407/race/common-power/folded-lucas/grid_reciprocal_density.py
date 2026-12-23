"""Check the randomized reciprocal progression using exact integers and Arb bounds."""
from collections import Counter
from math import comb, gcd, lcm, prod

from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_radial_common_density import N
from grid_radial_order_tree import BITS, HEIGHT, LEAVES
from grid_radial_seed_bounds import discrepancy, step_distribution
from grid_reciprocal_proth import B, odd_primes


T = 11_200
WINDOWS = 512
UPPER = BITS*LEAVES
W_BITS = 12_113_524
K_BITS = N + 23 - UPPER - W_BITS
PRIME_COUNT = 564_163
SCREEN = 100_000_000
CAP = 4_990_000
J_EXCESS = arb(2)**-21


def tree_product(values):
    """Multiply the small prime factors in a balanced tree."""
    if len(values) <= 256:
        return prod(values.tolist(), start=fmpz(1))
    mid = len(values)//2
    return tree_product(values[:mid])*tree_product(values[mid:])


def wheel():
    primes = odd_primes(B)
    assert B == 2**23 and len(primes) + 1 == PRIME_COUNT
    primorial = fmpz.primorial_ui(B)
    assert 2*tree_product(primes) == primorial
    ratio = arb(primorial)/tree_product(primes - 1)
    assert arb("28.39506469136679326679") < ratio < arb("28.39506469136679326680")
    assert T*ratio < B
    multiple = lcm(*range(1, T+1))
    assert primorial.bit_length() == 12_097_366 and multiple.bit_length() == 16_158
    assert all(multiple % d == 0 for d in range(1, T+1))
    modulus = primorial*multiple
    assert modulus.bit_length() == W_BITS
    assert arb(modulus)/ratio > arb(2)**(W_BITS - 8)
    return modulus, ratio


def parameters():
    """All bounds hold for every step in the seeded size interval."""
    two = arb(2)
    assert (N, HEIGHT) == (332_192_810, N+44)
    assert 3*(BITS-1)*LEAVES > HEIGHT and UPPER == 110_948_864
    assert B < 2**(BITS-1) and 1 <= T < B
    assert N*two.log() > 100_000_000*arb(10).log()
    assert (N+25)*two.log() < 100_000_008*arb(10).log()
    assert K_BITS == 209_130_445 and 16*T < 2**30 and K_BITS > 30
    # qW < X. Every label is bounded by qW(2K+1) < (2B+3)X.
    assert UPPER + W_BITS < N and 2*B+3 < 2**25
    assert 15*B > 16*T  # Even the shortest complete interior has length > X.
    assert 2*LEAVES/(two**(BITS-1)-1) < two**-492
    witness_loss = LEAVES*two**(1-BITS)
    assert witness_loss < two**-493 and WINDOWS*T*witness_loss < two**-470
    return WINDOWS*T*witness_loss


def single(ratio):
    """Bound each single-label probability using the interior and the full support."""
    two = arb(2)
    w = (N-1)*two.log()
    assert w > arb(8*10**9).log()
    # y0+y1 <= 3q(W/d)K + q(W/d)t, and y1-y0 >= q(W/d)(K-t).
    padding = T*two**(-K_BITS)
    assert (3 + padding)/(1 - padding) < 4
    endpoints = 4*arb(32)/(840*w) + 2*two**(44-100)
    assert endpoints + 2*padding < two**-28
    lower = ratio*(1-two**-28)/(HEIGHT*two.log())
    upper = ratio*(1+two**-28)*(1+two**-492)/w
    return lower, upper


def pair(ratio):
    """Selberg upper bound on an ordered pair, averaged over the random shift."""
    two = arb(2)
    a_bits = UPPER + W_BITS + 1
    assert arb(a_bits)/(23*B) < 1 and arb(1).exp() < 3
    # CRT counting error per p, summed through B^3. Larger divisors of A
    # each cost at most 1/(B^3-1), and their product cannot exceed A.
    crt_error = B**3*two**(PRIME_COUNT - W_BITS + 8)
    tail = arb(a_bits)/(69*(B**3-1))
    mean_log = 1/arb(B) + crt_error + tail
    assert mean_log < 1/arb(B) + two**-46 and 2*mean_log < J_EXCESS
    exponent = arb("0.49999")
    log_z = exponent*K_BITS*two.log()
    rounding = (1 + HEIGHT*two.log())**2*two**((2*exponent - 1)*K_BITS)
    assert rounding < two**-3000
    return 2*ratio**2*(1 + two**-492)**2*(1 + J_EXCESS)/log_z**2 + two**-3000


def campaign(ratio):
    witness = parameters()
    alpha = arb("0.85")
    bad = step_distribution(alpha) + discrepancy(alpha)
    assert bad < arb(2)**-38
    a, upper = single(ratio)
    b = pair(ratio)
    expected = T*a
    pairs = T*(T-1)*b
    hit = expected - pairs/2
    assert a > arb("1.2331818210e-7") and b < arb("3.069791e-13")
    assert 0 < hit < 1
    assert WINDOWS*T == 5_734_400
    success = 1 - (1-hit)**WINDOWS - bad - witness
    assert success > arb("0.5023080847")
    all_pairs = WINDOWS*pairs + WINDOWS*(WINDOWS-1)*(T*upper)**2
    assert all_pairs < arb("0.518806762")
    empty = 1 - T*upper
    one = expected - pairs
    assert one > 0 and empty > 0
    alone = WINDOWS*one*empty**(WINDOWS-1) - bad - witness
    few = sum(comb(WINDOWS, j)*one**j*empty**(WINDOWS-j)
              for j in range(1, 4)) - bad - witness
    assert alone > arb("0.339242286") and few > arb("0.482416969")
    assert success - all_pairs/(16*15) > arb("0.50014")
    print("Mean lower, ordered pairs upper, hit lower per window", expected, pairs, hit)
    print("Mean upper per window, ordered pairs upper across all windows", T*upper, all_pairs)
    print("Exactly one, one through three lower bounds", alone, few)
    print("Windows, labels, success lower", WINDOWS, WINDOWS*T, success)
    return success


def screen_cap(ratio, success):
    """Bound overflow by the second moment on full periods plus truncation."""
    two = arb(2)
    assert B < SCREEN < 2**(BITS-1)
    period_bits = 2*SCREEN + (SCREEN-1).bit_length()
    truncation = WINDOWS*two**(period_bits-K_BITS)
    assert truncation < two**-9_000_000
    log_screen = arb(SCREEN).log()
    center = arb.const_euler().exp()*log_screen
    error = arb("0.2")/log_screen**2
    lo = ratio/(center*(1+error))
    hi = ratio/(center*(1-error))
    assert arb("0.864") < lo < hi < arb("0.866")
    mean = WINDOWS*T*hi
    variance = WINDOWS*T*(lo*(1-lo) + (T-1)*hi**2*J_EXCESS)
    assert mean < 4_965_920 < CAP and variance < arb("832.31")**2
    lower = success - variance/(CAP-mean)**2 - truncation
    assert lower > arb("0.5011134786")
    print("Survival fraction bounds", lo, hi)
    print("Mean and standard deviation upper, cap, success lower",
          mean, variance.sqrt(), CAP, lower)


def controls():
    """Exhaust every (c,k) in a reduced example and independently count its lifts."""
    factors = (101, 103)
    q = prod(factors)
    bound, size, x = 5, 4, 2**26
    modulus = 2*3*5*lcm(*range(1, size+1))
    start = (bound*x + q*modulus - 1)//(q*modulus)
    shifts = [c for c in range(modulus) if gcd(1+q*c, modulus) == 1]
    trial = (7, 11)
    period = prod(trial)
    assert start >= period
    hist = [Counter() for _ in range(size)]
    primes = hits = collisions = 0
    for c in shifts:
        offset = 1+q*c
        count = ordered = 0
        for k in range(start, 2*start):
            row_primes = survived = 0
            for d in range(1, size+1):
                h = c + (modulus//d)*k
                n = 1+q*h
                hist[d-1][h] += 1
                assert x < n < q**3 and gcd(n, modulus) == 1
                assert d*n == q*modulus*k + d*offset
                prime = bool(fmpz(n).is_prime())
                assert prime == any(verify(n, factors, b) for b in (2, 3, 5, 7))
                row_primes += prime
                survived += gcd(n, period) == 1
            hits += row_primes > 0
            primes += row_primes
            if k < start + period:
                count += survived
                ordered += survived*(survived-1)
        collisions += gcd(offset, period) > 1
        assert count == size*prod(p-1 for p in trial)
        roots = prod(p-(1 if offset % p == 0 else 2) for p in trial)
        assert ordered == size*(size-1)*roots
    interior = 0
    for d, counts in enumerate(hist, 1):
        step = modulus//d
        for h in range(step*(start+d-1), step*2*start):
            n = 1+q*h
            assert counts[h] == (d if gcd(n, modulus) == 1 else 0)
            if counts[h] and fmpz(n).is_prime():
                interior += d
    assert (len(shifts), start, primes, interior, hits, collisions) == (96, 90, 6939, 6848, 5092, 23)
    print("Toy windows, labels, primes, interior primes, hits, colliding shifts",
          len(shifts)*start, len(shifts)*start*size, primes, interior, hits, collisions)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    controls()
    wheel_value, mertens = wheel()
    print("Wheel bits, M(B)", wheel_value.bit_length(), mertens)
    screen_cap(mertens, campaign(mertens))
