"""Forecast further strikes and bound selection from the saved row remainders."""
from hashlib import sha256
from math import gcd, isqrt, prod

from flint import arb, ctx, fmpz
import numpy as np

from grid_radial_common import scales
from grid_radial_common_budget import MODULUS_BITS, WIDTH
from grid_radial_common_density import BATCHES, CAP, LIMIT, N
from grid_radial_order_tree import BITS, LEAVES
from grid_radial_screen import LIMIT as SCREEN, PERIOD, RESIDUES, choose_rows, sieve
from grid_strip_holdout import small_primes


END = 100_000_000
UPPER = LEAVES*BITS
SPAN = N - UPPER + 6  # The shortened interval still contains at least 2^SPAN integers.


def saved_screen():
    """Recover row capacities and the pattern counts from the actual draw."""
    assert sha256(RESIDUES.read_bytes()).hexdigest() == (
        "c425b43e33282274d84e0928453deed1db40864b9619d0fc46dbea219e01a1c0")
    values = np.array(scales(), dtype="<u8")
    assert len(values) == WIDTH and values[-1] <= CAP and np.all(values[1:] > values[:-1])
    words = sieve(values, choose_rows())[-1]
    assert sha256(words.tobytes()).hexdigest() == (
        "1c273cb8ec1f4417ae2d98b7094529a4c26adc9e357fc45682dac14366fef1f4")
    pattern = int(np.bitwise_count(words[values % 231 == 0]).sum())
    counts = []
    possible_twice = 0
    for row in range(BATCHES):
        live = values[(words & (1 << row)) != 0]
        counts.append(len(live))
        possible_twice += double_hits(live)
    assert sum(counts) == 11_220_215 and pattern == 1_557_230
    print("Row sizes, total, multiples of 231", min(counts), max(counts), sum(counts), pattern)
    return counts, pattern, possible_twice


def double_hits(values):
    """Count ordered pairs capable of sharing two new strike primes."""
    # If b-a=d*p*p', then 1<=d<=7, gcd(b-a,840)=d and the bin gap is >=d.
    modulus = 840
    bins = (values - 1) >> 32
    labels = (bins*modulus + values % modulus).astype(np.int64)
    hist = np.bincount(labels, minlength=8*modulus).reshape(8, modulus)
    pairs = 0
    for d in range(1, 8):
        # Inclusion-exclusion for gcd(b-a,840)=d, aggregating residue classes.
        terms = [(d, 1)]
        for p in (2, 3, 5, 7):
            if modulus % (d*p) == 0:
                terms += [(m*p, -sign) for m, sign in terms]
        for m, sign in terms:
            by_residue = hist.reshape(8, -1, m).sum(axis=1)
            prefixes = by_residue.cumsum(axis=0)
            pairs += sign*int((prefixes[:-d]*by_residue[d:]).sum())
    return 2*pairs


def sieve_factors():
    """Enclose the Mertens ratio by integer sums over the new primes only."""
    assert LIMIT <= SCREEN == 65_536 and PERIOD.bit_length() == 94_027
    primes = list(small_primes(SCREEN))
    current = arb(PERIOD)/prod(p-1 for p in primes)
    base = 2**63
    total = squares = count = 0
    block = 1 << 20
    divisors = [p for p in primes if 2 < p <= isqrt(END)]
    for lo in range(SCREEN+1, END, block):
        hi = min(lo+block, END+1)
        flags = np.ones((hi-lo+1)//2, dtype=np.bool_)
        for p in divisors:
            flags[(-lo*pow(2, -1, p)) % p::p] = False
        new = np.flatnonzero(flags).astype(np.uint64)*2 + lo
        count += len(new)
        first = np.uint64(base)//new
        second = first//new
        # Even the largest possible surviving term times the count fits uint64.
        assert len(new)*(base//lo) < 2**64
        squares += int(second.sum())
        total += int(first.sum()) + int((second//2).sum()) + int((second//new//3).sum())
    assert count == 5_754_913 and count + len(primes) == 5_761_455
    low = arb(total)/base
    high = arb(total+3*count)/base + arb(1)/(4*SCREEN**3)
    lower, upper = (-high).exp(), (-low).exp()
    common = (-arb(squares)/base).exp()
    print("New primes, survival bounds, common pair factor upper", count, lower, upper, common)
    print("Current and extended wheel ratios (upper)", current, current/lower)
    return current, lower, upper, common


def forecast(counts, pattern, possible_twice, lower, upper, common):
    """Charge CRT deviation and unit conditioning even for prescribed q and rows."""
    two = arb(2)
    final_bits = fmpz.primorial_ui(END).bit_length()
    assert final_bits == 144_251_803
    assert UPPER + PERIOD.bit_length() < SPAN and CAP == 2**35
    variation = BATCHES*(two**(final_bits-SPAN) + LEAVES*two**(1-BITS))
    assert variation < two**-486
    n = sum(counts)
    pairs = sum(m*(m-1) for m in counts)
    extra = arb(1)/(SCREEN-1)
    excess = pairs*(common*(1+extra)-1) + possible_twice*common*(1+extra)*extra
    assert 0 <= possible_twice <= pairs and excess > 0
    variance = n*upper*(1-lower) + upper**2*excess + n**2*variation
    mean_low, mean_high = n*(lower-variation), n*(upper+variation)
    assert arb("6756906.53268") < mean_low < mean_high < arb("6756906.53270")
    assert 6_719_236 < mean_low-10*variance.sqrt() < mean_high+10*variance.sqrt() < 6_794_577
    assert variance.sqrt() < arb("3767.01")
    assert arb("937776.82155") < pattern*(lower-variation) < pattern*(upper+variation) < arb("937776.82156")
    print("Primorial bits, joint variation upper", final_bits, variation)
    print("Ordered same-row pairs, possible shared double strikes", pairs, possible_twice)
    print("Conditional mean bounds, SD upper", mean_low, mean_high, variance.sqrt())
    print("231 subset mean bounds", pattern*(lower-variation), pattern*(upper+variation))
    return final_bits


def proposals(counts, rho):
    """Fill the largest available rows first to maximize the hit upper bound."""
    miss = arb(1)
    used = 0
    for capacity in sorted(counts, reverse=True):
        if miss*(1-capacity*rho) < arb("0.5"):
            last = (1-arb("0.5")/miss)/rho
            needed = int(last.ceil().unique_fmpz())
            assert 0 < needed <= capacity and needed-1 < last < needed
            return used + needed
        miss *= 1-capacity*rho
        used += capacity
    raise AssertionError("Insufficient capacity")


def selection(counts, current, extended, final_bits):
    """Brun–Titchmarsh for a congruence transcript including the saved screen."""
    two = arb(2)
    assert 36 + UPPER + MODULUS_BITS < N and final_bits < MODULUS_BITS
    assert LEAVES*(two**(1-BITS) + two**(MODULUS_BITS-SPAN)) < two**-493
    assert 2*LEAVES/(two**(BITS-1)-1) < two**-492
    unit_cost = (1+two**-492)/(1-two**-493)
    slack_bits = MODULUS_BITS + 1 - (final_bits-1)
    worst = extended*(slack_bits*two.log()/((END-1)*arb(END).log())).exp()
    for bits, ratio, expected in ((PERIOD.bit_length()-1, current, 2_614_733),
                                  (final_bits-1, extended, 477_288),
                                  (MODULUS_BITS, worst, 439_171)):
        rho = 2*ratio*unit_cost/((SPAN-bits)*two.log())
        direct = (arb("0.5")/rho).ceil().unique_fmpz()
        minimum = proposals(counts, rho)
        assert minimum == expected
        print("Period bits, hidden bits, probability upper, proposals (union, rows)",
              bits, SPAN-bits, rho, direct, minimum)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    sample = [1, 3, 17, 2**32+2, 2**33+3, 2**34+5, 2**35-1, 2**35]
    assert double_hits(np.array(sample, dtype="<u8")) == 2*sum(
        (b-1)//2**32 - (a-1)//2**32 >= gcd(b-a, 840) for a in sample for b in sample if a < b)
    sizes, multiples, twice = saved_screen()
    ratio, low, high, shared = sieve_factors()
    length = forecast(sizes, multiples, twice, low, high, shared)
    selection(sizes, ratio, ratio/low, length)
