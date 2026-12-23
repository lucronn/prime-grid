"""A minimal transfer family for the two-square parity inverse, at varying exponents."""

from math import gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly

from grid_run_inverse import inverse_ratio, theta, transfer
from grid_run_theta import annulus, odd_pairs
from grid_strip_holdout import small_primes
from proth_interval_budget import TEST, YEAR


FIRST = 332_192_807
BLOCK = 1 << 20
BLOCKS = 96
CUTOFF = 8191


def minimal():
    """Check the tail of the transfer at every odd H > 72 at once."""
    f = nmod_poly([0]*25, 2)
    for s in range(1, 9):
        if s % 3:
            f[(s*s-1)//3] = 1
    powers = [f.pow_trunc(i, 25) for i in range(32)]
    possible = list(range(1, 32, 2))
    for j in range(2, 25):
        possible = [r for r in possible
                    if powers[(r-3*j) % 32][j] == powers[(r-3*j+3) % 32][j-1]]
        if j in (2, 4, 8, 16, 24):
            print("Tail distance, remaining H mod 32", j, possible)
    assert not possible
    small = {h: transfer(h) for h in range(7, 73, 6)}
    assert {h: v for h, v in small.items() if len(v) == 2} == {7: [4, 7], 55: [52, 55]}
    assert [(h, a) for h in (7, 55) for a in range(5, h+1, 12) if h % a == 0] == [(55, 5)]


def check_taps():
    """Expand both taps back into ordinary parity bits, then check by inversion."""
    base = theta(56).right_shift(1).inverse_series_trunc(56)
    terms = {}
    for k in (52, 55):
        g = base.pow_trunc(k, k+1)
        terms[k] = [d for d in range(1, k+1, 3) if g[k-d]]
    assert terms == {52: [16, 28, 40, 52], 55: [16, 28, 40, 52, 55]}
    hits = []
    for m in range(5, 40, 2):
        n = 1+(11 << m)
        assert gcd(n, 5) == 1 and n % 24 == 17
        bits = {d: int(annulus(d << m, 1)[0]) for d in terms[55]}
        assert bits[55] == odd_pairs(n)
        assert bool(fmpz(n).is_prime()) == (pow(3, (n-1)//2, n) == n-1)
        if bits[55]:
            hits.append(m)
        if m <= 9:
            prec = (55 << m)-7
            g = inverse_ratio(prec).pow_trunc(5, prec)
            pair = [int(g[(k << m)-8]) for k in (52, 55)]
            assert pair == [sum(bits[d] for d in terms[k]) % 2 for k in (52, 55)]
            assert sum(pair) % 2 == bits[55]
            print("m, two direct inverse bits, parity", m, pair, bits[55])
    print("Parity hits through m=39", hits)


def period_obstructions():
    """A forced zero in every residue class of every sufficiently short period."""
    schedules = [(19, 9, 8, 3), (43, 7, 0, 7), (47, 23, 20, 23),
                 (83, 41, 17, 41), (107, 53, 47, 53)]
    used = 1
    smallest = 1
    for p, order, hit, least in schedules:
        assert fmpz(p).is_prime() and p % 24 != 17
        assert pow(4, order, p) == 1 and pow(4, order, p*p) != 1
        assert all(pow(4, k, p) != 1 for k in range(1, order))
        assert (11*pow(2, FIRST+2*hit, p)+1) % p == 0
        assert gcd(used, p*order) == 1
        assert min(int(q) for q, _ in fmpz(p*order).factor()) == least
        smallest *= least
        used *= p*order
    cap = BLOCKS*BLOCK // (2*max(row[1] for row in schedules))
    assert cap == 949_653 and smallest == 1_049_559 > cap
    print("Maximum period with forced zeros, minimum common obstruction", cap, smallest)


def schedules(primes, start):
    """For each odd prime visit the finite cycle of 11*2^m under m -> m+2."""
    rows = []
    for q in primes[1:]:
        first = 11*pow(2, start, q) % q
        residue = first
        hit = None
        for length in range(1, q+1):
            if residue == q-1:
                hit = length-1
            residue = 4*residue % q
            if residue == first:
                break
        assert residue == first
        if hit is not None:
            assert (1+11*pow(2, start+2*hit, q)) % q == 0
            assert pow(4, length, q) == 1
            rows.append((hit, length))
    return rows


def candidates(rows, first, size):
    keep = np.ones(size, dtype=bool)
    for hit, period in rows:
        keep[(hit-first) % period::period] = False
    return keep


def verify_sieve(primes, rows):
    primorial = prod(primes)
    for start in (0, BLOCK-57, BLOCK*BLOCKS-128):
        keep = candidates(rows, start, 128)
        for i, bit in enumerate(keep):
            value = 1+11*pow(2, FIRST+2*(start+i), primorial)
            assert bit == (gcd(value, primorial) == 1)
    start = 15
    keep = candidates(schedules(primes, start), 0, 1024)
    primes_found = []
    for i, bit in enumerate(keep):
        m = start+2*i
        n = 1+(fmpz(11) << m)
        assert bit == (gcd(int(n), primorial) == 1)
        if bit and pow(fmpz(3), (n-1)//2, n) == n-1:
            primes_found.append(m)
    print("Small sieved exponents and Proth hits", keep.sum(), primes_found)


def population():
    primes = list(small_primes(CUTOFF))
    rows = schedules(primes, FIRST)
    verify_sieve(primes, rows)
    factor = prod(arb(q)/(q-1) for q in primes)
    ln2, ln11 = arb(2).log(), arb(11).log()
    ln_start = FIRST*ln2+ln11
    assert ln_start-2*ln2 < 100_000_000*arb(10).log() < ln_start
    assert ln_start > 230_000_000 and len(primes) < 1100 and factor < 17
    lower = arb(0)
    upper = arb(0)
    total = 0
    for i in range(BLOCKS):
        count = int(candidates(rows, BLOCK*i, BLOCK).sum())
        total += count
        ln_first = ln_start + (2*i*BLOCK)*ln2
        ln_last = ln_first + 2*(BLOCK-1)*ln2
        lower += count*factor/ln_last
        upper += count*factor/ln_first
    lower *= arb("0.999999")
    upper *= arb("1.000001")
    maximum = arb("1.000001")*factor/ln_start
    one_or_two = (-upper/(1-maximum)).exp() * (lower+(lower**2-maximum*upper)/2)
    extra = 3*upper/CUTOFF + total*arb("1e-100")
    success = one_or_two-extra
    print("First exponent, last, total, survivors, distinct taps",
          FIRST, FIRST+2*(BLOCK*BLOCKS-1), BLOCK*BLOCKS, total, 2*total)
    print("Mertens, mean lower, mean upper, one or two, extra, lower",
          *(x.str(11) for x in (factor, lower, upper, one_or_two, extra, success)))
    assert total == 19_684_669
    assert success > arb("0.5")
    # Sensitivity to wider Proth powers with a fixed 2.7x planning allowance.
    available = YEAR - 1000 - 3*TEST*27/10
    print("Illustrative time available per remote tap, seconds", available/(2*total))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    t0 = process_time()
    minimal()
    check_taps()
    period_obstructions()
    population()
    print("CPU seconds", process_time()-t0)
