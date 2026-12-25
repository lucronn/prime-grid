"""Census of 13-term prime progressions through the last saved grid value."""

from collections import Counter
from math import isqrt
from time import process_time

from flint import ctx, fmpz
from gmpy2 import is_prime
import numpy as np

from structure import progression_primes

START = 14_933_623
GAP = 30_030
END = START+12*GAP
TWELVE = 147_692_845_283


def trial_table(end):
    """Odd primes through sqrt(end), with index j representing 2j+1."""
    flags = np.ones((isqrt(end) + 1) // 2, dtype=bool)
    flags[0] = False
    for p in range(3, isqrt(isqrt(end)) + 1, 2):
        if flags[p // 2]:
            flags[p*p // 2::p] = False
    return 2 * np.flatnonzero(flags) + 1


def least_factor(n):
    return next((p for p in range(2, isqrt(n)+1) if n % p == 0), n)


def verify():
    for i in range(-1, 14):
        n = START+GAP*i
        factor = least_factor(n)
        assert (0 <= i <= 12) == (factor == n) == bool(fmpz(n).is_prime())
        print(i, n, "prime" if factor == n else (factor, n//factor))
    for m in range(1, 13):
        step = 2310*m
        k, p = next((i, least_factor(13+i*step)) for i in range(1, 13)
                    if not fmpz(13+i*step).is_prime())
        assert 1 < p < 13+k*step and (13+k*step) % p == 0
        print("Step below minimum, failed index, divisor", step, k, p)
    # For all nonzero steps mod 13, twelve clear terms force both neighbors.
    for d in range(1, 13):
        clear = [a for a in range(13) if all((a+i*d) % 13 for i in range(12))]
        assert clear == [d] and (clear[0]+12*d) % 13 == 0
    assert 2310 % 13 and GAP % 13 == 0


def indices(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length()-1
        bits ^= low


def windows(bits, step):
    two = bits & (bits >> step)
    four = two & (two >> (2*step))
    eight = four & (four >> (4*step))
    return eight & (eight >> (5*step))


def first_twelve():
    step = 2310
    bound = 10**12-11*step
    primes = [p for p in range(2, 252) if least_factor(p) == p]
    for a in primes:
        assert any(least_factor(a+i*step) < a+i*step for i in range(1, 12))

    # Build the admissible remainders through 23, keeping them sorted.
    starts = np.array([0], dtype=np.int64)
    period = 1
    filters = []
    for p in primes:
        clear = np.ones(p, dtype=bool)
        clear[(-step*np.arange(12)) % p] = False
        if p <= 23:
            starts = (period*np.arange(p)[:, None]+starts).ravel()
            starts = starts[clear[starts % p]]
            period *= p
        else:
            filters.append(clear)
    assert period == 223_092_870 and len(starts) == 184_800
    for left in range(0, bound+1, period):
        block = left+starts
        block = block[(block > 251) & (block <= bound)]
        for clear in filters:
            block = block[clear[block % len(clear)]]
        for a in map(int, block):
            if all(fmpz(a+i*step).is_prime() for i in range(12)):
                return a
    return None


def check_twelve():
    a = first_twelve()
    assert a == TWELVE
    step = 2310
    # Independently strike composite terms for starts a = 9 (mod 26).
    # A small start equal to a sieving prime was handled above.
    assert a % 26 == 9
    primes = [p for p in range(3, 114, 2) if p != 13 and least_factor(p) == p]
    strikes = [(p, {(-i*step*pow(26, -1, p)) % p for i in range(12)}) for p in primes]
    hits = []
    for left in range(269, a+1, 26*1_000_000):
        flags = np.ones(min((a-left)//26+1, 1_000_000), dtype=bool)
        for p, offsets in strikes:
            shift = -left*pow(26, -1, p)
            for offset in offsets:
                flags[(offset+shift) % p::p] = False
        for j in np.flatnonzero(flags):
            n = left+26*int(j)
            if all(is_prime(n+i*step) for i in range(12)):
                hits.append(n)
    assert hits == [a]
    assert all(least_factor(a+i*step) == a+i*step for i in range(12))
    assert (a-step) % 13 == (a+12*step) % 13 == 0
    print("First twelve, last, multiples of 13", a, a+11*step, a-step, a+12*step)


def packed():
    # Bit j is the exact prime label of 2j+1.
    flags = np.ones((END+1)//2, dtype=np.uint8)
    flags[0] = 0
    for p in range(3, isqrt(END)+1, 2):
        if flags[p//2]:
            flags[p*p//2::p] = 0
    bits = int.from_bytes(np.packbits(flags, bitorder="little"), "little")
    found = set()
    for d in range(2310, (END-13)//12+1, 2310):
        if d % GAP:
            if all(flags[(13+i*d)//2] for i in range(13)):
                found.add((13, d))
        else:
            found.update((2*j+1, d) for j in indices(windows(bits, d//2)))
    return found


def screened():
    # A separate residue sieve with no full-range prime bitmap. Screen
    # all 13 terms before checking the survivors independently with FLINT.
    small = [p for p in range(2, 252) if least_factor(p)==p]
    residues = np.arange(GAP, dtype=np.int32)
    for p in small[:6]:
        residues = residues[residues % p != 0]
    assert len(residues) == 5760
    found = set()
    for d in range(2310, (END-13)//12+1, 2310):
        if d % GAP:
            starts = [13]
        else:
            starts = [p for p in small if 13 <= p <= END-12*d]
            filters = []
            for p in small[6:]:
                good = np.ones(p, dtype=bool)
                good[(-d*np.arange(13)) % p] = False
                filters.append(good)
            for left in range(0, END-12*d, GAP*64):
                block = left+(GAP*np.arange(64, dtype=np.int32)[:, None]+residues)
                block = block[(block > 251) & (block <= END-12*d)]
                for good in filters:
                    block = block[good[block % len(good)]]
                starts.extend(map(int, block))
        for a in starts:
            if all(fmpz(a+i*d).is_prime() for i in range(13)):
                found.add((a, d))
    return found


def divisors():
    # For odd prime q dividing C^(2^21)+1, q=1+2^22 k. These q can never
    # equal a prime <=13, so their gap in k has to be a multiple of 15015.
    unit = 1 << 22
    high = ((1 << 42)-2)//unit
    candidates = np.fromiter((is_prime(1+unit*k) for k in range(high+1)),
                             dtype=np.uint8, count=high+1)
    exact = progression_primes(unit, (1 << 42)-1)
    assert np.array_equal(1+unit*np.flatnonzero(candidates), exact)
    bits = int.from_bytes(np.packbits(candidates, bitorder="little"), "little")
    counts = Counter()
    gaps = range(15015, (high-1)//12+1, 15015)
    for step in gaps:
        run = bits
        for length in range(2, 14):
            run &= bits >> ((length-1)*step)
            counts[length] += run.bit_count()
        assert run == windows(bits, step)
        for k in indices(run):
            line = [1+unit*(k+i*step) for i in range(13)]
            assert all(fmpz(q).is_prime() for q in line)
            print("Divisor-prime line", line)
    assert bits.bit_count() == 74_910 and len(gaps) == 5
    assert counts[7] == 1 and not any(counts[n] for n in range(8, 14))
    print("Divisor prime count, gaps, windows per length", bits.bit_count(), len(gaps), dict(counts))


def main():
    ctx.threads = 1
    verify()
    t = process_time()
    found = packed()
    u = process_time()
    assert screened() == found
    v = process_time()
    assert (START, GAP) in found and min(d for a, d in found) == GAP
    assert sum(d == GAP for a, d in found) == 1
    census = sorted((a+12*d, a, d) for a, d in found)
    for last, a, d in census:
        assert all(least_factor(a+i*d) == a+i*d for i in range(13))
        print("End, first, step", last, a, d)
    print("Count, ending earlier, equal end", len(found), sum(e<END for e, *_ in census),
          sum(e==END for e, *_ in census))
    check_twelve()
    divisors()
    print("CPU seconds, packed, screened, remaining", u-t, v-u, process_time()-v)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable independent checks")
    main()
