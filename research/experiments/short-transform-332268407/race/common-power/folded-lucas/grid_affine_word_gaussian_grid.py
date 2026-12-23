"""Sieve a common Gaussian parent under all four axis rotations."""
from ctypes import CDLL, c_int, c_size_t, c_uint64, c_void_p
from hashlib import sha256
from math import exp, expm1, gcd, log, log1p
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_affine_word_gaussian import FIRST, digit_count
from grid_affine_word_shifts import SIZE, YEAR, RATE
from grid_strip_holdout import small_primes


A, B = 90_107_176_919_498_753, 1 << 55
PARENT = A*A+B*B
START = FIRST+2
COLUMNS = 1 << 23
BITS = 18


def sign(h):
    return 1 if h % 4 >= 2 else -1


def controls():
    """Check all signs and swaps with smaller parent coordinates."""
    count = primes = nonprimitive = 0
    for a in range(3, 84, 10):
        for b in range(8, 89, 10):
            for h in range((a*a+b*b).bit_length(), 28):
                x = sign(h) << h
                for r, s in ((a, b), (b, a)):
                    u, v = 1+r*x, s*x
                    n = u*u+v*v
                    base = u+2*v
                    prime = bool(fmpz(n).is_prime())
                    assert n % 5 and ((2-u)**2+v*v) % 5 == 0
                    assert (base % 5) in (2, 3)
                    assert prime == (pow(base, (n-1)//2, n) == n-1)
                    if gcd(u, v) == 1:
                        image = -u*pow(v, -1, n) % n
                        assert (image*image+1) % n == 0
                        assert prime == (pow(2-image, (n-1)//2, n) == n-1)
                    else:
                        assert not prime
                        nonprimitive += 1
                    primes += prime
                    count += 1
    print("Reduced labels, primes, nonprimitive", count, primes, nonprimitive)


def periodic_rows():
    primes = np.fromiter(small_primes(1 << BITS), dtype=np.uint32)
    table = np.zeros((len(primes), 17), dtype=np.uint32)
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as temp:
        target = Path(temp)/"rotations.so"
        run(["rtk", "proxy", "clang++", "-Wall", "-Wextra", "-Werror", "-O3",
             "-std=c++17", "-shared", "-fPIC", str(source), "-o", str(target)], check=True)
        library = CDLL(str(target))
        sieve = library.gaussian_rows
        sieve.argtypes = [c_void_p, c_size_t, c_uint64, c_void_p]
        sieve.restype = c_int
        assert sieve(primes.ctypes.data, len(primes), START, table.ctypes.data) == 0
        library.shared_columns.argtypes = [c_uint64, c_uint64]
        library.shared_columns.restype = c_uint64
        common = library.shared_columns(START, 4*COLUMNS)
        assert common == 0
        print("Equal-shift collisions at remaining prime", common)
        q = 792_879_992_677
        assert A-B == 68_205*q and fmpz(q).is_prime()
    return primes.tolist(), table.tolist()


def verify(primes, table):
    """Check each period, each divisor, and the number of reachable roots."""
    small = list(small_primes(1 << ((BITS+1)//2)))
    checks = 0
    for p, row in zip(primes, table, strict=True):
        period = row[0]
        if p == 2 or (p % 4 == 3 and A % p):
            assert not any(row)
            continue
        assert period and (p-1) % period == 0 and pow(16, period, p) == 1
        left = period
        for q in small:
            if q*q > left:
                break
            if left % q == 0:
                assert pow(16, period//q, p) != 1
                while left % q == 0:
                    left //= q
        if left > 1:
            assert pow(16, period//left, p) != 1
        root = int(fmpz(-1).sqrtmod(p)) if p % 4 == 1 else None
        inv = pow(PARENT, -1, p)
        for branch in range(8):
            h = START+branch//2
            r = sign(h)*(B if branch % 2 else A)
            s = A if branch % 2 else B
            if root is None:
                roots = set() if s % p else {-r*inv % p}
            else:
                roots = {(-r+sign*s*root)*inv % p for sign in (-1, 1)}
            reachable = {x for x in roots if pow(x, period, p) == pow(2, h*period, p)}
            hits = [v-1 for v in row[1+2*branch:3+2*branch] if v]
            assert len(hits) == len(reachable)
            assert all(0 <= j < period for j in hits)
            observed = {pow(2, h+4*j, p) for j in hits}
            assert observed == reachable
            assert all(((1+r*x)**2+(s*x)**2) % p == 0 for x in observed)
            checks += len(hits)
    print("Primes, cycles, recurrence steps, verified progressions",
          len(primes), sum(row[0] != 0 for row in table), sum(row[0] for row in table), checks)


def screen(primes, table):
    flags = np.full(COLUMNS, 255, dtype=np.uint8)
    previous = 0
    for bits in (8, 12, 16, BITS):
        end = int(np.searchsorted(primes, 1 << bits))
        for row in table[previous:end]:
            for index, pos in enumerate(row[1:]):
                if pos:
                    flags[pos-1::row[0]] &= 255 ^ (1 << (index//2))
        counts = [int(np.count_nonzero(flags & (1 << i))) for i in range(8)]
        print("Trial bits, survivors by track, total", bits, *counts, sum(counts))
        if bits == 16:
            previous_mask = flags.copy()
        previous = end
    assert previous == len(primes)
    digest = sha256(flags).hexdigest()
    assert digest == "faa4de82c1c2559a021495013fb9538b5bbbc5de2279bc0630d4aa14957cf6d1"
    print("Column mask SHA-256", digest)
    paired = expected = 0.
    for bit in (0, 2, 4, 6):
        pair = 3 << bit
        both = (previous_mask & pair) == pair
        final = flags[both]
        count = len(final)
        left = np.count_nonzero(final & (1 << bit))
        right = np.count_nonzero(final & (2 << bit))
        paired += np.count_nonzero((final & pair) == pair)
        expected += left*right/count
    print("Paired survivors, independent expectation", int(paired), expected)
    return flags


def model(primes, flags):
    """Illustrative independent probabilities conditional on a generic rough tail."""
    correction = exp(-sum(log1p(-1/p) for p in primes))
    volume = np.zeros(8)
    total = 0
    cost = np.zeros(2)
    half = None
    chunk = 1 << 16
    # Within h, use the smaller signed real coordinate first.
    branch_ids = np.array([0, 1, 3, 2, 5, 4, 6, 7])
    order = (1 << branch_ids).astype(np.uint8)
    for start in range(0, len(flags), chunk):
        index = np.flatnonzero(flags[start:start+chunk, None] & order)
        branch = branch_ids[index % 8]
        h = START+4*(start+index//8)+branch//2
        ell = 2*h+PARENT.bit_length()
        exposure = -np.log1p(-correction/(log(PARENT)+2*h*log(2)))
        per_label = (ell-2).astype(np.float64)
        packed = per_label*((ell+7)//8)
        previous = volume.sum()
        volume += np.bincount(branch, weights=exposure, minlength=8)
        if start == 0:
            for i in range(8):
                print("Branch and first survivors", i, h[branch == i][:4])
            for width in (32*SIZE, (ell+7)//8):
                elapsed = np.cumsum(per_label*width)/(RATE*YEAR)
                fit = int(np.searchsorted(elapsed, 1, side="right"))
                print("Model tests, days, annual chance", fit, elapsed[fit-1]*365.25,
                      -expm1(-exposure[:fit].sum()))
        if half is None and volume.sum() >= log(2):
            i = int(np.searchsorted(np.cumsum(exposure), log(2)-previous))
            before = previous+exposure[:i].sum()
            assert before < log(2) <= before+exposure[i]
            half = total+i+1
            work = cost+np.array([packed[:i+1].sum(), per_label[:i+1].sum()*32*SIZE])
            print("Rank, h, branch, boundary", half, h[i], branch[i], before, before+exposure[i])
            print("Median device-years, packed writes and fixed-width reference", work/(RATE*YEAR))
        total += len(h)
        cost += [packed.sum(), per_label.sum()*32*SIZE]
    print("Factor, ranked, per-branch chances, total chance",
          correction, total, -np.expm1(-volume), -expm1(-volume.sum()))


def main():
    assert fmpz(PARENT).is_prime() and PARENT.bit_length() == 113
    assert A % 5 == B % 5 == 3
    q = 192_126_176_800_637
    assert A == 7*67*q and fmpz(q).is_prime()
    assert q-1 == 4*13**2*14813*19186547
    for prime in (2, 13, 14813, 19186547):
        assert fmpz(prime).is_prime() and pow(2, (q-1)//prime, q) != 1
    controls()
    end = START+4*COLUMNS-1
    assert q-1 > 2*(end+55)
    assert all(digit_count(PARENT-1, h) == digit_count(PARENT, h) for h in (START, end))
    print("Shifts and digit bounds", START, end,
          digit_count(PARENT-1, START), digit_count(PARENT, end))
    primes, table = periodic_rows()
    verify(primes, table)
    flags = screen(primes, table)
    model(primes, flags)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    main()
    print("Replay CPU seconds", round(process_time()-started, 3))
