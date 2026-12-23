"""Screen the bounded bases of Phi_(6t)(B) without forming prize-size labels."""
from math import exp, gcd, isqrt, log, log1p, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_strip_holdout import small_primes


T = 1 << 23
FIELD = (1 << 64) - (1 << 32) + 1
FIRST = 912_987
LAST = 1_210_784
SCREEN = 1 << 32


def check_range():
    log_ten = arb(10).log()
    threshold = (100_000_000*log_ten/(2*T)).exp()
    assert FIRST-1 < threshold < FIRST
    for b, digits in ((FIRST, 100_000_002), (LAST, 102_056_924)):
        maximum = 2*T*arb(b).log()
        assert (digits-1)*log_ten < maximum-arb(2).log()
        assert maximum < digits*log_ten
    guard = isqrt((FIELD-1)//(6*T))
    assert guard == 605_395 and LAST == 2*(guard-3)
    assert 6*T*guard**2 < FIELD <= 6*T*(guard+1)**2
    print("Threshold, guard, first, last, count", threshold.str(20), guard,
          FIRST, LAST, LAST-FIRST+1)


def split_primes(t, after, through):
    """A prime divisor must have B of exact order 6t."""
    assert t >= 2 and t & (t-1) == 0
    stride = 6*t
    for j in range((after-1)//stride+1, (through-1)//stride+1):
        p = stride*j+1
        if fmpz(p).is_prime():
            yield p


def screen(bases, t, through):
    """Return the first split prime striking each base, or zero for survivors."""
    assert through <= SCREEN
    first_hit = np.zeros(len(bases), dtype=np.uint64)
    for p in split_primes(t, 1, through):
        residues = bases.astype(np.uint64) % p
        for _ in range(t.bit_length()-1):
            residues *= residues
            residues %= p
        hit = (residues*residues+1) % p == residues
        first_hit[hit & (first_hit == 0)] = p
    return first_hit


def witness_table(bases, t):
    """First small odd prime a with Jacobi(a/n) = -1, by reciprocity."""
    witnesses = np.zeros(len(bases), dtype=np.int64)
    for a in small_primes(127):
        if a == 2:
            continue
        pending = np.flatnonzero(witnesses == 0)
        if not len(pending):
            break
        good = np.zeros(a, dtype=bool)
        for residue in range(a):
            y = pow(residue, t, a)
            good[residue] = pow(y*y-y+1, (a-1)//2, a) == a-1
        witnesses[pending[good[bases[pending] % a]]] = a
    assert np.all(witnesses)
    return witnesses


def screened_bases():
    """Ascending two-column array of (B, first Euler witness suggestion)."""
    bases = np.arange(FIRST, LAST+1, dtype=np.int64)
    keep = bases[screen(bases, T, SCREEN) == 0]
    return np.column_stack((keep, witness_table(keep, T)))


def base_parts(b):
    """Return the prime powers of the small, public input B."""
    parts = {}
    for p in small_primes(isqrt(b)):
        if p*p > b:
            break
        if b % p:
            continue
        parts[p] = 1
        while b % p == 0:
            parts[p] *= p
            b //= p
    if b > 1:
        parts[b] = b
    return parts


def full_screen():
    bases = np.arange(FIRST, LAST+1, dtype=np.int64)
    struck = screen(bases, T, SCREEN)
    primes = list(split_primes(T, 1, SCREEN))
    assert len(primes) == 10 and primes[0] == 754_974_721
    for b, p in zip(bases[struck > 0].tolist(), struck[struck > 0].tolist()):
        assert pow(b, 3*T, p) == p-1 and pow(b, T, p) != p-1
    print("Split primes and first strikes",
          [(p, int(np.count_nonzero(struck == p))) for p in primes])
    keep = bases[struck == 0]
    for b in keep[::1024].tolist():
        assert all((pow(b, 2*T, p)-pow(b, T, p)+1) % p != 0 for p in primes)
    assert len(keep) == 270_821
    forced_powers = {u**p for p in small_primes(20) if p >= 5
                     for u in range(2, 17) if FIRST <= u**p <= LAST}
    assert 17**5 > LAST and 2**21 > LAST and forced_powers == {1 << 20}
    assert struck[(1 << 20)-FIRST] == 2_013_265_921
    witnesses = witness_table(keep, T)
    assert witnesses.max() == 79 and np.count_nonzero(witnesses == 7) == 154_783
    assert keep[0] == FIRST and witnesses[0] == 7
    print("Survivors, first base and witness, base parts", len(keep), keep[0],
          witnesses[0], base_parts(int(keep[0])))
    # For this interval U = largest power of two dividing B works iff U >= 2^14.
    assert (1 << 13)**3 < FIRST**2 and (1 << 14)**3 > LAST**2
    direct = keep % (1 << 14) == 0
    assert direct.sum() == 16
    direct_pairs = list(zip(keep[direct].tolist(), witnesses[direct].tolist(), strict=True))
    assert direct_pairs[0] == (917504, 11)
    print("Euler-only (base, witness)", direct_pairs)
    return keep


def heuristic(keep):
    """Truncated local-density model conditional on the exact 32-bit screen."""
    log_sizes = 2*T*np.log(keep.astype(np.float64))
    correction = 1.
    previous = SCREEN
    print("Cutoff bits, additional primes, reciprocal mean rate, expected hits, chance")
    for bits in (32, 36, 40, 44):
        primes = list(split_primes(T, previous, 1 << bits))
        correction *= prod(1-2*T/p for p in primes)
        previous = 1 << bits
        mertens = exp(0.5772156649015329)*bits*log(2)
        rates = mertens*correction/log_sizes
        chance = 1-exp(float(np.log1p(-rates).sum()))
        print(bits, len(primes), round(1/rates.mean(), 3),
              round(rates.sum(), 9), round(chance, 9))
    print("Equivalent independent tests at final modeled mean for 50%",
          log(0.5)/log1p(-float(rates.mean())))


def reduced():
    """Exercise shared powers and check Pocklington separately at every prime."""
    t = 4
    bases = np.arange(2, 256, dtype=np.int64)
    hits = screen(bases, t, 128)
    trial_product = prod(small_primes(128))
    witnesses = witness_table(bases, t)
    screened = primes = singles = partial = euler_only = 0
    for b, hit, a in zip(bases.tolist(), hits.tolist(), witnesses.tolist(), strict=True):
        y = b**t
        n = y*y-y+1
        assert 128 < n < 1 << 64
        assert bool(hit) == (gcd(n, trial_product) != 1)
        screened += not hit
        assert pow(n, (a-1)//2, a) == a-1
        prime = bool(fmpz(n).is_prime())
        parts = base_parts(b)
        assert prod(parts.values()) == b
        z = pow(a, b**(t-1)*(y-1)//2, n)
        assert pow(z, b, n) == pow(a, (n-1)//2, n)
        if pow(z, b, n) != n-1:
            assert not prime
            continue
        # The first Euler witness already supplies the 2-part.
        proved = {2: a} if 2 in parts else {}
        two = parts.get(2, 1)
        euler_only += two**3 > b*b
        for p in parts:
            if p != 2 and gcd(pow(z, 2*b//p, n)-1, n) == 1:
                proved[p] = a
        singles += len(proved) == len(parts)
        u = prod(parts[p] for p in proved)
        partial += u**3 > b*b
        if u**3 > b*b:
            assert prime
        # Fill any missing orders, then check the original certificate equations.
        for p in parts.keys()-proved.keys():
            for other in range(2, 128):
                value = pow(other, (n-1)//p, n)
                if pow(value, p, n) == 1 and gcd(value-1, n) == 1:
                    proved[p] = other
                    break
        assert (len(proved) == len(parts)) == prime
        for p, witness in proved.items():
            assert pow(witness, n-1, n) == 1
            assert gcd(pow(witness, (n-1)//p, n)-1, n) == 1
        if b == 10:
            assert z == 1_000_000 and proved == {2: 7, 5: 2}
        primes += prime
    assert (screened, primes, singles, partial, euler_only) == (207, 65, 57, 62, 2)
    print("Reduced inputs, survivors, primes, one-witness Pocklington, partial, Euler-only",
          len(bases), screened, primes, singles, partial, euler_only)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    started = process_time()
    check_range()
    survivors = full_screen()
    heuristic(survivors)
    reduced()
    print("CPU seconds", round(process_time()-started, 3))
