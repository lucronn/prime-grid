"""Check the Gaussian Mersenne divisor rule and measure the saved tests."""
from hashlib import sha256
from math import ceil, exp, expm1, isqrt, log, log10
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz

FIRST = ceil(99_999_999 / log10(2))
STOP = 450_000_000
BLOCK = 1 << 20
YEAR = 365 * 86400
DIGEST = "0b5531b12679f91585fce34dcda1dcc059c10ae078161ff01ae79fdd3326668d"


def sign(p):
    return 1 if p % 8 in (1, 7) else -1


def controls():
    primes = []
    for p in range(5, 520, 2):
        m, e = (p+1)//2, sign(p)
        n = (1 << p) - e*(1 << m) + 1
        root = (-1)**m * e * ((1 << m) - e)
        a = 2 + root
        assert n * ((1 << p) + e*(1 << m) + 1) == (1 << (2*p)) + 1
        assert root*root + 1 == 2*n and pow(1+root, p, n) == 1
        assert a % 40 in (11, 17) and fmpz(a).jacobi(n) == -1
        prime = bool(fmpz(n).is_prime())
        if prime:
            primes.append(p)
        assert (pow(a, (n-1)//2, n) == n-1) == prime
        if p >= 7:
            assert (pow(a, (n-1)//4, n) == -root % n) == prime
        if p <= 41:
            assert all(n % d for d in range(3, isqrt(n)+1, 2)) == prime

        # Cross-check the projective recurrence on small inputs only.
        t = {1: a, 5: a, 7: 5, 3: 3-root}[p % 8]
        assert fmpz(t).jacobi(n) == fmpz(t*t-1).jacobi(n) == -1
        x, z = t, 1
        for _ in range(p-1):
            u, v = pow(x+root*z, 2, n), pow(x-root*z, 2, n)
            x, z = (u+v) % n, (u-v) % n
        assert (x == 0) == prime
    print("Odd exponents checked", len(range(5, 520, 2)), "prime cases", primes)


def prime_lists():
    """Sieve odd p, 4p+1 and 8p+1 in the same index coordinates."""
    divs = [r for r in range(3, isqrt(8*STOP+1)+1, 2) if fmpz(r).is_prime()]
    inverses = {k: [(r, pow(8*k, -1, r)) for r in divs if r*r <= 4*k*STOP+1]
                for k in (1, 2)}
    blocks = {k: [] for k in (0, 1, 2)}
    assert FIRST == 332_192_807 and 8*STOP+1 < 2**32
    for first in range(FIRST, STOP, 2*BLOCK):
        live = np.ones(min(BLOCK, (STOP-first+1)//2), dtype=bool)
        for r in divs:
            if r*r >= STOP:
                break
            live[(-first*((r+1)//2)) % r::r] = False
        blocks[0].append((first + 2*np.flatnonzero(live)).astype(np.uint32))
        for k in (1, 2):
            both = live.copy()
            for r, inverse in inverses[k]:
                both[(-(4*k*first+1)*inverse) % r::r] = False
            blocks[k].append((first + 2*np.flatnonzero(both)).astype(np.uint32))
    return tuple(np.concatenate(blocks[k]) for k in (0, 1, 2))


def lattice(pairs):
    """Enumerate A^2+B^2 in the annulus once for each eligible q=4p+1."""
    addresses = (pairs-FIRST)//2
    flags = np.zeros((STOP-FIRST+1)//2, dtype=np.uint8)
    flags[addresses] = 1
    low, high = 4*FIRST+1, 4*(STOP-1)+1
    radius = isqrt(high)
    for a in range(-radius + (radius+3) % 4, radius+1, 4):
        lower = isqrt(max(0, low-a*a-1)) + 1
        lower += (2-lower) % 4
        upper = isqrt(high-a*a)
        if lower > upper:
            continue
        b = np.arange(lower, upper+1, 4, dtype=np.int64)
        j = (a*a+b*b-low)//8
        keep = flags[j] != 0
        j, b = j[keep], b[keep]
        assert (flags[j] == 1).all()
        accept = ((a-5-b) % 16 == 0) | ((a-5+b) % 16 == 0)
        flags[j] = 2 + accept
    assert (flags[addresses] >= 2).all()
    return flags[addresses] == 3


def one_power(pairs, k):
    # 2G = (2^m - sign)^2 + 1. All reduced products fit in uint64.
    p = pairs.astype(np.uint64)
    q, m = 4*k*p+1, (p+1)//2
    x = np.ones_like(p)
    for bit in range(int(m.max()).bit_length()-1, -1, -1):
        x = (x*x % q) << ((m >> bit) & 1)
        x -= q * (x >= q)
    positive = (p % 8 == 1) | (p % 8 == 7)
    v = x + 1 - 2*positive.astype(np.uint64)
    return (v*v+1) % q == 0


def direct(p, k):
    q = 4*k*p+1
    return (pow(2, p, q) + 1 - sign(p)*pow(2, (p+1)//2, q)) % q


def grid_wheel(primes):
    """Check only the divisors allowed by the viewer's 30,030 spacing."""
    period = 30_030
    r = np.arange(period, dtype=np.int64)
    reduced = np.gcd(r, period) == 1
    possible = reduced & (np.gcd(4*(r % 3)*r+1, period) == 1)
    assert reduced.sum() == 5760 and possible.sum() == 2970
    live = possible[primes % period]
    assert live.sum() == 3_071_272
    print("Wheel checks", live.sum(), "of", 2*len(primes))
    keep = np.ones_like(live)
    for start in range(0, len(primes), BLOCK):
        stop = start + BLOCK
        indices = start + np.flatnonzero(live[start:stop])
        p = primes[indices]
        keep[indices] = ~one_power(p, p % 3)
    return keep


def check_all(mask):
    """Rebuild p on consecutive integers. Directly test one modulus per p."""
    divisors = [r for r in range(2, isqrt(STOP)+1) if fmpz(r).is_prime()]
    offset = 0
    for base in range(FIRST, STOP, 1_000_000):
        flags = np.ones(min(1_000_000, STOP-base), dtype=bool)
        for r in divisors:
            flags[-base % r::r] = False
        p = (base + np.flatnonzero(flags)).astype(np.uint64)
        # Of 4p+1 and 8p+1, the other is always a multiple of 3.
        q = 4*(p % 3)*p + 1
        exponent = (p-1)//2
        power = np.full_like(p, 2)
        y = np.ones_like(p)
        while np.any(exponent):
            y = np.where(exponent & 1, power*y % q, y)
            exponent //= 2
            power = power*power % q
        # G = 1 + 2y(y - sign), y = 2^((p-1)/2).
        other = np.where((p % 8 == 1) | (p % 8 == 7), y-1, y+1)
        residue = ((2*y % q)*other + 1) % q
        assert np.array_equal(mask[offset:offset+len(p)], residue != 0)
        offset += len(p)
    assert offset == len(mask)


def model(remaining):
    # Generic rough-integer heuristic. Each surviving p has no divisor <= 8p+1.
    total_hazard, steps, trials = 0., 0, 0
    crossed = False
    for i in range(0, len(remaining), BLOCK):
        p = remaining[i:i+BLOCK].astype(np.int64)
        prob = exp(np.euler_gamma)*np.log2(8*p+1)/p
        hazard = -np.log1p(-prob)
        if not crossed and total_hazard + hazard.sum() >= log(2):
            count = np.searchsorted(hazard.cumsum(), log(2)-total_hazard) + 1
            budget = YEAR/(trials+count)
            cost = steps + (p[:count]-2).sum()
            print("Heuristic 50% tests, seconds/test, squarings", trials+count, budget, cost)
            crossed = True
        total_hazard += hazard.sum()
        trials += len(p)
        steps += (p-2).sum()
    print("Heuristic chance across survivors", -expm1(-total_hazard))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the mask replay")
    ctx.threads = 1
    start = process_time()
    controls()
    assert 569 == 8*71+1 == 13**2+20**2 and direct(71, 2) == 174
    before = process_time()
    primes, first, second = prime_lists()
    assert len(primes) == 5_956_057 and primes[0] == 332_192_831
    print("Sieve CPU seconds", process_time()-before, "total", len(primes), "first", primes[0])
    mask = np.ones(len(primes), dtype=bool)
    for k, pairs in enumerate((first, second), 1):
        before = process_time()
        hits = one_power(pairs, k)
        print("k", k, "pairs", len(pairs), "vector CPU seconds", process_time()-before)
        if k == 1:
            before = process_time()
            assert np.array_equal(lattice(pairs), hits)
            print("Lattice CPU seconds", process_time()-before)
        before = process_time()
        check = np.fromiter((direct(int(p), k) == 0 for p in pairs), bool, len(pairs))
        assert np.array_equal(check, hits)
        print("Two-power CPU seconds", process_time()-before)
        removed = pairs[hits]
        indices = np.searchsorted(primes, removed)
        assert np.array_equal(primes[indices], removed)
        print("Divisors", len(removed), "new", mask[indices].sum(), "examples", removed[:3])
        mask[indices] = False
    before = process_time()
    assert np.array_equal(grid_wheel(primes), mask)
    print("Wheel CPU seconds including powers, given p", process_time()-before)
    check_all(mask)
    survivors = primes[mask]
    packed = np.packbits(mask, bitorder="little").tobytes()
    assert len(survivors) == 5_680_249 and sha256(packed).hexdigest() == DIGEST
    print("Remaining", len(survivors), "SHA-256", sha256(packed).hexdigest())
    print("Test count ratio", len(primes)/len(survivors))
    model(survivors)
    saved = Path(__file__).with_suffix(".bits")
    if saved.exists():
        assert saved.read_bytes() == packed
    else:
        with TemporaryDirectory(dir=saved.parent) as folder:
            temporary = Path(folder)/saved.name
            temporary.write_bytes(packed)
            saved.hardlink_to(temporary)
    print("Total CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
