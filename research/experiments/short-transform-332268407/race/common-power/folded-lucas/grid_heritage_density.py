"""Compress a trial screen by combining a high power with a Legendre system."""

from math import isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import gcd, legendre, powmod, primorial

from grid_public_carryover import error
from grid_strip_holdout import small_primes

D = 1 << 21
P = (1 << 19) - 1
FIRST = 41_974_809
STOP = FIRST + (1 << 23)
LIMIT = 1 << 32


def candidates(degree, upper):
    return [q for q in range(2*degree+1, upper+1, 2*degree) if fmpz(q).is_prime()]


def solve(degree, mersenne, primes, free_bits):
    """Solve one sign per eligible q. Enumerate the requested nullspace."""
    def code(x):
        return sum((legendre(x, q) == -1) << i for i, q in enumerate(primes))

    target = code(mersenne)
    for i, q in enumerate(primes):
        assert mersenne % q and q % (2*degree) == 1
        target ^= int((q-1)//(2*degree) % 2 == 0) << i
    basis = {}
    kernel = []
    selected = 0
    pool = [p for p in small_primes(1000) if p > 3 and p != mersenne and p not in primes]
    for i, p in enumerate(pool):
        row, mask = code(p), 1 << i
        while row and row.bit_length() in basis:
            old, combination = basis[row.bit_length()]
            row ^= old
            mask ^= combination
        if row:
            basis[row.bit_length()] = row, mask
        elif len(kernel) < free_bits:
            kernel.append(mask)
        if len(kernel) == free_bits and len(basis) == len(primes):
            break
    assert len(kernel) == free_bits and len(basis) == len(primes)
    while target:
        row, mask = basis[target.bit_length()]
        selected ^= mask
        target ^= row
    def product(mask):
        return prod(p for i, p in enumerate(pool) if mask >> i & 1)

    choices = [product(selected)]
    for mask in kernel:
        # XOR the prime supports by cancelling their common factors twice.
        toggle = product(mask)
        choices += [u*toggle//int(gcd(u, toggle))**2 for u in choices]
    k = min(choices)
    for q in primes:
        assert pow(k*mersenne, (q-1)//2, q) != pow(-1, (q-1)//(2*degree), q)
    return k


def active(w, q):
    return legendre(w, q) == (-1)**((q-1)//(2*D))


def orbit(w, q, live):
    """Enumerate the 2D roots as products of two short geometric sequences."""
    j = (q-1)//(2*D)
    base = 2
    while legendre(base, q) != -1:
        base += 1
    step = pow(base, j, q)
    assert pow(step, D, q) == q-1
    root = fmpz(-pow(w, -D, q) % q)
    for _ in range((2*D).bit_length()-1):
        root = root.sqrtmod(q)
    root = int(root)
    assert pow(w*root*root, D, q) == q-1
    size = isqrt(2*D)
    assert size*size == 2*D and q < 2**32
    left = np.empty(size, dtype=np.uint64)
    right = np.empty_like(left)
    jump = pow(step, size, q)
    a, b = root, 1
    for i in range(size):
        left[i], right[i] = a, b
        a, b = a*step % q, b*jump % q
    count = 0
    for start in range(0, size, 64):
        residues = left[start:start+64, None]*right % q
        hit = residues[(residues >= FIRST) & (residues < STOP)] - FIRST
        live[hit] = False
        count += len(hit)
    return count


def exact_panel(w, eligible):
    start = process_time()
    live = np.ones(STOP-FIRST, dtype=bool)
    strikes = [(q, orbit(w, q, live)) for q in eligible if active(w, q)]
    assert len(strikes) == 30 and sum(c for q, c in strikes) == 355_150
    assert live.sum() == 8_040_537
    print("Active q, first hit count, all incidences, remaining, CPU seconds",
          len(strikes), strikes[0], sum(c for q, c in strikes), int(live.sum()),
          round(process_time()-start, 6))
    # A second approach applies repeated squaring to a uniform subsample.
    t = np.arange(FIRST, STOP, 1024, dtype=np.uint64)
    kept = np.ones(len(t), dtype=bool)
    for q in eligible:
        values = (t*t % q)*(w % q) % q
        for _ in range(21):
            values = values*values % q
        kept &= values != q-1
    assert np.array_equal(kept, live[::1024])
    print("Independent sample", len(t), int(kept.sum()))


def ordinary_survival(cutoff):
    """Outward bounds for the old four-root screen above 2^27."""
    odd = [(p, (p*p-1)//8) for p in small_primes(isqrt(cutoff)) if p != 2]
    step = 1 << 22
    width = 1 << 15
    lo = hi = arb(1)
    for start in range(1 << 24, cutoff//8, step):
        stop = min(start+step, cutoff//8)
        flags = np.ones(stop-start, dtype=bool)
        for p, square in odd:
            if square >= stop:
                break
            offset = square-start
            flags[offset if offset >= 0 else offset % p::p] = False
        for i in range(0, len(flags), width):
            count = int(flags[i:i+width].sum())
            first = 8*(start+i)+1
            last = first + 8*(width-1)
            lo *= (1-arb(4)/first)**count
            hi *= (1-arb(4)/last)**count
    return lo, hi


def check_witness(n, w, degree, z, factors):
    y = powmod(z, w**(degree//2-1), n)
    if powmod(y, w, n) != 1:
        return False
    return gcd(n, prod(powmod(y, w//p, n)-1 for p in factors)) == 1


def reduced():
    degree = 8
    p = 31
    qs = candidates(degree, 500)[:10]
    k = solve(degree, p, qs, 0)
    screens = [primorial(qs[-1]), primorial(65536)]
    for multiplier in (1, solve(degree, p, qs[:1], 0), k):
        w = multiplier*p
        assert w.bit_length() <= 56
        w <<= 57 - w.bit_length()
        factors = [int(q) for q, _ in fmpz(w).factor()]
        start = process_time()
        counts = [0, 0]
        hits = tries = 0
        for t in range(4096, 8192):
            assert w > t**4
            n = 1 + (w*t*t)**degree
            for i, screen in enumerate(screens):
                if gcd(n, screen) != 1:
                    break
                counts[i] += 1
            else:
                if not fmpz(n).is_probable_prime():
                    continue
                for base in range(2, 500):
                    tries += 1
                    z = powmod(base, (n-1)//w**(degree//2), n)
                    if check_witness(n, w, degree, z, factors):
                        assert not check_witness(n, w, degree, z*z % n, factors)
                        hits += 1
                        break
                else:
                    raise AssertionError("No witness in the reduced search")
        print("Reduced K, W, cutoff, survivors, certified primes, seeds, CPU seconds",
              multiplier, w, qs[-1], counts, hits, tries, round(process_time()-start, 6))


def replay():
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    assert fmpz(P).is_prime()
    eligible = candidates(D, LIMIT)
    k = solve(D, P, eligible[:41], 18)
    w = (P*k) << 7
    assert w == 273_992_304_024_574_539_740_328_983_693_440
    assert w > (STOP-1)**4
    assert len(eligible) == 96 and eligible[41] == 2_168_455_169
    assert all(not active(w, q) for q in eligible[:41]) and active(w, eligible[41])
    print("Coefficient setup CPU seconds", round(process_time()-start, 6))
    factors = [int(q) for q, _ in fmpz(w).factor()]
    print("Prime divisors of W, success on random unit", factors,
          prod(1-arb(1)/q for q in factors).str(12))
    for t in (FIRST, STOP-1):
        x = w*t*t
        assert x.bit_length() == 159
        digits = D*arb(x).log()/arb(10).log()
        assert digits > 100_000_000 and digits + arb(2)**-100 < 100_331_881
        print("Endpoints, decimal log, producer and verifier exponent bits",
              t, digits.str(18),
              (D*arb(x).log()-D//2*arb(w).log())/arb(2).log(),
              (D//2-1)*arb(w).log()/arb(2).log())
    exact_panel(w, eligible)
    prob = prod(1-arb(2*D)/q for q in eligible if active(w, q))
    lo, hi = ordinary_survival(LIMIT)
    print("New and ordinary extension through 2^32, ratio bounds",
          prob.str(12), lo.str(12), hi.str(12), (prob/hi).str(12), (prob/lo).str(12))
    after = [q for q in candidates(D, 1 << 40) if q > LIMIT and active(w, q)]
    held = prod(1-arb(2*D)/q for q in after)
    deviation = error(32*arb(2).log()) + error(40*arb(2).log())
    ratio = held*40/32
    print("Active beyond 2^32 through 2^40, additional survival", len(after), held.str(12))
    print("Uniform-residue comparison bounds", (ratio*(-deviation).exp()).str(12),
          (ratio*deviation.exp()).str(12))
    reduced()
    print("Replay CPU seconds", round(process_time()-start, 6))


if __name__ == "__main__":
    replay()
