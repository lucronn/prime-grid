"""An exact elliptic test on all positions of the packed square-plus-one grid."""
from hashlib import sha256
from math import gcd, isqrt, prod
from statistics import median
from time import process_time, process_time_ns

import numpy as np
from flint import ctx, fmpz
from gmpy2 import mpz

from grid_axis_packed import (CUTOFF, DEPTH, N, OFF, choices, decode, extract,
                              multiplier, prefix_bounds, wheel)
from grid_gaussian_shared import double, recurrence, start
from grid_strip_holdout import small_primes


def seed(p):
    """Find u/v with u+v=p and prescribed square classes at prime labels."""
    def square_class(n):
        for r in small_primes(n):
            if r % 4 == 3:
                while n % (r*r) == 0:
                    n //= r*r
                if n % r == 0:
                    return False
        return True

    for u in range(3, p, 3):
        v = p-u
        if all(square_class(t) for t in (u//3, v, abs(u-v))):
            return u, v
    return None


def products(weights, off, p):
    values = np.array([1], dtype=np.int64)
    for on in weights:
        values = np.concatenate((values*(off % p), values*int(on % p))) % p
    return values


def mask(p, f, s, weights):
    """Join short half-lists through a p by p table, eight bits per output byte."""
    low = products(weights[:11], OFF, p)
    high = products(weights[11:], OFF, p)
    squares = {x*x % p for x in range(p)}
    scale = int(f % p)*pow(2, s, p) % p
    flags = np.array([(1+(scale*t)**2) % p not in squares for t in range(p)])
    r = np.arange(p)
    table = flags[np.outer(r, r) % p]
    blocks = np.packbits(table[:, low], axis=1, bitorder="little")
    return int.from_bytes(blocks[high].tobytes(), "little")


def cover(f, s, weights):
    """Assign each label to a seed using an inert prime with negative character."""
    pool = {}
    for p in small_primes(300):
        if p > 3 and p % 4 == 3 and seed(p):
            pool[p] = mask(p, f, s, weights)
    uncovered = (1 << (1 << DEPTH))-1
    groups = []
    while uncovered and pool:
        p = max(pool, key=lambda r: (pool[r] & uncovered).bit_count())
        selected = pool.pop(p) & uncovered
        if not selected:
            break
        groups.append((p, selected))
        uncovered ^= selected
    print("Selected primes and group sizes", [(p, bits.bit_count()) for p, bits in groups])
    assert not uncovered
    return groups


def verify_cover(groups, f, s, weights):
    """Independent full-length lists and Euler criteria on residues, without tables."""
    assigned = np.zeros(1 << DEPTH, dtype=np.uint16)
    for p, selected in groups:
        u, v = seed(p)
        assert u+v == p and u != v and gcd(u, v) == 1
        # Work backwards on squared choices, interleaving even and odd addresses.
        data = np.array([pow(2, 2*s, p)*int(f % p)**2 % p], dtype=np.uint32)
        for on in reversed(weights):
            nxt = np.empty(data.size*2, dtype=np.uint32)
            nxt[::2] = data*pow(OFF, 2, p) % p
            nxt[1::2] = data*pow(int(on % p), 2, p) % p
            data = nxt
        ok = np.array([pow((1+j) % p, (p-1)//2, p) == p-1 for j in range(p)])
        accepted = (assigned == 0) & ok[data]
        packed = np.packbits(accepted, bitorder="little")
        assert int.from_bytes(packed, "little") == selected, f"Different assignments for {p}"
        assigned[accepted] = p
    assert assigned.all()
    print("SHA256 seed prime at each position", sha256(assigned.astype("<u2").tobytes()).hexdigest())


def full():
    weights = choices(DEPTH, OFF, 2*DEPTH+2)
    f = wheel(CUTOFF)
    first, last = mpz(OFF)**DEPTH, prod(weights)
    s = (N-((f*first)**2).bit_length()+2)//2
    assert 2*s == 114_371_854 and s > 64
    bound = (f*last).bit_length()+s
    assert bound < 3*s-64
    h = f*first*last
    m = h << (s-1)
    print("s, odd scalar bits, m bits, E bits, degree bits", s, h.bit_length(),
          m.bit_length(), (2*m**2).bit_length(), (m**2).bit_length())
    assert m & (m-1)
    assert ((m*m)//2).bit_length() == 340_589_465
    print("log2 U^3 minus upper exponent of sqrt(n)", 3*s-bound)
    low, high = prefix_bounds(f, s, weights, OFF, power=1)
    print("Linear prefixes", low, high)
    assert low >= 2**32 and high+DEPTH+1 <= 2**64-2**32
    groups = cover(f, s, weights)
    assert sum(bits.bit_count() for _, bits in groups) == 1 << DEPTH
    verify_cover(groups, f, s, weights)


def elliptic(h, s, ratio, modulus):
    x, z = start(h, modulus, ratio)
    terminal = recurrence(x, z, s, modulus, extra_step=True)
    return terminal.gcd(modulus)


def signed(h, s, ratio, modulus):
    """Only the branch landing at (-1,0) can occur for an assigned prime."""
    point = start(h, modulus, ratio)
    for _ in range(s-2):
        point = double(point, modulus)
    x, z = point
    return ((x+z)**2-2*z*z).gcd(modulus)


def small_batches():
    """Use the same square-plus-one controls as the above-Q-squared Euler check."""
    depth = 4
    weights = choices(depth, 5)
    labels = [int(multiplier(j, 5, weights)) for j in range(1 << depth)]
    f = prod(p for p in small_primes(211) if p % 4 == 1)
    h = f*labels[0]*labels[-1]
    width = sum(t*t for t in labels).bit_length()
    primes = [r for r in small_primes(211) if r > 3 and r % 4 == 3]
    seeds = {r: seed(r) for r in primes}
    groups = []
    for s in range(80, 129):
        unit = 1 << s
        values = [1+(unit*f*t)**2 for t in labels]
        assert values[0] > unit**4
        buckets = {}
        for j, n in enumerate(values):
            a = f*labels[j]
            distance = min(a % unit, -a % unit)
            assert (distance-1)*(unit-1)**2 > isqrt(n)
            r = next(r for r in primes if pow(n, (r-1)//2, r) == r-1)
            u, v = seeds[r]
            assert [fmpz(z).jacobi(n) for z in (u, v, u-v, u+v)] == [-1, 1, 1, -1]
            buckets.setdefault(r, []).append(j)
        expected = [j for j, n in enumerate(values) if fmpz(n).is_prime()]
        combined = 1
        for r, indices in buckets.items():
            good = [j for j in indices if j in expected]
            modulus = fmpz(prod(values[j] for j in indices))
            result = fmpz(prod(values[j] for j in good))
            groups.append((s, seeds[r], modulus, result, len(indices), len(good)))
            combined *= int(signed(h, s, seeds[r], modulus))
        word = extract(mpz(combined), mpz(f), 2*s, width)
        assert list(decode(word, 5, weights)) == expected[::-1]
    print("Scaled groups, labels, primes, groups with multiple primes", len(groups),
          sum(g[-2] for g in groups), sum(g[-1] for g in groups),
          sum(g[-1] > 1 for g in groups))
    return h, groups


def controls():
    h, groups = small_batches()
    elliptic_times, signed_times, euler_times = [], [], []
    for _ in range(3):
        started = process_time_ns()
        elliptic_values = [elliptic(h, s, ratio, modulus)
                           for s, ratio, modulus, *_ in groups]
        elliptic_times.append((process_time_ns()-started)/1e6)
        started = process_time_ns()
        signed_values = [signed(h, s, ratio, modulus)
                         for s, ratio, modulus, *_ in groups]
        signed_times.append((process_time_ns()-started)/1e6)
        started = process_time_ns()
        euler_values = [(pow(fmpz(3), (h*h) << (2*s-1), modulus)+1).gcd(modulus)
                        for s, _, modulus, *_ in groups]
        euler_times.append((process_time_ns()-started)/1e6)
        assert signed_values == elliptic_values == euler_values == [g[3] for g in groups]
    print("Median elliptic, signed and Euler ms",
          median(elliptic_times), median(signed_times), median(euler_times))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    controls()
    full()
    print("Single-thread CPU seconds", process_time()-started)
