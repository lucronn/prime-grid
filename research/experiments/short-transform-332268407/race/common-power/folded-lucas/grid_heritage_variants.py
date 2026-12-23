"""Construct and price one common Euler power on many signed weights."""

from functools import lru_cache
from math import lcm, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import gcd, legendre, powmod

from grid_heritage_density import P, candidates
from grid_strip_holdout import small_primes

D = 4096
LIMIT = 1 << 28
SMOOTH = 3072
WEIGHTS = 32
LOWER = (332_192_811+D-1)//D


def signed_weights():
    primes = candidates(D, LIMIT)
    q = np.array(primes, dtype=np.uint32)
    rows = len(primes)
    assert rows == 3522 and primes[0] == 40961
    target = sum(int(legendre(P, p) == (-1)**((p-1)//(2*D))) << i
                 for i, p in enumerate(primes))
    basis = [0]*rows
    kernel, pool = [], []
    row_mask = (1 << rows)-1
    for p in small_primes(primes[0]-1):
        if p < 5:
            continue
        # All q are 1 mod 4. Reciprocity reduces this column to a tiny table.
        root = np.arange(1, (p+1)//2, dtype=np.uint32)
        nonsquare = np.ones(p, dtype=bool)
        nonsquare[root*root % p] = False
        bits = np.packbits(nonsquare[q % p], bitorder="little")
        word = int.from_bytes(bits, "little") | (1 << (rows + len(pool)))
        pool.append(p)
        while word & row_mask:
            j = (word & row_mask).bit_length()-1
            if not basis[j]:
                basis[j] = word
                break
            word ^= basis[j]
        else:
            kernel.append(word >> rows)
        if len(kernel) == 12 and all(basis):
            break
    assert len(kernel) == 12 and all(basis)
    while target & row_mask:
        target ^= basis[(target & row_mask).bit_length()-1]
    masks = [target >> rows]
    for vector in kernel:
        masks += [m ^ vector for m in masks]
    assert len(set(masks)) == 4096
    # Stable integer weights rank the candidates. Size proofs below use exact integers.
    size = (len(pool)+7)//8
    raw = np.frombuffer(b"".join(m.to_bytes(size, "little") for m in masks),
                        dtype=np.uint8).reshape(len(masks), size)
    scale = arb(2)**28 / arb(2).log()
    logs = np.array([int((scale*arb(p).log()).floor().unique_fmpz()) for p in pool])
    lengths = np.zeros(len(masks), dtype=np.int64)
    for first in range(0, len(masks), 128):
        matrix = np.unpackbits(raw[first:first+128], axis=1, bitorder="little")
        lengths[first:first+128] = matrix[:, :len(pool)] @ logs
    picked = np.argsort(lengths, kind="stable")[2048:2048+WEIGHTS]
    weights = []
    for index in picked:
        m = masks[index]
        k = prod(p for i, p in enumerate(pool) if m >> i & 1)
        assert all(legendre(P*k, p) != (-1)**((p-1)//(2*D)) for p in primes)
        weights.append(k)
    return sorted(weights), [int(i) for i in picked]


def multipliers():
    columns = []
    common = 1
    for p in small_primes(SMOOTH):
        if p < 5:
            continue
        power = p
        while power*p <= SMOOTH:
            power *= p
        columns.append((p, power))
        common *= power

    @lru_cache(None)
    def count(x, end):
        # Classify each divisor other than one by its largest prime and exponent.
        total = 1
        for i in range(end):
            p, last = columns[i]
            if p > x:
                break
            y = p
            while y <= min(last, x):
                total += count(x//y, i)
                y *= p
        return total

    prefix = [count(1 << j, len(columns)) for j in range(25, 29)]
    count.cache_clear()
    bins = [b-a for a, b in zip(prefix, prefix[1:])]
    assert sum(bins) == 8_681_672
    return common, bins


def theta_bound(bits, sign):
    """BMOR, base-two logarithms of primes 1 mod 8192."""
    x = arb(2)**bits
    return x*(arb(1)/D + sign/(840*x.log()))/arb(2).log()


def excess():
    loss = D//2 * theta_bound(42, 1)
    for i in range(42, 56):
        pairs = (LIMIT/(3*(arb(2)**i).sqrt()) + arb(2).sqrt())**2
        loss += pairs*(theta_bound(i+1, 1)-theta_bound(i, -1))
    return loss


def storage(bins, number, width, error):
    remaining = number
    pairs = 0
    for cap, available in zip((28, 27, 26), reversed(bins), strict=True):
        items = min(available, remaining)
        pairs += items*(2*remaining-items-1)//2 * (2*D*cap)
        remaining -= items
    assert remaining == 0
    mass = arb(number*LOWER*D)
    basic = mass/D
    pair_bound = mass**2/(mass+2*pairs)
    improved = 2*(mass-error)/D
    annual = 320*10**9 * 31_557_600
    print("Labels, state GB by multiplicity, pair sum, Gaussian bound, years",
          number, *[(x/(8*10**9)).str(10) for x in (basic, pair_bound, improved)],
          (improved*(width-1)/(8*annual)).str(10))
    return improved


def controls():
    degree = 8
    known = 31
    common = prod(p for p in small_primes(29) if p >= 5)
    count = 0
    hits = []
    for shift in range(22, 30):
        joint = (1 << shift)*known*5*7*common**2
        e = joint**degree//2
        modulus = actual = 1
        hits.append(0)
        for k in (5, 7):
            for t in range(1, 128):
                if common % t:
                    continue
                base = (1 << shift)*known*k*t*t
                assert base < 1 << (2*shift) and base % 3 and joint//base % 2 and joint % base == 0
                n = 1 + base**degree
                assert n % 17
                prime = bool(fmpz(n).is_prime())
                assert prime == (powmod(3, e, n) == n-1)
                modulus = lcm(modulus, n)
                if prime:
                    actual *= n
                    hits[-1] += 1
                count += 1
        assert gcd(modulus, powmod(3, e, modulus)+1) == actual
    print("Reduced labels, certified primes per shift", count, hits)


def replay():
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    weights, picked = signed_weights()
    print("Chosen masks", picked, "CPU seconds", round(process_time()-start, 6))
    common, bins = multipliers()
    h = LOWER - 50 - ((P*weights[0]).bit_length()-1)
    small = P*weights[0] << h
    large = P*weights[-1] << h
    assert small << 50 >= 1 << LOWER and large << 56 < 1 << (2*h)
    assert arb(2).log()*LOWER*D > 100_000_000*arb(10).log()
    assert all(w % 2 and w % 3 for w in weights)
    combined = lcm(*weights)*P*common**2 << h
    print("Lowest required bits, h, weights, smooth count, common t bits",
          LOWER, h, len(weights), bins, common.bit_length())
    print("Labels and decimal log bounds", sum(bins)*len(weights),
          (D*arb(small << 50).log()/arb(10).log()).str(14),
          (D*arb(large << 56).log()/arb(10).log()).str(14))
    ratio = arb(D)/arb(2).log()
    single = small*common**2
    widths = [int((ratio*arb(x).log()).floor().unique_fmpz()) for x in (single, combined)]
    print("Common exponent bits, one weight and all", widths)
    loss = excess()
    print("Excess log bound", loss.str(12))
    counts = []
    for b in (small << 50, large << 56):
        prob = arb.const_euler().exp()*arb(LIMIT).log()/(D*arb(b).log())
        counts.append(int((-arb(2).log()/(1-prob).log()).ceil().unique_fmpz()))
    print("Model median trial counts", counts)
    full = storage(bins, sum(bins), widths[0], loss)
    storage(bins, counts[0], widths[0], loss)
    print("All weights, minimum years of writes",
          (full*(widths[1]-1)/(8*320*10**9*31_557_600)).str(10))
    controls()
    print("Total CPU seconds", round(process_time()-start, 6))


if __name__ == "__main__":
    replay()
