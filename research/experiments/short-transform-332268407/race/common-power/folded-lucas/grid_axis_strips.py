"""Replay the divisibility test past the split-prime cutoff on the packed axis."""
from hashlib import sha256
from math import fsum, prod
from struct import pack
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import gcd, mpz

from grid_axis_packed import CUTOFF, DEPTH, N, OFF, choices, multiplier, wheel
from grid_eisenstein_slice import prime_range


END = CUTOFF+151_000


def subset_products(start, steps, p):
    """Index in the returned array is the subset mask in step order."""
    values = np.empty(1 << len(steps), dtype=np.int64)
    values[0] = start
    for i, step in enumerate(steps):
        m = 1 << i
        values[m:2*m] = values[:m]*step % p
    return values


def meet(primes, residues, power):
    start = process_time()
    cut = DEPTH//2
    hits = []
    for p, column in zip(primes, zip(*residues), strict=True):
        f, *on = column
        # Left starts with all off-bits, right is negative reciprocal.
        initial = pow(2, power, p)*pow(f*OFF**DEPTH, 2, p) % p
        inverse = pow(OFF, -1, p)
        lower = [pow(a*inverse, 2, p) for a in on[:cut]]
        upper = [pow(OFF*pow(a, -1, p), 2, p) for a in on[cut:]]
        left = subset_products(initial, lower, p)
        right = subset_products(p-1, upper, p)
        order = left.argsort()
        sorted_left = left[order]
        slots = sorted_left.searchsorted(right)
        possible = np.flatnonzero(sorted_left[slots % len(left)] == right)
        for index in possible:
            k = int(slots[index])
            while k < len(left) and sorted_left[k] == right[index]:
                hits.append((p, (int(index) << cut)+int(order[k])))
                k += 1
    print("Sorted contiguous masks, CPU seconds", process_time()-start)
    return sorted(hits)


def parity_split(primes, residues, power):
    """Use unsquared products, square roots of -1 and even/odd bit positions."""
    start = process_time()
    even = [sum(((mask >> i) & 1) << (2*i) for i in range(12)) for mask in range(4096)]
    odd = [2*x for x in even[:2048]]
    hits = []
    for p, column in zip(primes, zip(*residues), strict=True):
        f, *on = column
        root = int(fmpz(p-1).sqrtmod(fmpz(p)))
        assert root*root % p == p-1
        inverse = pow(OFF, -1, p)
        initial = pow(2, power//2, p)*f*pow(OFF, DEPTH, p) % p
        lhs = subset_products(initial, [a*inverse % p for a in on[::2]], p)
        rhs = subset_products(root, [OFF*pow(a, -1, p) % p for a in on[1::2]], p)
        lookup = {}
        for mask, r in enumerate(rhs.tolist()):
            lookup.setdefault(r, []).append(odd[mask])
            lookup.setdefault(p-r, []).append(odd[mask])
        for mask, r in enumerate(lhs.tolist()):
            if r in lookup:
                hits.extend((p, even[mask] | j) for j in lookup[r])
    print("Unsquared even/odd masks, CPU seconds", process_time()-start)
    return sorted(hits)


def replay(end=END):
    primes = [p for p in prime_range(CUTOFF+1, end) if p % 4 == 1]
    assert sum(p <= END for p in primes) == 3994 and end**2 < 2**63
    assert all(fmpz(p).is_prime() for p in primes)
    weights = choices(DEPTH, OFF, 2*DEPTH+2)
    f = wheel(CUTOFF)
    power = N-((f*OFF**DEPTH)**2).bit_length()+1
    power += power % 2
    assert power == 114_371_854
    modulus = prod(map(mpz, primes))
    assert gcd(f*OFF*prod(weights), modulus) == 1
    residues = []
    for value in [f]+weights:
        remainder = value % modulus
        residues.append([int(remainder % p) for p in primes])
    hits = meet(primes, residues, power)
    assert hits == parity_split(primes, residues, power)
    assert len(hits) == len(set(hits))
    # Rebuild the unsplit multiplier as a whole integer on a fixed sample.
    for p, index in hits[::37]:
        t = multiplier(index, OFF, weights)
        assert (1+pow(2, power, p)*int((f % p)*(t % p))**2) % p == 0
    dropped = len({i for _, i in hits})
    width = 1 << DEPTH
    print("Eligible primes, candidate pairs, list entries",
          len(primes), width*len(primes), (2048+4096)*len(primes))
    print("Hits, involved primes, excluded candidates, remaining",
          len(hits), len({p for p, _ in hits}), dropped, width-dropped)
    print("Expected records for uniform nonzero scale",
          fsum(2*width/(p-1) for p in primes))
    print("First and last hits", hits[:2], hits[-2:])
    print("SHA256 sorted little-endian (p,position)",
          sha256(b"".join(pack("<II", *hit) for hit in hits)).hexdigest())
    return hits


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    replay()
    print("Single-thread CPU seconds", process_time()-started)
