"""Proof checks and wheel index counts across equal-degree cyclotomic polynomials."""

from itertools import combinations
from math import gcd, prod

from structure import primes_through


FERMAT = (3, 5, 17, 257, 65537)
WHEEL = prod(FERMAT)
CUTOFF = 5 << 81


def indices():
    assert WHEEL == (1 << 32)-1
    primes = set(primes_through(FERMAT[-1]))
    assert all(r in primes for r in FERMAT)
    for s in range(24):
        factors = [r for j, r in enumerate(FERMAT) if s & (1 << j)]
        n = (1 << (24-s))*prod(factors)
        assert (1 << (23-s))*prod(r-1 for r in factors) == 1 << 23
        yield s, n, factors


def count(n, cutoff, primes):
    """Inclusion-exclusion on 1 through K, treating the partial last period exactly."""
    limit = (cutoff-1)//n
    allowed = limit
    for size in range(1, len(primes)+1):
        for subset in combinations(primes, size):
            modulus = prod(subset)
            first = pow(-n, -1, modulus)
            allowed += (-1)**size*(1+(limit-first)//modulus)
    return allowed


def index_map(n, primes):
    """Decode the bits of one rank to k modulo the reduced wheel."""
    width = prod(primes)
    cardinality = prod(r-1 for r in primes)
    parts = []
    for r in primes:
        cofactor = width//r
        shift = (r-1).bit_length()-1
        assert 1 << shift == r-1
        parts.append((r, shift, cofactor*pow(n*cofactor, -1, r)))

    def decode(rank):
        assert 0 <= rank < cardinality
        total = 0
        for r, shift, coefficient in parts:
            digit = rank & (r-2)
            total += coefficient*digit
            rank >>= shift
        assert rank == 0 and total < 1 << 49
        return total % width

    return width, cardinality, decode


def controls(n, primes):
    small = [r for r in primes if r < 257]
    width, size, decode = index_map(n, small)
    actual = {decode(i) for i in range(size)}
    direct = {k for k in range(width) if gcd(n*k+1, width) == 1}
    assert len(actual) == size and actual == direct
    for stop in (0, 1, width-1, width, 2*width+17):
        expected = sum(gcd(1+n*k, width) == 1 for k in range(1, stop+1))
        assert count(n, 1+n*stop, small) == expected


def study():
    exceptional = []
    results = {1 << 44: [], CUTOFF: []}
    for s, n, factors in indices():
        for r in factors:
            if (r-1) % (n//r) == 0:
                exceptional.append((s, n, r))
        primes = [r for r in FERMAT if r not in factors]
        controls(n, primes)
        width, size, decode = index_map(n, primes)
        assert size == 1 << (31-s) and n*width == WHEEL << (24-s)
        for i in (0, 1, size//2-1, size//2, size-2, size-1):
            k = decode(i)
            assert 0 <= k < width and gcd(1+n*k, WHEEL) == 1
            rank, place = 0, 1
            for r in primes:
                rank += place*((n*k+1) % r-1)
                place *= r-1
            assert rank == i
        for cutoff, counts in results.items():
            seen = count(n, cutoff, primes)
            assert abs(seen*WHEEL-128*(cutoff-1)) <= WHEEL*(1 << len(primes))
            counts.append(seen)
    assert exceptional == [(16, 256*65537, 65537)]
    roots = [b for b in range(1, 65537) if pow(b, 128, 65537) == 65536]
    assert len(roots) == 128
    print("Exceptional index, prime and residue count", exceptional, len(roots))
    for cutoff, counts in results.items():
        print("Cutoff, GFN, Phi6, min, max", cutoff, *counts[:2], min(counts), max(counts))
        print("All counts minus GFN", [n-counts[0] for n in counts])
        assert 100*min(counts) > 99*counts[0]


if __name__ == "__main__":
    study()
