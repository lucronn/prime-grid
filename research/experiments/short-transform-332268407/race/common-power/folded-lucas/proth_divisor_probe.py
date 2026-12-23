"""Cost of probing the degree-2^95 equation with uniform short seeds."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb, prod

from flint import fmpz, fmpz_poly

from proth_divisor_order import M


def smooth_count(limit, primes=(2, 3, 5, 7)):
    if len(primes) == 1:
        return limit.bit_length()
    count = 0
    while limit:
        count += smooth_count(limit, primes[:-1])
        limit //= primes[-1]
    return count


def margins():
    size = 1 << 64
    order = 1 << 95
    radius = (1 << 19) + 3
    direct = 31_225_915
    assert comb(direct+3, 4) <= order < comb(direct+4, 4)
    signed = 20*(6*comb(radius, 5) + 6*comb(radius, 4) + comb(radius, 3))
    assert signed > order and 3 + 264*2*radius < M
    projected = smooth_count(1 << 257)
    affine = max(direct, 6*projected+3)
    assert affine == 112_029_501
    print("Signed vectors, resultant bits, projected tuples:", signed, 3+528*radius, projected)
    d = (M-1)//128
    assert comb(d+5, 5) > order
    multiplier = Fraction(1)
    for p in (2, 3, 5, 7):
        # Replacing sqrt(p) by a smaller number increases the bound.
        root = Fraction(int(fmpz(p*10**16).isqrt()), 10**8)
        assert 1 < root and root*root <= p
        multiplier *= (root+1)/(root-1)
    assert multiplier < 127
    probes = 42_000_000
    assert Fraction(27_022_998*332_268_407, 95*2_256_001) < probes
    print("Campaign bounds for affine and rational seeds:",
          float(Fraction(probes*affine, size)), float(Fraction(probes*127, size-1)))


def small_checks():
    """Check the resultant and norm arguments on actual modular collisions."""
    x = fmpz_poly([0, 1])
    tested = proper = vanished = 0
    for p in (257, 769, 3329):
        assert fmpz(p).is_prime()
        for offset in (0, 3, 37, p-19):
            groups = defaultdict(list)
            for a in range(64):
                c = pow(offset+a, 32, p)
                if c:
                    groups[c].append(a)
            for seeds in groups.values():
                if len(seeds) < 4:
                    continue
                first = {}
                witness = None
                for indices in combinations_with_replacement(seeds[:6], 4):
                    value = prod(offset+a for a in indices) % p
                    if value not in first:
                        first[value] = indices
                        continue
                    other = first[value]
                    diff = prod(x+a for a in indices) - prod(x+a for a in other)
                    assert diff and diff.degree() <= 3 and diff(offset) % p == 0
                    if witness is None:
                        witness = next(g for g, _ in diff.factor()[1] if g(offset) % p == 0)
                    resultant = witness.resultant(diff)
                    assert resultant % p == 0 and abs(resultant) <= 2**(3 + 4*32)
                    tested += 1
                    if resultant:
                        proper += 1
                    else:
                        assert not (diff % witness)
                        assert prod(witness(-a) for a in indices) == prod(witness(-a) for a in other)
                        vanished += 1
    assert proper and vanished
    print("Collisions checked, nonzero resultants, norm identities:", tested, proper, vanished)


if __name__ == "__main__":
    margins()
    small_checks()
