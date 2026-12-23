"""Can the 18 fixed square radicands survive on a line of GFN moduli?"""
from itertools import combinations
from math import gcd

D = 30_030
N = 2**21
PRIMES = (3, 5, 7, 11, 13)
STARTS = [d for d in range(458, 509, 2) if d % 3]
CLUES = ((1, 4), (1, 12), (2, 9), (3, 10), (4, 5), (4, 6),
         (5, 8), (6, 13), (7, 2), (7, 8), (8, 9), (9, 12),
         (10, 4), (10, 5), (11, 12), (12, 13), (13, 5), (13, 6))


def negative(p, base):
    value = (pow(base, N, p) + 1) % p
    assert value
    return pow(value, p//2, p) == p-1


def odd_valuation(n, p):
    odd = False
    while n % p == 0:
        odd = not odd
        n //= p
    return odd


def masks(d, direction, clues=CLUES):
    """Combine independent local masks by the Chinese remainder theorem."""
    results = {0}
    for p in PRIMES:
        tests = [(k, d+36+direction*6*(i-7)) for k, (i, j) in enumerate(clues)
                 if odd_valuation((j-i)*D, p)]
        local = {sum(1 << k for k, m in tests if negative(p, m*t))
                 for t in range(1, p)}
        results = {a ^ b for a in results for b in local}
    return results


def jacobi(a, n):
    """Binary Jacobi at an odd positive denominator, including 1."""
    sign = 1
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    assert n == 1
    return sign


def direct(clues=CLUES):
    # Represent the even base by 2b. The Jacobi denominator can be replaced
    # by its residue modulo 4D, a multiple of every character conductor here.
    modulus = D//2
    denominators = [pow(2*b, N, 4*D)+1 for b in range(modulus)]
    signed = {gap: [jacobi(gap*D, n) == -1 for n in denominators]
              for gap in {j-i for i, j in clues}}
    units = [s for s in range(1, D, 2) if gcd(s, D) == 1]
    assert len(units) == 5760
    combined = set()
    for d in STARTS:
        for direction in (1, -1):
            lookups = [(signed[j-i], (d+36)//2 + direction*3*(i-7))
                       for i, j in reversed(clues)]
            observed = set()
            for s in units:
                mask = 0
                for table, m in lookups:
                    mask = 2*mask + table[m*s % modulus]
                observed.add(mask)
            assert observed == masks(d, direction, clues)
            combined.update(observed)
    return combined


def smallest(failures):
    """A clue set is impossible if it intersects every failure mask."""
    ordered = sorted(failures, key=int.bit_count)
    for size in range(1, 7):
        found = set()
        for indices in combinations(range(len(CLUES)), size):
            subset = sum(1 << k for k in indices)
            if all(subset & mask for mask in ordered):
                found.add(tuple(CLUES[k] for k in indices))
        if found:
            assert size == 6
            return found
    raise AssertionError("No obstruction found")


def short_proof():
    # The four single-sign requirements at rows 1, 7, 11 and 13.
    eligible = [d for d in STARTS if (d+36) % 5 == 0]
    assert eligible == [464, 484, 494]
    for direction in (1, -1):
        for d in eligible:
            factors = {}
            for p in PRIMES:
                local = set()
                for t in range(1, p):
                    bits = sum(1 << k for k, offset in enumerate((-36, 0, 24, 36))
                               if negative(p, (d+36+direction*offset)*t))
                    if p == 7 and bits & 8:
                        continue
                    if p == 11:
                        bits &= 14
                    local.add(bits)
                factors[p] = local
            assert factors[3] == {15} and factors[5] == {13}
            assert all(a ^ b ^ c != 2 for a in factors[7]
                       for b in factors[11] for c in factors[13])
            print("Start, direction, masks at 7, 11, 13", d, direction,
                  *(sorted(factors[p]) for p in PRIMES[-3:]))


def main():
    assert len(STARTS) == len(CLUES) == 18
    direct()
    short_proof()
    both = set()
    for direction, count, small in ((1, 801, 19), (-1, 807, 18)):
        failures = set().union(*(masks(d, direction) for d in STARTS))
        assert len(failures) == count and len(smallest(failures)) == small
        assert min(map(int.bit_count, failures)) == 2
        both.update(failures)
    expected = {((1, 12), (7, 2), (7, 8), (11, 12), (13, 5), (13, 6)),
                ((3, 10), (7, 2), (7, 8), (8, 9), (13, 5), (13, 6))}
    assert len(both) == 1597 and smallest(both) == expected
    print("Oriented inputs, distinct masks", 2*len(STARTS)*5760, len(both))
    print("Shortest obstructions valid in either direction", sorted(expected))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
