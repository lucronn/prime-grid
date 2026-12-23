"""Exact small-order divisor counts and a 100,000,002-digit adversarial control."""

from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from proth_eta import EXPONENT
from proth_eta_shift_extract import STOP


MODULUS = 24 * 30**4
CHECKS = (MODULUS // 2, MODULUS, MODULUS // 2, MODULUS // 6)
LIMIT = (EXPONENT + 28) // 34

# Multiplicities of the odd bases 5, 3, 7, 11, ... in the smooth product.
MULTIPLICITIES = (
    256, 194, 146, 154, 146, 39, 207, 177, 49, 242, 143, 36, 147, 7, 134,
    246, 77, 85, 209, 181, 195, 66, 171, 262, 132, 205, 236, 203, 44, 5,
    200, 200, 84, 112, 202, 152, 154, 31, 157, 200, 68, 87, 265, 141, 233,
    173, 33, 220, 172, 171, 96, 134, 80, 114, 127, 125, 199, 176, 198, 221,
    56, 88, 146, 82, 92, 78, 234, 188, 151, 277, 146, 178, 199, 148, 128,
    187, 139, 122, 123, 238, 88, 119, 169, 149, 7, 173, 153, 143, 206, 138,
)


def tuple_tables(limit):
    """Enumerate increasing coprime tuples and mark every multiple of the product."""
    tables = [[0] * (limit + 1) for _ in range(4)]

    def extend(index, prefix, first):
        for a in range(first, limit // prefix + 1, 2):
            if gcd(prefix, a) != 1:
                continue
            value = prefix * a
            for n in range(value, limit + 1, 2 * value):
                tables[index][n] += 1
            if index < 3 and value * (a + 2) <= limit:
                extend(index + 1, value, a + 2)

    extend(0, 1, 3)
    return tables


def count_by_support(es):
    """Verify the tuple counts independently by assigning one prime at a time."""
    counts = [1, 0, 0, 0, 0]
    for e in es:
        for j in range(4, 0, -1):
            counts[j] = ((1 + j * e) * counts[j] + e * counts[j - 1]) % MODULUS
    return counts[1:]


def residues(counts):
    a, b, c, d = counts
    assert a % 2
    return tuple(x % m for x, m in zip(((a - 1) // 2, b, c, d), CHECKS))


def power_counts(counts):
    """P(k) on k=1,...,4 via the falling factorial expansion."""
    a, b, c, d = counts
    return (1 + a, 1 + 2 * a + 2 * b, 1 + 3 * a + 6 * b + 6 * c,
            1 + 4 * a + 12 * b + 24 * c + 24 * d)


def derivative(counts):
    a, b, c, d = counts
    return (a - b + 2 * c - 6 * d) % MODULUS


def reduced_check(counts):
    for k, (value, modulus) in enumerate(zip(power_counts(counts), (60, 45, 5, 25)), 1):
        if (value - k - 1) % modulus:
            return False
    diff = derivative(counts) - 1
    assert diff % 30 == 0
    return diff // 30 == 0


def small_controls():
    limit = 24 * 2048
    tables = tuple_tables(limit)
    primes = repeated = high = 0
    for n in range(17, limit, 24):
        counts = [row[n] for row in tables]
        es = [int(e) for _, e in fmpz(n).factor()]
        assert counts == count_by_support(es)
        assert power_counts(counts) == tuple(prod(1 + k * e for e in es)
                                             for k in range(1, 5))
        prime = bool(fmpz(n).is_prime())
        assert (not any(residues(counts))) == prime
        assert reduced_check(counts) == prime
        primes += prime
        repeated += max(es) > 1
        high += len(es) >= 4
    print("Direct tuple indices, primes, repeated factors, 4+ supports",
          limit // 24, primes, repeated, high)


def partition_controls():
    assert LIMIT == 9_770_377 and MODULUS == 19_440_000
    assert MODULUS == 128 * 243 * 625
    # Each vector passes exactly three of the four comparisons.
    for position, es in enumerate(((243, 80_000), (1, 9_720_000),
                                   (1, 1800, 3600, 1800, 6_472_800),
                                   (1_296_001, 120, 120, 720, 840, 1440, 3_884_760))):
        assert sum(es) <= LIMIT and gcd(*es) == 1 and sum(e % 2 for e in es) == 1
        counts = count_by_support(es)
        result = residues(counts)
        assert [j for j, x in enumerate(result) if x] == [position]
        assert not reduced_check(counts)
        print("Only check", position + 1, "rejects", result)
    # At each prime choose a possibly different exceptional exponent.
    trials = 0
    for r in range(2, 21):
        for a in range(r):
            es = [30 * (j + 1) for j in range(r)]
            for p, slot in ((2, 0), (3, a), (5, r - 1)):
                es[slot] += (30 // p) * pow(30 // p, -1, p)
            for p in (2, 3, 5):
                assert sorted(e % p for e in es) == [0] * (r - 1) + [1]
            counts = count_by_support(es)
            assert derivative(counts) == sum(es)
            trials += 1
    print("Mixed exceptional-prime controls", trials)


def smooth_exponents():
    odds = [5] + [q for q in range(3, 500, 2) if q != 5 and fmpz(q).is_prime()]
    odds = odds[:len(MULTIPLICITIES)]
    assert len(odds) == 90
    # The certificate can be checked with 516-bit modular products.
    residue = 1
    es = []
    for odd, copies in zip(odds, MULTIPLICITIES):
        residue = residue * pow(odd, copies, 2**516) % 2**516
        es.extend([odd - 1] * copies)
    assert residue == 1 + 2**515
    assert len(es) == 13_264 and sum(es) == 2_873_932
    answer = residues(count_by_support([1] + es))
    assert answer == (6_530_624, 19_212_188, 4_047_604, 2_236_224)
    print("Smooth product, v2(C), four residues", 515, answer)
    return es


@ctx.workprec(112)
def synthetic_composite(es):
    """Realize the multiplicities on distinct primes using only short arithmetic."""
    start = 54_160_169_190_425_496
    k = start + (1 - start) % 3
    wheel = prod(p for p in range(5, 50, 2) if fmpz(p).is_prime())
    modulus = 1 << 514
    unit = 1
    for e in es:
        while True:
            q = 1 + (k << 60)
            k += 3
            if gcd(q, wheel) == 1 and pow(fmpz(3), (q - 1) // 2, q) == q - 1:
                break
        # The base-three Proth congruence above proves primality.
        assert STOP < q and q.bit_length() == 116 and k < 2**60
        unit = unit * pow(q, e, modulus) % modulus
    assert k == 54_160_169_191_471_465

    # An odd-exponent prime fixes the low bits and the class modulo 3.
    p = 2**527 + (pow(unit, -1, modulus) * (1 + 2**513)) % modulus
    p += ((2 - p) % 3 + 59 * 3) * modulus
    assert p.bit_length() == 528 and p % 3 == 2 and fmpz(p).is_prime()
    assert unit * p % modulus == 1 + 2**513
    for base in (1 + (start << 60), q):
        log_size = arb(base).log() * sum(es) + arb(p).log()
        assert EXPONENT + 7 < log_size / arb(2).log() < EXPONENT + 9
        assert arb("100000001.36743") < log_size / arb(10).log() < arb("100000001.36746")
    print("Synthetic composite digits, v2(n-1), distinct primes",
          100_000_002, 513, len(es) + 1)


if __name__ == "__main__":
    ctx.threads = 1
    clock = process_time()
    small_controls()
    partition_controls()
    synthetic_composite(smooth_exponents())
    print("CPU seconds", round(process_time() - clock, 3))
