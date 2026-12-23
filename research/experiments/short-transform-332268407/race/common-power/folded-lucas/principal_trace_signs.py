"""Exact sign dependencies and nonunit bounds for randomized Lucas traces."""

from collections import Counter
from fractions import Fraction
from math import gcd
from random import Random
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx


LIMIT = 3000
CUTOFF = LIMIT + 60
MASS = 300_000
SCALE = 1 << 64
SEEDS = [(0, -2), (0, 2)]


def step(x, modulus):
    return (x * x - 2) % modulus


def normalize(probes, n):
    return sorted({(i, a % n) for i, a in probes + SEEDS})


def classify(probes, n):
    """Return F2 masks for the signs when there are no nonunit values."""
    nodes = normalize(probes, n)
    depth = max(i for i, _ in nodes)
    children = {node: [] for node in nodes}
    # Check the first larger containing node as well as all higher ancestors.
    at = {i: set() for i in range(depth + 1)}
    for i, a in nodes:
        for critical in (-2, 2):
            common = gcd(a - critical, n)
            if common not in (1, n):
                raise ValueError(("factor", common))
        at[i].add(a)
    for j, b in nodes:
        current = b
        attached = False
        for i in range(j, depth + 1):
            for a in at[i]:
                common = gcd(current - a, n)
                if common not in (1, n):
                    raise ValueError(("factor", common))
                if i > j and common == n and not attached:
                    children[i, a].append((j, b))
                    attached = True
            current = step(current, n)

    masks = {}
    rank = 0
    for node in nodes:
        i, a = node
        if i and a in (2, n - 2):
            masks[node] = 0 if a == n - 2 else masks[0, 2] ^ masks[0, n - 2]
            continue
        covered = sum(1 << j for j, _ in children[node])
        if covered == 1 << i:
            masks[node] = 0
            for child in children[node]:
                masks[node] ^= masks[child]
        else:
            assert covered < 1 << i
            masks[node] = 1 << rank
            rank += 1
    return masks, rank


def verify_factors(probes, n, q):
    """Use polynomial factors over F_q to independently reconstruct sign masks."""
    masks, rank = classify(probes, n)
    iterate = fmpz_mod_poly_ctx(q).gen()
    factors = {}
    columns = {}
    for i in range(1 + max(j for j, _ in masks)):
        for node, mask in masks.items():
            j, a = node
            if i != j:
                continue
            leading, terms = (iterate - a).factor()
            assert leading == 1
            odd = set()
            for factor, multiplicity in terms:
                if multiplicity % 2:
                    odd.add(tuple(int(c) for c in factor.coeffs()))
            factors[node] = odd
            if mask.bit_count() == 1:
                columns[mask] = odd
        iterate = iterate**2 - 2
    assert len(columns) == rank
    pivots = {}
    for vector in columns.values():
        row = vector.copy()
        while row and max(row) in pivots:
            row ^= pivots[max(row)]
        assert row
        pivots[max(row)] = row
    for node, mask in masks.items():
        expected = set()
        while mask:
            bit = mask & -mask
            expected ^= columns[bit]
            mask ^= bit
        assert expected == factors[node]
    return len(masks), rank


def controls():
    rng = Random(82104)
    nodes = dimension = local_checks = 0
    for q in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        probes = [(i, a) for i in range(5) for a in range(q)]
        for subset in [probes] + [rng.sample(probes, len(probes) // 3) for _ in range(4)]:
            size, rank = verify_factors(subset, q, q)
            nodes += size
            dimension += rank
        x = list(range(q))
        for j in range(12):
            counts = Counter(x)
            bound = gcd(1 << j, q - 1) + gcd(1 << j, q + 1)
            assert max(counts.values()) <= bound
            local_checks += q
            x = [step(y, q) for y in x]
    print("Polynomial identities and total rank", nodes, dimension)
    print("Field root-count checks", local_checks)

    # This set has both repeated preimages and the two critical targets.
    probes = [(0, 3), (0, -3), (1, 7), (2, 47), (1, -7), (1, 2), (2, -2)]
    n = 127 * 8191
    for q in (127, 8191):
        print("Composite component", q, verify_factors(probes, n, q))
    try:
        classify([(0, 3), (1, 7 + 127)], n)
    except ValueError as failure:
        assert failure.args[0] == ("factor", 127)
    else:
        raise AssertionError("missed a factor in an accidental collision")

    seeds = 0
    for p in (3, 5, 7, 13, 17):
        prime = (1 << p) - 1
        assert fmpz(prime).is_prime()
        for x in range(prime):
            if fmpz(x + 2).jacobi(prime) != -1 or fmpz(x - 2).jacobi(prime) != 1:
                continue
            for _ in range(p - 2):
                x = step(x, prime)
            assert x == 0
            seeds += 1
    print("Complete prime Lucas seed checks", seeds)


def nonunits(p):
    assert (1 << 28) < p < (1 << 29) and fmpz(p).is_prime()
    # For each odd trial prime r keep inverses of 2p, 2^s and 2 modulo r.
    sieve = [(r, pow(2*p, -1, r), pow(2, -3, r), pow(2, -1, r))
             for r in range(3, 1024, 2) if fmpz(r).is_prime()]
    total = positions = survived = first = 0
    for s in range(3, CUTOFF + 1):
        roots = (1 << min(s, LIMIT)) + 2
        length = (MASS + s + 25) // (s + 26)
        for sign in (1, -1):
            h = p if sign == 1 else pow(2, 1 - s, p)
            if h % 2 == 0:
                h += p
            flags = bytearray([1]) * length
            for r, inv, current, _ in sieve:
                start = ((-sign * current - h) * inv) % r
                if start < length:
                    flags[start::r] = bytes((length - 1 - start) // r + 1)
            positions += length
            survived += flags.count(1)
            k = flags.find(1)
            while k >= 0:
                q = ((h + 2 * k * p) << s) + sign
                assert q > 1024 and (q - 1) % p == 0
                if k == 0:
                    first += 1
                    assert pow(fmpz(2), p, fmpz(q)) != 1
                else:
                    total += (roots * SCALE - 1) // q + 1
                k = flags.find(1, k + 1)
        sieve = [(r, inv, current * half % r, half) for r, inv, current, half in sieve]

    tail = Fraction(5, 8 * MASS)
    beyond = Fraction(p, CUTOFF) * Fraction((1 << LIMIT) + 2, 1 << CUTOFF)
    raw = (LIMIT + 2) * (Fraction(total, SCALE) + tail + beyond)
    seed_floor = (1 - Fraction(22, p)) * (1 - Fraction(5, 2*p)) / 4
    conditional_large = (raw * (1 + Fraction(5, 1 << 10000)) / 4
                         + Fraction((LIMIT + 2) << LIMIT, 1 << 10000)) / seed_floor
    assert raw < Fraction(312, 10000)
    assert raw / seed_floor < Fraction(1, 8)
    assert conditional_large < Fraction(313, 10000)
    print("p, progressions entries, sieve survivors, leading positions", p, positions, survived, first)
    print("Weighted ceiling", total, "raw and conditional bounds", float(raw), float(raw / seed_floor))


def sign_bound():
    # q >= Q, q of odd multiplicity. Bound the total variation of the independent
    # signs, before conditioning and with the q-local zeros randomized.
    Q = 1 << 10000
    size = LIMIT + 2
    degree = size << LIMIT
    variation = Fraction((degree - 1) * (1 << (size // 2 - 1)), 1 << 5000)
    with_units = variation + Fraction(degree, Q)
    conditioned = 2 * with_units / Fraction(1, 4)
    assert conditioned < Fraction(1, 1 << 485)
    print("Conditional sign TV below 2^-485")


if __name__ == "__main__":
    start = process_time()
    controls()
    sign_bound()
    for exponent in (332_268_407, 337_223_773):
        nonunits(exponent)
    print("CPU seconds", process_time() - start)
