"""An exact binary projection and a rank certificate for residue homomorphisms."""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from math import comb, gcd, prod
from random import Random
from time import process_time

from flint import fmpz, nmod_mat

from proth_divisor_idempotent import LIMIT, trial_profiles
from proth_divisor_order import M, Q, family, products
from proth_divisor_recurrence import CUTOFF


def decode(total):
    """The complementary label is LIMIT-1-j."""
    higher, count = divmod(total, Q)
    if count > LIMIT:
        raise ValueError("too many hits")
    if count > 2:
        return count, None
    pairs, first = divmod(higher, Q)
    if count == 0:
        positions = []
    elif count == 1:
        positions = [first]
    else:
        product = (comb(first, 2) - pairs) % Q
        delta = (first*first - 4*product) % Q
        root = int(fmpz(delta).sqrtmod(fmpz(Q)))
        positions = [(first + sign*root)*pow(2, -1, Q) % Q for sign in (1, -1)]
    labels = sorted(LIMIT - 1 - x for x in positions)
    if len(set(labels)) != count or any(j < 0 for j in labels):
        raise ValueError("invalid labels")
    if sum(pow(1 + Q, x, Q**3) for x in positions) % Q**3 != total % Q**3:
        raise ValueError("inconsistent sum")
    return count, labels


def v2(n):
    return (n & -n).bit_length() - 1


def binary_residue(num, den, bits):
    shift = v2(den)
    assert num % (1 << shift) == 0
    modulus = 1 << bits
    return (num >> shift)*pow(den >> shift, -1, modulus) % modulus


def direct_sum(n, scale, bits):
    """Direct counts of units and gcds with prime-power support."""
    prime_powers = set()
    for p in range(2, n+1):
        if fmpz(p).is_prime():
            power = p
            while power <= n:
                prime_powers.add(power)
                power *= p
    units = one = 0
    for x in range(n):
        g = gcd(x, n)
        units += g == 1
        one += g in prime_powers
    return binary_residue(scale*one, units, bits)


def controls():
    groups = direct = repeated = 0
    for m in range(4, 17, 2):
        factors = (7, 13, 19)
        w = prod(factors)
        entries = [h for h in products(factors) if h < 1 << m]
        for size in range(1, len(entries)+1):
            for chosen in combinations(entries, size):
                inputs = [1 + (h << m) for h in chosen]
                whole = prod(inputs)
                scale = w << m
                threshold = (max(inputs).bit_length()+1)//2
                bits = m - threshold + 1
                modulus = 1 << bits
                expected = sum(w//h for h, n in zip(chosen, inputs)
                               if pow(3, (n-1)//2, n) == n-1) % modulus
                plain = additive = 0
                for r, a in fmpz(whole).factor():
                    term = binary_residue(scale, int(r)-1, bits)
                    plain += term
                    additive += a*term
                    repeated += a > 1
                assert plain % modulus == additive % modulus == expected
                if whole <= 100_000:
                    assert direct_sum(whole, scale, bits) == expected
                    direct += 1
                groups += 1
    print("Groups, repeated components, direct gcd counts:", groups, repeated, direct)


def planted(factors):
    w = prod(factors)
    maximum = prod(p+1 for p in factors)
    assert w.bit_length() == maximum.bit_length() == 3225
    threshold = (M + w.bit_length() + 1)//2
    assert M - threshold + 1 >= maximum.bit_length()
    rng = Random(3225)
    tests = [[], [0], [LIMIT-1], [0, LIMIT-1], [LIMIT-2, LIMIT-1]]
    for size in (1, 2, 3, 8):
        tests.extend(sorted(rng.sample(range(LIMIT), size)) for _ in range(256))
    for labels in tests:
        value = sum(prod(p for i, p in enumerate(factors) if not j & (1 << i))
                    for j in labels)
        assert decode(value) == (len(labels), labels if len(labels) <= 2 else None)
    assert decode(maximum) == (LIMIT, None)
    print("Complement-sum width, guaranteed precision, planted sets:",
          maximum.bit_length(), M-threshold+1, len(tests)+1)


def ratio_samples(multipliers, modulus):
    b = pow(2, M, modulus)
    inverse = pow(1+b, -1, modulus)
    return [(1+b*h)*inverse % modulus for h in multipliers]


def rank_at_prime(p, principal, characters):
    """Rows are cyclic coordinates of order p, columns are composite labels."""
    if not characters:
        return int(any(principal))
    if p > 1093:
        # At most one torsion row. Eliminate its discrete log by cross-powers.
        assert len(characters) == 1
        r, values = characters[0]
        if not principal:
            return int(any(x != 1 for x in values))
        pivot = next(i for i, a in enumerate(principal) if a)
        different = any(pow(x, principal[pivot], r) != pow(values[pivot], a, r)
                        for x, a in zip(values, principal))
        return 1 + int(different)
    rows = [principal] if principal else []
    for r, values in characters:
        base = next(x for x in values if x != 1)
        lookup = {pow(base, k, r): k for k in range(p)}
        assert len(lookup) == p
        rows.append([lookup[x] for x in values])
    return nmod_mat(rows, p).rank()


def certificate(factors):
    """Check the full product of residue groups at every prime-power precision."""
    zeroes = []
    absent = []
    for r, counts, _ in trial_profiles(factors):
        (zeroes if counts else absent).append(r)
    assert len(zeroes) == 333 and len(absent) == 68
    extra = [r for r in absent if r > 11]
    assert len(extra) == 63 and Q not in extra
    small = [(p, pow(2, M, p)) for p in range(13, CUTOFF+1) if fmpz(p).is_prime()]
    sample = products(factors[:8])
    labels = [j for j, h in enumerate(sample)
              if any((1 + b*h) % p == 0 for p, b in small)]
    assert len(labels) == 153
    candidates = [sample[j] for j in labels]
    binary = [[((h-1)//2) % 2 for h in candidates]]
    for r in extra:
        values = ratio_samples(candidates, r)
        binary.append([int(pow(x, (r-1)//2, r) == r-1) for x in values])
    reduced, rank = nmod_mat(binary, 2).rref()
    assert rank == 64
    basis = [labels[row.index(1)] for row in reduced.tolist()]
    digest = sha256(",".join(map(str, basis)).encode()).hexdigest()
    assert digest == "d6a8e7eb85be9137be872bf73f21274d904e6a36559fffc5b5760c49468a3cf3"
    multipliers = [sample[j] for j in basis]
    assert M % 32 == 16 and pow(2, M, 65537) == 65536
    assert (1 + pow(2, M, 193)*factors[0]*factors[2]) % 193 == 0
    assert all((factors[0]*factors[2] - 1) % (p*p) for p in (2, 3, 5, 7, 11, Q))

    principal = {2: [((h-1)//2) % 2 for h in multipliers]}
    torsion = defaultdict(list)
    for r in (3, 5, 7, 11, Q, *extra):
        residues = ratio_samples(multipliers, r*r)
        principal[r] = [(pow(x, r-1, r*r) - 1)//r for x in residues]
        if r in extra:
            decomposition = fmpz(r-1).factor()
            assert prod(int(p)**a for p, a in decomposition) == r-1
            for divisor, _ in decomposition:
                assert divisor.is_prime()
                p = int(divisor)
                torsion[p].append((r, [pow(x, (r-1)//p, r) for x in residues]))
    ranks = {}
    for p in sorted(set(principal) | set(torsion)):
        target = int(p in principal) + len(torsion[p])
        rank = rank_at_prime(p, principal.get(p, []), torsion[p])
        assert rank == target, (p, rank, target)
        ranks[p] = rank
    assert len(ranks) == 188 and sum(ranks.values()) == 415
    print("Composite witnesses, prime ranks checked, total rank:",
          len(multipliers), len(ranks), sum(ranks.values()))
    print("Largest ranks:", sorted(ranks.items(), key=lambda row: -row[1])[:8])


if __name__ == "__main__":
    start = process_time()
    factors = family()
    controls()
    planted(factors)
    certificate(factors)
    print("Single-process CPU seconds:", round(process_time()-start, 3))
