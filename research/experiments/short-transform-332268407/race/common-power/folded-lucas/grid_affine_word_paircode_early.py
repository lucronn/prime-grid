"""Check which divisors can repeat in two bit directions on the product grid."""
from collections import Counter, defaultdict
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import gcd as mp_gcd, mpz

from grid_affine_word_paircode import BITS, D, K, P, SEED, make_pairs, multiplier


def private_primes(pairs):
    """Certify a prime of valuation one unique to each of the 48 alternatives."""
    choices = [x for pair in pairs for x in pair]
    total = prod(choices)
    for x in choices:
        for prime, _ in fmpz(x).factor():
            q = int(prime)
            if total % (q*q):
                assert x % q == 0 and prime.is_prime()
                break
        else:
            raise AssertionError(f"No private prime of valuation one for {x}")
    print("Choices with private primes", len(choices))


def tree(pairs):
    """Products of differences for reduced pairs. Use original pairs for labels."""
    if len(pairs) == 1:
        a, b = pairs[0]
        divisor = gcd(a, b)
        return mpz(b//divisor)**D - mpz(a//divisor)**D, None
    middle = len(pairs)//2
    left, right = tree(pairs[:middle]), tree(pairs[middle:])
    return left[0]*right[0], (left, right)


def overlaps(node, outside=1):
    """Pass down the product of all other branches modulo this branch."""
    product, children = node
    if children is None:
        yield mp_gcd(product, outside)
        return
    left, right = children
    yield from overlaps(left, outside*right[0] % left[0])
    yield from overlaps(right, outside*left[0] % right[0])


def repeated_directions(pairs):
    directions = defaultdict(list)
    for i, value in enumerate(overlaps(tree(pairs))):
        factors = fmpz(int(value)).factor()
        assert prod(int(q)**e for q, e in factors) == value
        for q, _ in factors:
            assert q.is_prime()
            directions[int(q)].append(i)
    # Check each recovered direction separately with modular powers.
    for q, indices in directions.items():
        expected = []
        for i, (a, b) in enumerate(pairs):
            divisor = gcd(a, b)
            if pow(a//divisor, D, q) == pow(b//divisor, D, q):
                expected.append(i)
        assert len(indices) >= 2 and indices == expected
    assert D > 1 and D & (D-1) == 0
    eligible = {q: bits for q, bits in directions.items() if q % (2*D) == 1}
    print("Repeated primes, largest", len(directions), max(directions))
    print("Eligible primes and zero-based bit directions", eligible)
    return eligible


def count_hits(pairs, modulus):
    """Count full labels with N_j = 0 mod modulus, retaining one example."""
    initial = pow(2, K*D, modulus)
    counts = Counter({initial: 1})
    examples = {initial: 0}
    for i, pair in enumerate(pairs):
        updated = Counter()
        witnesses = {}
        for bit, x in enumerate(pair):
            step = pow(x, D, modulus)
            for previous, count in counts.items():
                residue = previous*step % modulus
                updated[residue] += count
                witnesses.setdefault(residue, examples[previous] + (bit << i))
        counts, examples = updated, witnesses
    assert sum(counts.values()) == 1 << BITS
    return counts[modulus-1], examples[modulus-1]


def check_halves(pairs, modulus):
    """Independently enumerate full products in each half before powering."""
    left, right = pairs[:BITS//2], pairs[BITS//2:]
    assert all(gcd(a*b, modulus) == 1 for a, b in pairs)
    targets = Counter(
        pow(multiplier(left, j) << K, D, modulus) for j in range(1 << len(left))
    )
    return sum(
        targets[-pow(multiplier(right, j), -D, modulus) % modulus]
        for j in range(1 << len(right))
    )


def main():
    ctx.threads = 1
    started = process_time()
    pairs = make_pairs(P, SEED, BITS, 1 << 45, 1 << 41)
    private_primes(pairs)
    eligible = repeated_directions(pairs)
    assert eligible == {786433: [2, 3, 4, 19], 11272193: [0, 3]}
    hits = {}
    for modulus in [*eligible, prod(eligible)]:
        count, example = count_hits(pairs, modulus)
        assert count == check_halves(pairs, modulus)
        hits[modulus] = count
        print("Divisor, hits, example index", modulus, count, example)
        # Verify every corner of a maximal repeated block for each divisor.
        indices = [example]
        for bit in eligible.get(modulus, []):
            indices += [j ^ (1 << bit) for j in indices]
        for j in indices:
            assert pow(multiplier(pairs, j) << K, D, modulus) == modulus-1
    print("Distinct hits", sum(hits[q] for q in eligible) - hits[prod(eligible)])
    print("Replay CPU seconds", round(process_time()-started, 3))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    main()
