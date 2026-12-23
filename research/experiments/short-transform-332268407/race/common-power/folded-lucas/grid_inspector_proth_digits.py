"""A shared base-nine symmetry test for Proth numbers and exact binary readout."""

from collections import Counter
from itertools import combinations, product
from math import prod
from random import Random
from time import process_time

from flint import fmpz, nmod_poly

from proth_divisor_count import divisors
from proth_divisor_order import WIDTH, M, Q, family

X = nmod_poly([0, 1], 2)
ONE = nmod_poly([1], 2)


def marker(n):
    return nmod_poly([1] * n, 2)


def packet(m, w, labels):
    """Reduce the two digit products in the same polynomial ring."""
    numbers = [1 + (h << m) for h in labels]
    mod = prod((marker(n) for n in numbers), start=ONE)
    assert mod[0] == 1
    t = w << (m - 2)

    def evaluate(x):
        step = x.pow_mod(8, mod)
        value = x
        for i in range(t):
            value = (value * (step + 1)) % mod
            if i + 1 < t:
                step = step.pow_mod(9, mod)
        return value

    forward = evaluate(X)
    reverse = evaluate((mod + 1) // X)
    common = mod.gcd(forward + reverse)
    truth = [n for n in numbers if fmpz(n).is_prime()]
    assert common == prod((marker(n) for n in truth), start=ONE)
    width = len(labels).bit_length()
    flags = sum(int(common[1 << k]) << k for k in range(width))
    count = -flags % (1 << width)
    assert count == len(truth)
    assert common.degree() == sum(n - 1 for n in truth)
    return count


def batches():
    counts = Counter()
    for m, w in ((4, 1), (4, 7), (4, 13), (6, 7), (6, 13), (6, 19), (8, 7)):
        factors = () if w == 1 else (w,)
        all_labels = tuple(divisors(factors))
        for size in range(1, len(all_labels) + 1):
            for labels in combinations(all_labels, size):
                counts[packet(m, w, labels)] += 1
    # Test shared powers beyond the largest multiplier, and shared label factors.
    for m, w, labels in ((4, 91, (1, 7, 13)), (6, 31, (1, 31))):
        counts[packet(m, w, labels)] += 1
    print("Shared products by count", dict(sorted(counts.items())))


def digit_row(n, steps):
    """Represent a binary coefficient vector by one bit per residue."""
    vector = 2
    mask = (1 << n) - 1
    weight = 8 % n
    for _ in range(steps):
        rotated = ((vector << weight) & mask) | (vector >> (n - weight))
        vector ^= rotated
        weight = 9 * weight % n
    return vector


def reflect(bits, n):
    word = format(bits, f"0{n}b")
    return int(word[-2::-1] + word[-1], 2)


def controls():
    totals = Counter()
    for steps in range(1, 13):
        n = 17
        explicit = 0
        for digits in product((0, 1), repeat=steps):
            number = 1 + sum(8 * bit * 9**j for j, bit in enumerate(digits))
            explicit ^= 1 << (number % n)
        assert explicit == digit_row(n, steps)
    for m in range(4, 13):
        bound = min(1 << m, 24576 >> m)
        for h in range(5 if m % 2 else 1, bound, 6):
            n = 1 + (h << m)
            prime = bool(fmpz(n).is_prime())
            steps = (n - 1) // 4
            row = digit_row(n, steps)
            assert (row == reflect(row, n)) == prime
            assert (pow(3, 2 * steps, n) == n - 1) == prime
            if prime:
                assert not row & 1
            totals[prime, row & 1] += 1
    print("Individually folded numbers by primality and low bit", dict(totals))


def tag(index, factors):
    return prod(v for j, v in enumerate(factors) if (index >> j) & 1)


def recover(total):
    """Read one or two distinct position numbers from the scaled degree mod Q^3."""
    c = total % Q
    first = (total // Q) % Q
    if c <= 1:
        return [first] if c else []
    if c != 2:
        raise ValueError("More than two hits need further groups")
    second = (total // Q**2) % Q
    difference_squared = (4 * second + 2 * first - first * first) % Q
    difference = int(fmpz(difference_squared).sqrtmod(Q))
    inverse_two = (Q + 1) // 2
    return sorted((first + sign * difference) * inverse_two % Q for sign in (1, -1))


def scale():
    factors = family()
    w = prod(factors)
    other = prod(f + 1 for f in factors) - w
    assert w.bit_length() == 3225 and other.bit_length() == 3105 and (other << 100) < w
    assert (
        all(f % 6 == 1 for f in factors)
        and M % 2 == 0
        and M >= 4
        and w.bit_length() < M
    )
    assert 2 * (1 << WIDTH) < Q and fmpz(Q).is_prime()
    assert M - 4 > 320_000_000 and 9**5 < 2**16
    # With at least N/10 digits, a single residue appears less than 4/10^8 of the time.
    assert 729 * 4 < 100_000_000 // 100 and M + w.bit_length() < 2**29
    generator = Random(352617)
    cases = [[], [0], [(1 << WIDTH) - 1], [0, (1 << WIDTH) - 1]]
    for size in (1, 2, 3, 24):
        for _ in range(128):
            cases.append(sorted(generator.sample(range(1 << WIDTH), size)))
    for labels in cases:
        residue = sum(tag(j, factors) for j in labels) % Q**3
        assert residue % Q == len(labels)
        if len(labels) <= 2:
            assert recover(residue) == labels
    assert (1 << 26) < Q < 1 << 28 and (Q**3).bit_length() == 82
    print("Degree tag checks, at most two", len(cases), sum(len(c) <= 2 for c in cases))
    print(
        "T bits, largest N bits, other degree bits",
        M - 2 + w.bit_length(),
        M + w.bit_length(),
        M + other.bit_length(),
    )


def insert(rows, vector):
    """Append one independent binary row in echelon form."""
    while vector:
        pivot = vector.bit_length() - 1
        if pivot not in rows:
            rows[pivot] = vector
            return
        vector ^= rows[pivot]


def ranks():
    """Build both halves of the 2^28-word trial as spans of binary vectors."""
    labels = (17, 113)
    total = sum(labels)
    rng = Random(765535)

    def half(order, negative):
        basis = {}
        start = 0 if negative else 1
        insert(basis, (1 | (1 << 17)) << start)
        for j in order:
            shifts = [((-8 if negative else 8) * pow(9, j, n)) % n for n in labels]
            for x in list(basis.values()):
                y = 0
                for n, k, pos in zip(labels, shifts, (0, 17)):
                    mask = (1 << n) - 1
                    piece = (x >> pos) & mask
                    y |= (((piece << k) & mask) | (piece >> (n - k))) << pos
                assert y.bit_length() <= total
                insert(basis, y)
        return list(basis.values())

    orders = [list(range(28)), list(range(0, 28, 2)) + list(range(1, 28, 2))]
    for _ in range(30):
        orders.append(rng.sample(range(28), 28))
    counts = Counter()
    for order in orders:
        lrows = half(order[:14], False)
        rrows = half(order[14:], True)
        inner = {}
        for row in lrows:
            insert(
                inner,
                sum(((row & col).bit_count() % 2) << i for i, col in enumerate(rrows)),
            )
        counts[len(inner)] += 1
    print("Binary cut ranks", dict(counts))
    assert counts == {128: 32}


def diffusion():
    """Compare exact integer counts to the uniform distribution, without floats."""
    for n in (17, 65, 113, 209):
        counts = [0] * n
        counts[1] = 1
        weight = 8 % n
        digits = 1024
        for _ in range(digits):
            counts = [value + counts[i - weight] for i, value in enumerate(counts)]
            weight = (9 * weight) % n
        assert sum(counts) == 1 << digits
        assert sum((value & 1) << i for i, value in enumerate(counts)) == digit_row(
            n, digits
        )
        length = 1
        power = 1
        while power < n:
            length += 1
            power *= 9
        error = max(abs(n * value - (1 << digits)) for value in counts)
        proved = digits // length // 16
        assert 0 < error << proved < n << digits
        observed = digits - (error // n).bit_length()
        print("N, guaranteed and observed error bits", n, proved, observed)
    # cos(pi/10)^2=(5+sqrt(5))/8, sqrt(5)<9/4.
    assert 2 * 29**8 < 32**8
    assert 3 * ((1 << 27) - 1) > M + 3225
    assert M + 3224 - 2 - 27 - 4 == 332196007


def main():
    start = process_time()
    controls()
    print("Coefficient rolls CPU seconds", process_time() - start)
    start = process_time()
    batches()
    print("Group products CPU seconds", process_time() - start)
    scale()
    ranks()
    diffusion()


if __name__ == "__main__":
    main()
