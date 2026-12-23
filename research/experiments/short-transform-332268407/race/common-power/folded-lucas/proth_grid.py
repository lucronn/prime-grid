"""Certificates of inconsistency for exact sign rules on rational intervals."""

from collections import defaultdict

from proth_fold import DIVISORS, inversions, prefix

# Every integer in the target list is 1 modulo STEP and 2 modulo 3.
STEP = (1 << 20) * 5**10


def surrogate(residue, modulus):
    multiplier = (residue - 1) * pow(STEP, -1, modulus) % modulus
    return 1 + multiplier * STEP


def inputs(max_three, side):
    return sorted((2**a * 3**b * 5**c, a, b, c)
                  for b in range(side, max_three + 1, 2)
                  for a in range(13) for c in range(10))


def features(p, z, grid):
    return sum(prefix(p * j // grid, 2 * z, p) << j for j in range(1, grid // 2))


def alternate_prefix(count, multiplier, p):
    """Euclidean floor sum with general offset, including the zero term."""
    length = count + 1
    offset = result = 0
    while True:
        whole, multiplier = divmod(multiplier, p)
        result += whole * length * (length - 1) // 2
        carry, offset = divmod(offset, p)
        result += carry * length
        height = multiplier * length + offset
        if height < p:
            return result % 2
        length, offset = divmod(height, p)
        p, multiplier = multiplier, p


def verify(p, grid, selected):
    """Check a parity contradiction at a second representative of the class."""
    parity = [0] * (grid // 2)
    tag_count = defaultdict(int)
    response = 0
    for z, a, b, c in selected:
        for j in range(1, grid // 2):
            parity[j] ^= alternate_prefix(p * j // grid, 2 * z, p)
        tag_count[a % 2, c % 2, inversions(z, p) % 8] += 1
        response ^= (b // 2) % 2
    assert not any(parity) and all(count % 2 == 0 for count in tag_count.values())
    assert response == 1


def contradiction(residue, grid, side, max_three):
    modulus = 3**max_three
    p = surrogate(residue, modulus)
    labels = inputs(max_three, side)
    basis = {}
    for index, (z, a, b, c) in enumerate(labels):
        assert p > 2*z and (STEP * modulus) % (32*z) == 0
        inv = inversions(z, p)
        assert inv % 2 == side
        tag = (inv // 2) % 4 + 4*(a % 2) + 8*(c % 2)
        row = features(p, z, grid) | (1 << (grid // 2 + tag)) | ((b // 2) % 2)
        witness = 1 << index
        while row > 1:
            pivot = row.bit_length()
            if pivot not in basis:
                basis[pivot] = row, witness
                break
            other, indices = basis[pivot]
            row ^= other
            witness ^= indices
        if row == 1:
            selected = [entry for i, entry in enumerate(labels) if witness >> i & 1]
            verify(p + STEP*modulus, grid, selected)
            return len(selected), z
    raise AssertionError((residue, grid, side))


def lookup(p, z):
    bits = sum(prefix(p // d, 2*z, p) << i for i, d in enumerate(DIVISORS))
    return bits, inversions(z, p) % 8


def collision(residue):
    p = surrogate(residue, 243)
    first = {}
    for z, a, b, c in sorted(inputs(5, 0) + inputs(5, 1)):
        assert p > 2*z and (STEP * 243) % (32*z) == 0
        key = a % 2, b % 2, c % 2, lookup(p, z)
        if key not in first:
            first[key] = z, (b // 2) % 2
        old, sign = first[key]
        if sign != (b // 2) % 2:
            other = p + 243*STEP
            assert lookup(other, old) == lookup(other, z) == key[-1]
            return old, z
    raise AssertionError(residue)


def controls():
    checks = 0
    for p in (17, 41, 89, 113, 257):
        for z in range(1, p):
            for j in range(1, 96):
                count = p * j // 192
                raw = sum(2 * (x*z % p) > p for x in range(1, count+1))
                assert raw % 2 == alternate_prefix(count, 2*z, p) == prefix(count, 2*z, p)
                checks += 1
    return checks


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    print("brute-force prefix checks", controls())
    for grid, side, bmax in ((192, 0, 4), (96, 1, 3)):
        rows = [contradiction(r, grid, side, bmax) for r in range(2, 3**bmax, 3)]
        print("grid, side, cases, largest witness, largest z", grid, side,
              len(rows), max(n for n, z in rows), max(z for n, z in rows))
    pairs = [collision(r) for r in range(2, 243, 3)]
    print("lookup cases, distinct pairs, largest z", len(pairs), len(set(pairs)),
          max(z for old, z in pairs))
