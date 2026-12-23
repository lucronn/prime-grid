"""Binary rank checks for the degree bound on scattered tripling invariants."""
from itertools import chain, combinations, product
from time import process_time

from grid_census_wordtest import binary_rank


def truth_bits(width, images):
    """Pack the truth table of each output bit into one Python integer."""
    columns = [bytearray(len(images) // 8) for _ in range(width)]
    for index, image in enumerate(images):
        byte, bit = divmod(index, 8)
        while image:
            digit = (image & -image).bit_length() - 1
            columns[digit][byte] |= 1 << bit
            image &= image - 1
    return [int.from_bytes(column, "little") for column in columns]


def monomials(columns, size, degree):
    yield (1 << size) - 1
    for weight in range(1, degree + 1):
        for term in combinations(columns, weight):
            value = term[0]
            for factor in term[1:]:
                value &= factor
            yield value


def carry_checks():
    """Check the two low-word facts and the carry-to-residue correspondence."""
    for degree in range(1, 5):
        width = 3 * degree
        size = 1 << width
        inputs = truth_bits(width, range(size))
        terms = list(monomials(inputs, size, degree - 1))
        residues = [sum(1 << w for w in range(r, size, 3)) for r in range(3)]
        for mask in residues:
            assert binary_rank(term & mask for term in terms) == len(terms)
        for incoming in range(3):
            carries = [0, 0, 0]
            classes = [0, 0, 0]
            for u in range(size):
                carry, w = divmod(3 * u + incoming, size)
                carries[carry] |= 1 << u
                classes[carry] |= 1 << w
            for carry in range(3):
                assert classes[carry] == residues[(incoming - carry * size) % 3]
            # Only constants are common to the two function spaces.
            assert binary_rank(chain(terms, carries)) == len(terms) + 2
        print("degree, low bits, residue restriction rank", degree, width, len(terms))


def difference_checks():
    """Directly test the period implication with short synthetic middle blocks."""
    for degree in range(1, 4):
        # Any A and L with L > A+1 work for this part of the induction.
        a = degree - 1
        length = a + 2
        n = length + 3 * degree
        width = n + 2
        period = 1 << a
        block = 3 << length
        size = 3 << n

        # Row y gives the value Q(y) as a linear form in its coefficients.
        # An input bit set to zero removes every term containing that bit.
        terms = [mask for mask in range(1 << width) if mask.bit_count() <= degree]
        allowed = [sum(1 << i for i, mask in enumerate(terms) if not (mask >> j & 1))
                   for j in range(width)]
        rows = []
        for y in range(size):
            row = (1 << len(terms)) - 1
            for j, mask in enumerate(allowed):
                if not (y >> j & 1):
                    row &= mask
            rows.append(row)

        # Require F(3z+r) = F(3(z mod K)+r) for both r in {0,1}.
        def difference(y):
            return rows[y] ^ rows[y+1]

        constraints = [difference(3*z + r) ^ difference(3*(z % period) + r)
                       for z in range(1 << n) for r in (0, 1)]
        consequences = (rows[y] ^ rows[y + 2*period]
                        for y in range(size) if y % block < block - 2*period)
        rank = binary_rank(constraints)
        assert binary_rank(chain(constraints, consequences)) == rank
        print("degree, middle bits, consecutive-difference rank", degree, n, rank)


def archive_bound():
    exponent = 332_192_807
    for degree in (10_521, 10_522):
        margin = 3 * degree * (degree + 1) // 2
        threshold = (margin + degree) + margin + 2 * degree
        assert threshold == 3 * degree**2 + 6 * degree
        assert (exponent > threshold) == (degree == 10_521)
        print("excluded degree when p exceeds threshold", degree, threshold)


def local_ranks():
    expected = {1: (6, 7), 2: (51, 64), 3: (459, 561), 4: (4044, 4892)}
    for degree, ranks in expected.items():
        width = 4 * degree - 1
        size = 1 << width
        inputs = truth_bits(width, range(size))
        outputs = truth_bits(width + 2, range(0, 3 * size, 3))
        reduced = inputs[:2*degree] + inputs[2*degree+2:]
        image = list(monomials(outputs, size, degree))
        retained = list(monomials(reduced, size, degree))
        full = list(monomials(inputs, size, degree))
        first = binary_rank(chain(image, retained))
        last = binary_rank(chain(image, full))
        print("degree, width, retained rank, full rank, omitted columns",
              degree, width, first, last, len(full) - len(retained))
        assert (first, last) == ranks
        assert last - first == len(full) - len(retained)


def small_cubes():
    for p in (5, 7, 11, 13):
        size = 1 << p
        modulus = size - 1
        inputs = truth_bits(p, range(size))
        full = list(monomials(inputs, size, 4))
        for multiplier in ((3,) if p == 5 else (3, 6)):
            images = [multiplier * x % modulus for x in range(modulus)] + [modulus]
            outputs = truth_bits(p, images)
            ranks = binary_rank(x ^ y for x, y in zip(full, monomials(outputs, size, 4)))
            print("p, multiplier, columns, invariant dimension",
                  p, multiplier, len(full), len(full) - ranks)
            assert len(full) - ranks == (2 if p == 5 else 1)


def guard_checks():
    guards = [(-j - 2, -j - 1, 15 - j, 16 - j) for j in (8, 9)]
    for length in range(1, 5):
        assert all(sum(steps) for steps in product(guards[0], repeat=length))

    # Choose one representative bit at zero. Keep every possible placement
    # of the other bits, including all ways a support can hit zero.
    for p in (17, 19, 23, 29, 31, 37):
        survivors = set()
        for weight in range(1, 5):
            for others in combinations(range(1, p), weight - 1):
                support = frozenset((0, *others))
                if all(any((i + step) % p in support for step in offsets)
                       for i in support for offsets in guards):
                    survivors.add(support)
        print("p, surviving supports containing zero", p, len(survivors))
        if p != 23:
            assert not survivors
            continue

        seed = {0, 3, 10, 13}
        orbit = [frozenset((i + r) % p for i in seed) for r in range(p)]
        assert survivors == {support for support in orbit if 0 in support}
        modulus = (1 << p) - 1
        for r, support in enumerate(orbit):
            x = sum(1 << index for index in support)
            for multiplier, shift in ((3, 0), (6, 1)):
                y = multiplier * x % modulus
                active = {i for i in range(p) if y >> i & 1}
                matches = {j for j, term in enumerate(orbit) if term <= active}
                assert matches == {(r + shift) % p, (r + shift + 1) % p}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    start = process_time()
    carry_checks()
    difference_checks()
    archive_bound()
    local_ranks()
    small_cubes()
    guard_checks()
    print("CPU seconds", process_time() - start)
