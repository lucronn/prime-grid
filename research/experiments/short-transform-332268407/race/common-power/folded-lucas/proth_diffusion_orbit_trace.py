"""Independent point counts and periodic lifts for the inverse-square orbit law."""

from time import process_time

from flint import ctx, nmod_poly


# Coefficients of monic irreducibles in binary, indexed by extension degree.
POLYNOMIALS = (0, 0b11, 0b111, 0b1011, 0b10011, 0b100101, 0b1000011, 0b10000011)
BITS = 40
MODULUS = 1 << (BITS + 2)


def field_tables(r):
    """Use XOR for field addition. The lifted arithmetic below uses FLINT instead."""
    q = 1 << r

    def times(a, b):
        result = 0
        while b:
            if b & 1:
                result ^= a
            b >>= 1
            a <<= 1
            if a >= q:
                a ^= POLYNOMIALS[r]
        return result

    table = [[times(a, b) for b in range(q)] for a in range(q)]
    # A finite quotient ring in which multiplication by each nonzero value permutes.
    assert all(len(set(row)) == q for row in table[1:])
    squares = [row[i] for i, row in enumerate(table)]
    signs = []
    for x in range(q):
        trace = 0
        y = x
        for _ in range(r):
            trace ^= y
            y = squares[y]
        assert y == x and trace in (0, 1)
        signs.append(1 - 2 * trace)
    return table, squares, signs


def traces(r):
    q = 1 << r
    table, square, signs = field_tables(r)
    # Each affine point occurs on precisely one member of the family.
    counts = [1] * q
    for x in range(q):
        cube = table[x][square[x]]
        for y in range(q):
            t = square[y] ^ table[x][y] ^ cube
            counts[t] += 1
    inverses = [row.index(1) for row in table[1:]]
    values = []
    for t in range(q):
        kl = sum(signs[x ^ table[t][inverse]] for x, inverse in enumerate(inverses, 1))
        a = q + 1 - counts[t]
        assert a == -kl
        if t:
            assert counts[t] % 4 == 0 and a * a <= 4 * q
        values.append(a)
    return square, values


def lifted_cycle(t, square, r, polynomial):
    """Lift all r coordinates together, without using roots of a point-count polynomial."""
    values = []
    for _ in range(r):
        values.append(nmod_poly([(t >> i) & 1 for i in range(r)], MODULUS))
        t = square[t]

    def advance(current):
        row = []
        for i, z in enumerate(current):
            term = current[i - 1] * (1 + 4 * z) % polynomial
            row.append(term * term % polynomial)
        return row

    for _ in range(BITS + 1):
        values = advance(values)
    assert values == advance(values)
    return values


def orbit_values(values, polynomial):
    positive = negative = nmod_poly([1], MODULUS)
    total = nmod_poly([], MODULUS)
    for z in values:
        positive = positive * (1 + 4 * z) % polynomial
        negative = negative * (1 - 4 * z) % polynomial
        step = (16 * z * z) % polynomial
        term = z
        for j in range((BITS + 3) // 4):
            total += term * pow(2 * j + 1, -1, MODULUS)
            term = term * step % polynomial
    assert total * 4 == 4 * int(total[0]) % MODULUS
    return positive, negative, int(total[0]) % (1 << BITS)


def unit_root(a, q, bits=BITS):
    """Hensel-Newton iteration for the odd root, allowing two guard bits."""
    modulus = 1 << (bits + 2)
    value = 1
    while True:
        error = (value * value - a * value + q) % modulus
        if not error:
            return value
        value = (value - error * pow(2 * value - a, -1, modulus)) % modulus


def negative_log_quarter(value, bits=BITS):
    """Compute -log(1+4h)/4, with exact removal of powers of two."""
    assert value % 4 == 1
    h = (value - 1) // 4
    total = 0
    modulus = 1 << bits
    for j in range(1, bits + 1):
        shift = (j & -j).bit_length() - 1
        exponent = 2 * (j - 1) - shift
        if exponent < bits:
            total += (pow(-h, j, modulus) * pow(j >> shift, -1, modulus)) << exponent
    return total % modulus


def check(r):
    q = 1 << r
    square, trace = traces(r)
    polynomial = nmod_poly([(POLYNOMIALS[r] >> i) & 1 for i in range(r + 1)], MODULUS)
    log_by_count = {}
    directions = short_checks = 0
    for t in range(q):
        orbit = lifted_cycle(t, square, r, polynomial)
        positive, negative, total = orbit_values(orbit, polynomial)
        if not t:
            assert positive == negative == 1 and total == 0
            continue
        alpha = unit_root(trace[t], q)
        assert positive == alpha
        assert negative == pow(alpha, 3, MODULUS)
        ratio = int(positive[0]) * pow(int(negative[0]), -1, MODULUS) % MODULUS
        assert ratio == pow(alpha, -2, MODULUS)
        directions += int(ratio != pow(alpha, 2, MODULUS))
        assert total == negative_log_quarter(alpha)
        quarter = (q + 1 - trace[t]) // 4
        assert (total - quarter) % 2 == 0
        assert log_by_count.setdefault(quarter, total) == total
        if r >= 3:
            low_bits = 1 << (r - 2)
            assert (total - negative_log_quarter(trace[t])) % low_bits == 0
            short_checks += 1
        if r == 1:
            print("Field two, point count, alpha, product ratio, log sum",
                  q + 1 - trace[t], alpha, ratio, total)
    for n, first in log_by_count.items():
        for k, second in log_by_count.items():
            delta = first - second
            assert delta & -delta == (n - k) & (k - n)
    assert directions == q - 1
    print("Degree, nonsingular parameters, distinct directions, shorter checks",
          r, q - 1, directions, short_checks)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    for degree in range(1, len(POLYNOMIALS)):
        check(degree)
    print("CPU seconds", round(process_time() - start, 4))
