"""Check the small and symbolic controls in sparse_ratio.md."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import factorial, gcd, lcm, prod

from shared import M, multiplier
from sparse_ratio import HEIGHT_PRIME, cluster_gap


def fourth_power(coefficients, k):
    """Compute a fourth power modulo R^4+k."""
    for _ in range(2):
        square = [0] * 4
        for i, a in enumerate(coefficients):
            for j, b in enumerate(coefficients):
                wrap, position = divmod(i + j, 4)
                square[position] += a * b * (-k)**wrap
        coefficients = square
    return coefficients


def fraction(coefficients, shift, m, k):
    """Write 2^shift times a quartic in R=2^(-m/4) as shifted terms."""
    wraps, offset = divmod(shift, m)
    numerator = []
    for i, coefficient in enumerate(coefficients):
        if coefficient:
            crossing, e = divmod(offset - i * (m // 4), m)
            a = coefficient * (-1)**wraps * (-k)**(-crossing)
            numerator.append((a, e))
    return numerator, [(k**wraps, 0)]


def quartic_gcd(coefficients, m, k):
    """The resultant is a multiple of the gcd, even for composite N."""
    a, b, c, d = coefficients
    first = a*a - k*c*c + 2*k*b*d
    second = 2*a*c - b*b + k*d*d
    norm = first**2 + k * second**2
    assert norm
    possible = gcd(1 + k * pow(2, m, norm), norm)
    root = -k * pow(2, 3 * (m // 4), possible) % possible
    return gcd(a + root * (b + root * (c + root * d)), possible)


def value(terms, m):
    assert m < 20_000
    return sum(c << e for c, e in terms)


def probe_subsets(coefficients, numerator, m, k, counts, factors):
    indices = [i for i, a in enumerate(coefficients) if a]
    for mask in range(1, 1 << len(indices)):
        subset = [0] * 4
        chosen = []
        for t, i in enumerate(indices):
            if mask & (1 << t):
                subset[i] = coefficients[i]
                chosen.append(numerator[t])
        divisor = quartic_gcd(subset, m, k)
        counts["subsets"] += 1
        if mask == (1 << len(indices)) - 1:
            assert divisor == 1
            counts["unit totals"] += 1
        if divisor > 1:
            assert divisor.bit_length() < m
            factors.add((m, k, divisor))
            counts["nonunit subsets"] += 1
        if m != M:
            assert divisor == gcd(value(chosen, m), 1 + (k << m))
            counts["direct gcds"] += 1


def expansions(parts):
    """Multinomial rows, omitting anchors of P, Q and the next Q."""
    columns = [(group, i) for group, terms in enumerate(parts)
               for i in range(len(terms)) if group == 2 or i]
    for source, output, sign in ((0, 3, 1), (1, 2, -1)):
        terms = parts[source]
        for chosen in combinations_with_replacement(range(len(terms)), 4):
            powers = Counter((source, i) for i in chosen)
            multiplicity = 24 // prod(factorial(n) for n in powers.values())
            c = sign * multiplicity * prod(terms[i][0] for i in chosen)
            exponent = sum(terms[i][1] for i in chosen)
            for j, (a, e) in enumerate(parts[output]):
                row = tuple(powers[col] + (col == (output, j)) for col in columns)
                yield exponent + e, a * c, row


def cluster_equations(parts, m, k):
    terms = list(expansions(parts))
    positions = sorted(e % m for e, _, _ in terms)
    gaps = [(x - y, x) for x, y in zip(positions, [positions[-1] - m] + positions)]
    largest, start = max(gaps)
    gap = cluster_gap(5, 4, 64, k.bit_length())
    assert largest >= gap
    rotated = []
    for e, c, row in terms:
        wraps, r = divmod(e - start, m)
        coefficient = c * (-1 if wraps % 2 else 1) * k**(4 - wraps)
        rotated.append((r, coefficient, row, wraps))
    equations = set()
    previous = None
    total = 0
    for exponent, c, row, wraps in sorted(rotated):
        if previous is None or exponent - previous >= gap:
            assert total == 0
            first = exponent
        else:
            coefficients = tuple(x - y for x, y in zip(row, previous_row))
            equations.add(coefficients + (wraps - previous_wraps,))
        total += c << (exponent - first)
        previous, previous_row, previous_wraps = exponent, row, wraps
    assert total == 0
    return sorted(equations)


def solve(rows):
    """Exact rational row reduction, returning None for a free direction."""
    matrix = [list(map(Fraction, row)) for row in rows]
    width = len(rows[0]) - 1
    rank = 0
    for col in range(width):
        pivot = next((i for i in range(rank, len(rows)) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        divisor = matrix[rank][col]
        basis = [x / divisor for x in matrix[rank]]
        matrix[rank] = basis
        for i, row in enumerate(matrix):
            if i != rank and row[col]:
                matrix[i] = [x - row[col] * y for x, y in zip(row, basis)]
        rank += 1
    assert all(not any(row) for row in matrix[rank:])
    return rank, [row[-1] for row in matrix[:rank]] if rank == width else None


def modular_rank(rows):
    """Insert equations in reverse order, pivoting on their last nonzero entry."""
    basis = {}
    p = HEIGHT_PRIME
    for row in reversed(rows):
        vector = [x % p for x in row[:-1]]
        for i in reversed(range(len(vector))):
            if not vector[i]:
                continue
            if i not in basis:
                inverse = pow(vector[i], -1, p)
                basis[i] = [(x * inverse) % p for x in vector]
                break
            vector = [(x - vector[i] * y) % p for x, y in zip(vector, basis[i])]
    return len(basis)


def perturb(terms):
    result = []
    for i, (coefficient, shift) in enumerate(terms):
        offset = min(shift, 64 - abs(coefficient).bit_length(), 5 + 6 * i)
        result.append((coefficient << offset, shift - offset))
    return result


def check_link(source, output, m, k, counts, moved):
    original = (*source, *output)
    parts = tuple(map(perturb, original)) if moved else original
    equations = cluster_equations(parts, m, k)
    rank, z = solve(equations)
    assert rank == modular_rank(equations) and z is not None
    a, b, _, d = (side[0][1] for side in original)
    anchors = [a, b, 4 * (a - b) + d, d]
    expected = [Fraction(e - anchors[g], m) for g, side in enumerate(original)
                for i, (_, e) in enumerate(side) if g == 2 or i]
    assert z == expected
    if moved:
        assert all(abs(c) < 2**64 for side in parts for c, _ in side)
        counts["moved"] += parts != original
    if m != M:
        modulus = 1 + (k << m)
        x, y, u, v = (value(side, m) for side in parts)
        assert (pow(x, 4, modulus) * v - pow(y, 4, modulus) * u) % modulus == 0
        counts["direct powers"] += 1
    counts["links"] += 1
    counts["equations"] += len(equations)
    start = len(source[0]) + len(source[1]) - 2
    stop = start + len(output[0])
    normalized = [x - z[start] for x in z[start+1:stop]] + z[stop:]
    denominator = lcm(*(x.denominator for x in z))
    return z[:start], normalized, denominator


def control(m, k, sign, shift, counts, factors):
    coefficients = [1, sign, 0, 0]
    states = []
    for _ in range(3):
        state = fraction(coefficients, shift, m, k)
        probe_subsets(coefficients, state[0], m, k, counts, factors)
        states.append(state)
        if len(states) < 3:
            coefficients = fourth_power(coefficients, k)
            shift *= 4
    for reciprocal, moved in product((False, True), repeat=2):
        sequence = [state[::-1] if reciprocal else state for state in states]
        previous = None
        for source, output in zip(sequence, sequence[1:]):
            if any(abs(c) >= 2**64 for side in (*source, *output) for c, _ in side):
                counts["wide links"] += 1
                previous = None
                continue
            initial, final, d = check_link(source, output, m, k, counts, moved)
            if previous:
                last, old_d = previous
                assert last == initial and old_d % d == 0
                counts["joins"] += 1
            previous = final, d


def main():
    counts, factors = Counter(), set()
    for m, j in product((4100, 16388, M), (0, 1)):
        k = multiplier(j)
        for sign, shift in product((-1, 1), (0, 1, m//8 + 1, m//4 - 1)):
            control(m, k, sign, shift, counts, factors)
        parts = ([(5, 0), (5, m//7)], [(1, 0), (1, m//7)], [(625, 0)], [(1, 0)])
        equations = cluster_equations(parts, m, k)
        rank, positions = solve(equations)
        assert rank == modular_rank(equations) == 2 and positions is None
        counts["deficient"] += 1
    # A short fraction can specialize even if both denominator terms fail.
    n = 1 + (27 << 12)
    left, right = 49, 2257 << 3
    assert gcd(left, n) > 1 and gcd(right, n) > 1 and gcd(left + right, n) == 1
    assert 5 * (left + right) * pow(left + right, -1, n) % n == 5
    print(dict(counts))
    print("distinct nonunit subset gcds (m,k,gcd)", sorted(factors))


if __name__ == "__main__":
    main()
