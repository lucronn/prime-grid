"""Classify the 13-prime square-pattern matrices after shuffling their vertices."""

import csv
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path


VERTICES = tuple(range(13))
READS = ((0, 1), (0, 2), (0, 3), (0, 5), (0, 7), (0, 11), (2, 0), (2, 3), (1, 3))
WITNESSES = Path(__file__).with_name('prime_thirteen_residues.csv')


def model(parameters):
    """Expand the nine bits using the square-free parts of distances 1 to 12."""
    a, t, b, c, v2, v3, v5, v7, v11 = parameters
    rows = []
    for i in VERTICES:
        step = c + t*(i*a + i*(i+1)//2)
        minus = a + i*t
        two = v2 + b*i + t*i*(i-1)//2
        three = v3 + i*t
        gaps = (0, 0, two, three, 0, v5, two+three, v7+i*t, two, 0,
                two+v5, v11+i*t, three)
        rows.append(tuple((step + (j < i)*minus + gaps[abs(j-i)]) % 2 if j != i else 0
                          for j in VERTICES))
    return tuple(rows)


def read_code(matrix):
    return sum(matrix[i][j] << bit for bit, (i, j) in enumerate(READS))


def direct_matrix(first, step):
    """Apply Euler's criterion directly to each off-diagonal pair of primes."""
    primes = [first + i*step for i in VERTICES]
    rows = []
    for p in primes:
        signs = [pow(q, p//2, p) for q in primes if q != p]
        assert len(signs) == 12 and set(signs) <= {1, p-1}
        row = [int(sign == p-1) for sign in signs]
        row.insert(len(rows), 0)
        rows.append(tuple(row))
    return tuple(rows)


def witnesses():
    predicted = {read_code(matrix): matrix
                 for matrix in map(model, product((0, 1), repeat=9))}
    assert len(predicted) == 512
    actual = {}
    with WITNESSES.open() as stream:
        for row in csv.DictReader(stream):
            code = int(row['code'])
            matrix = direct_matrix(int(row['first']), int(row['step']))
            assert code not in actual and read_code(matrix) == code
            assert matrix == predicted[code]
            actual[code] = matrix
    assert actual == predicted
    return actual


def refine(matrix, cells):
    """Split vertices by counts of each directed pair type in each current cell."""
    while True:
        parts = []
        for cell in cells:
            if len(cell) == 1:
                parts.append(cell)
                continue
            groups = defaultdict(list)
            for i in cell:
                signature = tuple(
                    tuple(sorted(2*matrix[i][j] + matrix[j][i] for j in other if j != i))
                    for other in cells)
                groups[signature].append(i)
            parts.extend(tuple(groups[key]) for key in sorted(groups))
        if len(parts) == len(cells):
            return parts
        cells = parts


def reordered(matrix, order):
    return tuple(tuple(matrix[i][j] for j in order) for i in order)


def canonical(matrix):
    """Return an invariant ordered matrix and the number of orders giving it.

    Refinement, cell selection and comparing leaves commute with relabeling.
    Every leaf giving the same matrix corresponds to one automorphism. When
    swapping i and j alone is an automorphism, their branches are identical.
    Count these branches by multiplicity, including on the empty graph.
    """
    def interchangeable(i, j):
        return matrix[i][j] == matrix[j][i] and all(
            matrix[i][k] == matrix[j][k] and matrix[k][i] == matrix[k][j]
            for k in VERTICES if k != i and k != j)

    twins = [{j for j in VERTICES if interchangeable(i, j)} for i in VERTICES]

    def visit(cells):
        cells = refine(matrix, cells)
        if len(cells) == 13:
            return reordered(matrix, [cell[0] for cell in cells]), 1
        _, pos = min((len(cell), k) for k, cell in enumerate(cells) if len(cell) > 1)
        cell = cells[pos]
        counts = Counter()
        for i in cell:
            equivalent = twins[i].intersection(cell)
            if i != min(equivalent):
                continue
            split = [(i,), tuple(j for j in cell if j != i)]
            key, count = visit(cells[:pos] + split + cells[pos+1:])
            counts[key] += len(equivalent)*count
        best = min(counts)
        return best, counts[best]

    return visit([VERTICES])


def decode_original(matrix):
    """The hand decoder for a shuffled copy of the saved line, with b=c=1."""
    even = [i for i in VERTICES if any(matrix[i][j] != matrix[j][i] for j in VERTICES)]
    odd = [i for i in VERTICES if i not in even]
    assert len(even) == 7
    by_degree = {(sum(matrix[i]), sum(matrix[i][j] for j in odd)): i for i in odd}
    order = [None]*13
    degrees = [(7, 2), (2, 0), (6, 2), (3, 0), (6, 1), (3, 1)]
    order[1::2] = [by_degree[pair] for pair in degrees]
    by_bits = defaultdict(list)
    for i in even:
        by_bits[''.join(str(matrix[i][j]) for j in order[1::2])].append(i)
    patterns = ['101100', '101001', '001011', '011010', '110010']
    order[2:12:2] = [by_bits[bits][0] for bits in patterns]
    left, right = by_bits['100110']
    if not matrix[left][order[4]]:
        left, right = right, left
    assert matrix[left][order[4]] and matrix[order[4]][right]
    order[0], order[12] = left, right
    return order


def main():
    matrices = witnesses()
    classes = defaultdict(list)
    automorphisms = {}
    reverse = {}
    for code, matrix in matrices.items():
        key, size = canonical(matrix)
        classes[key].append(code)
        automorphisms[code] = size
        backwards = reordered(matrix, VERTICES[::-1])
        reverse[code] = read_code(backwards)
        assert matrices[reverse[code]] == backwards

    breakdown = Counter()
    orders = Counter()
    exceptions = []
    for codes in classes.values():
        size = automorphisms[codes[0]]
        assert all(automorphisms[code] == size and reverse[code] in codes for code in codes)
        breakdown[len(codes), size] += 1
        # Each distinct ordered matrix in a class contributes a full coset.
        orders[len(codes)*size] += len(codes)
        if len({min(code, reverse[code]) for code in codes}) > 1:
            exceptions.append(sorted(codes))

    original = direct_matrix(14_933_623, 30_030)
    code = read_code(original)
    assert matrices[code] == original and automorphisms[code] == 1
    scores = sorted(map(sum, original))
    same_scores = sorted(c for c, matrix in matrices.items() if sorted(map(sum, matrix)) == scores)
    assert same_scores == sorted([code, reverse[code]]) and code != reverse[code]
    for shift in VERTICES:
        shuffled = reordered(original, [(5*i+shift) % 13 for i in VERTICES])
        assert reordered(shuffled, decode_original(shuffled)) == original

    sizes = Counter(map(len, classes.values()))
    assert sizes == {1: 126, 2: 187, 4: 3} and len(exceptions) == 4
    assert orders[2] == 410
    print('Witnesses, directed pairs', len(matrices), 13*12*len(matrices))
    print('Original code, reverse code, sorted outdegrees', code, reverse[code], scores)
    print('Classes by size', len(classes), dict(sorted(sizes.items())))
    print('Reversal-fixed matrices', sum(c == r for c, r in reverse.items()))
    print('Classes by (size, automorphisms)', dict(sorted(breakdown.items())))
    print('Matrices by number of possible orders', dict(sorted(orders.items())))
    print('Classes mixing reversal orbits', sorted(exceptions))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable the classification checks')
    main()
