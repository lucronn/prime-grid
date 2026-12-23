"""Exact small signed gate and determinant controls for relations.md."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product


def two_primary(matrix):
    """Return v₂(det) and the log₂ exponent of the 2-primary cokernel."""
    valuation = exponent = 0
    while matrix:
        pivot = next(((i, j) for i, row in enumerate(matrix)
                      for j, x in enumerate(row) if x % 2), None)
        if pivot is None:
            if any(not any(row) for row in matrix):
                return None
            matrix = [[x//2 for x in row] for row in matrix]
            valuation += len(matrix)
            exponent += 1
            continue
        # Elimination with an odd pivot is invertible over the 2-adic integers.
        i, j = pivot
        lead = matrix[i]
        matrix = [[lead[j]*x-row[j]*lead[v] for v, x in enumerate(row) if v != j]
                  for u, row in enumerate(matrix) if u != i]
    return valuation, exponent


def gate(n, i, j, k):
    row = [0]*(n+1)
    row[i] += 1
    row[j] += 1
    row[k] -= 1
    values = tuple(row[1:])
    return max(values, tuple(-x for x in values))


def graph_statistics(outputs):
    cycles = set()
    height = 0
    for start in range(1, len(outputs)+1):
        vertex = start
        path = []
        while vertex and vertex not in path:
            path.append(vertex)
            vertex = outputs[vertex-1]
        length = path.index(vertex) if vertex else len(path)
        cycles.update(path[length:])
        height = max(height, length)
    return len(outputs)-len(cycles), height


def gate_controls():
    counts = Counter()
    for n in range(1, 6):
        nodes = range(1, n+1)
        vertices = range(n+1)
        if n <= 3:
            rows = {gate(n, i, j, k) for i, j in combinations_with_replacement(vertices, 2)
                    for k in vertices}
            rows.discard((0,)*n)
            ladders = {frozenset(gate(n, i, i, j) for i, j in zip(path, path[1:]+(0,)))
                       for path in permutations(nodes)}
            for matrix in combinations(sorted(rows), n):
                invariants = two_primary(matrix)
                if invariants is None:
                    continue
                counts["full rank systems"] += 1
                valuation, exponent = invariants
                assert exponent <= valuation <= n
                assert (exponent == n) == (frozenset(matrix) in ladders)
                counts["minimal ladders"] += exponent == n
        for outputs in product(vertices, repeat=n):
            matrix = [gate(n, i, i, j) for i, j in zip(nodes, outputs)]
            assert two_primary(matrix) == graph_statistics(outputs)
            counts["functional graphs"] += 1
    example = [(4, 4, 1), (1, 4, 2), (2, 3, 0), (1, 2, 3)]
    assert two_primary([gate(4, *edge) for edge in example]) == (3, 3)
    # x₄ = 3 has order 16 modulo 17. Its sign is forced by the final comparison.
    x = (1, 9, 10, 12, 3)
    assert all((x[i]*x[j] - sign*x[k]) % 17 == 0
               for (i, j, k), sign in zip(example, (1, 1, 1, -1)))
    print("gate controls", dict(counts))


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def vertices(n):
    """Twice each residual row vertex after eliminating marked doublings."""
    rows = set()
    for i, j, k in product(range(n+1), repeat=3):
        row = [0]*(n+1)
        if i == j:
            row[i] = 3
        else:
            row[i] = row[j] = 2
        row[k] -= 2
        rows.add(tuple(row[1:]))
    for row in rows:
        assert dot(row, row) <= 13
        assert 3*dot(row, row) + sum(row)**2 <= 40
    return sorted(rows)


def gram_prefixes(n):
    """Count qualifying unordered prefixes by fraction-free Gram elimination."""
    threshold = 2**(4*n-2)
    rows = [v for v in vertices(n) if dot(v, v)*13**(n-1) >= threshold]
    counts = [0]*n

    def extend(gram, previous, depth):
        scale = 13**(n-depth-1)
        needed = (threshold + scale-1)//scale
        for index, row in enumerate(gram):
            determinant = row[index]
            if determinant < needed:
                continue
            counts[depth] += 1
            if depth+1 == n:
                continue
            # Only carry rows that could still reach the threshold on the next step.
            keep = [j for j in range(index+1, len(gram))
                    if (gram[j][j]*determinant-row[j]**2)*13**(n-depth-2)
                    >= previous*threshold]
            if keep:
                updated = [[(gram[i][j]*determinant-row[i]*row[j])//previous
                            for j in keep] for i in keep]
                extend(updated, determinant, depth+1)

    extend([[dot(a, b) for b in rows] for a in rows], 1, 0)
    assert bool(counts[-1]) == (n == 3)
    print("residual dimension, surviving Gram prefixes", n, counts)


if __name__ == "__main__":
    gate_controls()
    assert 4*5**4*3 < (3+4)*6**4
    for dimension in range(3, 7):
        gram_prefixes(dimension)
