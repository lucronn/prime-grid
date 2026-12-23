"""Exact signed-walk, order and exponentiation controls for literal_paths.md."""

from collections import Counter
from itertools import combinations
from math import gcd, lcm, prod

from overlap_check import factor
from structure import primes_through


def eliminate(rows):
    """Independent row and column indices, and a primitive first dependency."""
    basis = {}
    selected = []
    width = len(rows[0]) if rows else 0
    for i, row in enumerate(rows):
        work = list(row)+[int(j == i) for j in range(len(rows))]
        for j in range(width):
            if work[j] == 0:
                continue
            if j not in basis:
                basis[j] = work
                selected.append(i)
                break
            pivot = basis[j]
            work = [pivot[j]*x-work[j]*y for x, y in zip(work, pivot)]
            common = gcd(*work)
            if common > 1:
                work = [x//common for x in work]
        else:
            return selected, list(basis), work[width:]
    return selected, list(basis), []


def walks(edges):
    """Nonbacktracking walk counts from the adjacency matrix of a multigraph."""
    adjacency = [[0]*4 for _ in range(4)]
    for i, j, _ in edges:
        adjacency[i][j] += 1
        adjacency[j][i] += 1
    degrees = [sum(row) for row in adjacency]
    previous = [[int(i == j) for j in range(4)] for i in range(4)]
    current = adjacency
    for k in range(2, 6):
        following = [[sum(row[v]*adjacency[v][j] for v in range(4))
                      - previous[i][j]*(degrees[j]-int(k > 2))
                      for j in range(4)] for i, row in enumerate(current)]
        if k >= 3:
            yield k, max(map(max, following))
        previous, current = current, following


def graph_controls():
    edges = [(i, j, sign) for i, j in combinations(range(4), 2) for sign in (-1, 1)]
    rows = [[int(i == v)-sign*int(j == v) for v in range(4)] for i, j, sign in edges]
    short = [False]*(1 << len(edges))
    totals = Counter()
    for mask in range(len(short)):
        indices = [i for i in range(len(edges)) if mask & (1 << i)]
        if any(short[mask ^ (1 << i)] for i in indices):
            short[mask] = True
        else:
            # All proper subsets are independent. Check a minimal integer relation.
            _, _, relation = eliminate([rows[i] for i in indices])
            if relation:
                assert sum(map(abs, relation)) <= 6
                assert all(sum(c*rows[i][j] for c, i in zip(relation, indices)) == 0
                           for j in range(4))
                short[mask] = True
                totals["circuits"] += 1
        for k, maximum in walks([edges[i] for i in indices]):
            if not short[mask]:
                assert maximum <= 2
                totals["admissible"] += 1
                totals["two walks"] += maximum == 2
            elif maximum > 2:
                totals["excluded violations"] += 1
            totals["all"] += 1
    print("signed walk checks", dict(totals))


def signed_order(a, n, parts, primes):
    value = prod((p-1)*p**(e-1) for p, e in parts)
    for p, e in factor(value, primes):
        for _ in range(e):
            if pow(a, value//p, n) not in (1, n-1):
                break
            value //= p
    assert pow(a, value, n) in (1, n-1)
    return value


def packing(n, d, parts):
    square = prod(p**(e//2) for p, e in parts)
    radical = prod(p for p, _ in parts)
    assert n//radical <= square**2
    c = n//square**2
    assert sum((c*x*x-1) % d == 0 for x in range(1, d, 2)) == 4
    groups = [(p,) for p, _ in parts]
    if groups[-1][0] > d:
        return groups[-1]
    while len(groups) > 1:
        groups.sort(key=prod)
        if prod(groups[0])*prod(groups[1]) > d:
            break
        groups.append(groups.pop(0)+groups.pop(0))
    assert len(groups) <= 3
    selected = max(groups, key=prod)
    assert prod(selected)**3 >= radical and prod(selected) <= d
    return selected


def determinant(matrix):
    """Fraction-free determinant. The selected square minor is nonsingular."""
    sign = previous = 1
    for j in range(len(matrix)-1):
        if not matrix[j][j]:
            i = next(i for i in range(j+1, len(matrix)) if matrix[i][j])
            matrix[j], matrix[i] = matrix[i], matrix[j]
            sign = -sign
        pivot = matrix[j][j]
        for i in range(j+1, len(matrix)):
            for k in range(j+1, len(matrix)):
                value = matrix[i][k]*pivot-matrix[i][j]*matrix[j][k]
                assert value % previous == 0
                matrix[i][k] = value//previous
        previous = pivot
    return sign*matrix[-1][-1]


def path(n, a, exponent):
    value = a
    operations = []
    for digit in bin(exponent)[3:]:
        for right in ((value, a) if digit == "1" else (value,)):
            residue = value*right % n
            output = min(residue, n-residue)
            operations.append((value, right, output))
            value = output
    assert pow(a, exponent, n) in (value, n-value)
    return operations, value


def path_control(n, a, s, order, primes, totals):
    exponent = (n-1)//2
    operations, end = path(n, a, exponent)
    labels = {z for triple in operations for z in triple}
    facts = {z: dict(factor(z, primes)) for z in labels}
    support = sorted({p for row in facts.values() for p in row})
    vectors = {z: [row.get(p, 0) for p in support] for z, row in facts.items()}
    rows = [[x+y-z for x, y, z in zip(vectors[left], vectors[right], vectors[out])]
            for left, right, out in operations]
    # Select a row basis independently of the input vector.
    selected = []
    for row in rows:
        if not eliminate(selected+[row])[2]:
            selected.append(row)
    rank = len(selected)
    _, columns, dependency = eliminate(selected+[vectors[a]])

    def minor(data):
        return abs(determinant([[row[j] for j in columns] for row in data]))

    if dependency:
        value = minor(selected)
        assert value % order == 0
        totals["torsion"] += 1
    else:
        value = minor(selected+[vectors[end]])
        assert value == exponent*minor(selected+[vectors[a]])
        totals["independent input"] += 1
    t = len(columns)
    assert value > 0 and t in (rank, rank+1)
    upper = sum((x-1).bit_length() for x in labels)
    lower = prod(t*(support[j].bit_length()-1) for j in columns)
    assert value*lower <= (3*upper)**t
    for k in (3, 4, 5):
        w = sum(x**(2*k) >= 2**(2*s-2) for x in labels)
        f = (k-1)//2
        excess = max(0, 2*f*rank - (3*f+2)*w)
        assert excess**k <= 2*w*(f*w)**k
        totals["height cutoffs"] += 1
    totals["paths"] += 1
    totals["failed final comparison"] += pow(a, exponent, n) != n-1


def power_controls():
    primes = primes_through(512)
    totals = Counter()
    for s in (5, 6, 7, 9):
        d = 2**s
        for k in range(d//2+1, d, 2):
            n = k*d+1
            parts = factor(n, primes)
            subset = packing(n, d, parts)
            totals["packings"] += 1
            totals["multiple factors in group"] += len(subset) > 1
            for a in (3, 5):
                if gcd(n, a) > 1:
                    continue
                order = signed_order(a, n, parts, primes)
                local = [signed_order(a, p, [(p, 1)], primes) for p in subset]
                sizes = [p-1 for p in subset]
                assert order % lcm(*local) == 0
                assert prod(local)*lcm(*sizes) <= prod(sizes)*lcm(*local)
                path_control(n, a, s, order, primes, totals)
    print("complete paths", dict(totals))


if __name__ == "__main__":
    graph_controls()
    power_controls()
