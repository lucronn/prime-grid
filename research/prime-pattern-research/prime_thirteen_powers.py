"""Recover an unordered set of thirteen primes from power sums."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from math import comb, isqrt, prod
from pathlib import Path
from subprocess import run
from sys import argv

from prime_thirteen_directions import windows
from prime_thirteen_moments import CENTER, STEP, UNIT, fourth_shapes, prime, sums
from prime_thirteen_norm import norm

INDICES = range(-6, 7)
LINE = tuple(CENTER + i*STEP for i in INDICES)
PRIMES = (2, 3, 5, 7, 11, 13)


def bounded_counts(size, total):
    if size == 0:
        yield ()
        return
    for n in range(total+1):
        for tail in bounded_counts(size-1, total-n):
            yield (n,) + tail


def patterns(p, degree):
    """Normalize deviations by c mod p. Solve for the first k+1 counts by interpolation."""
    # Positions cannot equal -1. The count at each pivot is recovered by summing
    # the corresponding Lagrange polynomial over the thirteen residues.
    pivots = range(min(degree+1, p-1))
    free = range(len(pivots), p-1)
    weights = []
    for x in pivots:
        other = set(pivots) - {x}
        inverse = pow(prod(x-y for y in other), -1, p)
        weights.append([inverse*prod(z-y for y in other) % p for z in free])
    for tail in bounded_counts(len(free), 13):
        base = [(13*(i == 0)-sum(n*a for n, a in zip(tail, row, strict=True))) % p
                for i, row in enumerate(weights)]
        extra = 13-sum(base)-sum(tail)
        if extra < 0:
            continue
        assert extra % p == 0
        for add in bounded_counts(len(pivots)-1, extra//p):
            lift = (*add, extra//p-sum(add))
            counts = [a+p*b for a, b in zip(base, lift, strict=True)] + list(tail)
            row = tuple(x for x, n in enumerate(counts) for _ in range(n))
            assert len(row) == 13
            if all(sum(x**j for x in row) % p == 0 for j in range(1, degree+1)):
                yield row


def lifts(row, p):
    """A stationary polynomial detects impossible repeated residue classes."""
    used = sorted(set(row) - {0})
    if len(used) not in (1, 2):
        return True
    if len(used) == 1:
        a, = used
        def test(x):
            return x*x*(3*a-2*x)
    else:
        a, b = used
        def test(x):
            return x*x*(3*x*x-4*(a+b)*x+6*a*b)
    modulus = 27 if p == 3 else p*p
    for r in {0, *used}:
        assert all((test(x)-test(r)) % modulus == 0 for x in range(r, modulus, p))
    return sum(test(x) for x in row) % modulus == 0


def restrictions(degree):
    assert CENTER-isqrt(182*STEP**2) > 13
    remaining = {}
    for p in PRIMES:
        raw = set(patterns(p, degree))
        remaining[p] = {t for t in raw if lifts(t, p)}
        print("Powers, prime, patterns before/after lifting",
              degree, p, len(raw), len(remaining[p]))
        if p <= {4: 7, 5: 11, 6: 13}[degree]:
            assert remaining[p] == {(0,)*13}
    return remaining


def balanced(groups):
    """Keep all selections for a given residue together."""
    parts = [[], []]
    sizes = [1, 1]
    for group in sorted(groups, key=len, reverse=True):
        i = int(sizes[0] > sizes[1])
        parts[i].append(group)
        sizes[i] *= len(group)
    return parts if sizes[0] <= sizes[1] else parts[::-1]


def solve(groups, target):
    left, right = balanced(groups)
    table = {}
    for blocks in product(*left):
        points = sum(blocks, ())
        table.setdefault(sums(points, len(target)), []).append(points)
    for blocks in product(*right):
        points = sum(blocks, ())
        actual = sums(points, len(target))
        need = tuple(a-b for a, b in zip(target, actual, strict=True))
        for other in table.get(need, ()):
            yield tuple(sorted(points+other))


def unrestricted(rows):
    # A separate implementation improves this simple fourth-power bound to 85.
    target = sums(tuple(i*13 for i in INDICES))
    bound = isqrt(isqrt(target[3]))
    assert bound == 106
    options = {r: [y for y in range(-bound, bound+1)
                   if y % 13 == r and prime(CENTER+UNIT*y)] for r in range(13)}
    multiplier = CENTER*pow(UNIT, -1, 13)
    feasible = volume = 0
    results = []
    for row in rows:
        need = Counter(x*multiplier % 13 for x in row)
        count = prod(comb(len(options[r]), n) for r, n in need.items())
        if count:
            feasible += 1
            volume += count
            groups = [list(combinations(options[r], n)) for r, n in need.items()]
            for answer in solve(groups, target):
                values = tuple(CENTER+UNIT*y for y in answer)
                assert len(set(values)) == 13 and sums(values) == sums(LINE)
                results.append(values)
    print("Primes, feasible patterns, possible subsets, solutions",
          sum(map(len, options.values())), feasible, volume, results)
    assert results == [LINE]


def on_rows():
    # Four powers already force offsets divisible by 210. Keep all such primes
    # in the prescribed rows and allow fully asymmetric changes.
    scale = 210
    bound = 12
    groups = [[(i*143+z,) for z in range(-bound, bound+1)
               if prime(CENTER+i*STEP+scale*z)] for i in INDICES]
    target = sums(tuple(i*143 for i in INDICES), 4)
    found = list(solve(groups, target))
    assert found == [tuple(i*143 for i in INDICES)]
    print("Four powers with rows, radius, combinations, solutions",
          (bound+1)*scale-1, prod(map(len, groups)), len(found))


def substitutions(answers):
    original = set(range(-78, 79, 13))
    preserved = Counter()
    moves = set()
    pivots = Counter()
    for t in answers:
        common = original.intersection(t)
        preserved[len(common)] += 1
        if len(common) != 7:
            continue
        old = original - common
        new = set(t) - common
        assert sum(old) == sum(new) and sum(old) % 6 == 0
        pivot = sum(old)//6
        pivots[pivot] += 1
        triples = []
        for group in (old, new):
            u, v, w = sorted(z-pivot for z in group if z > pivot)
            assert {pivot-x for x in (u, v, w)} <= group and u+v == w
            triples.append((u, v))
        assert norm(*triples[0]) == norm(*triples[1])
        moves.add(tuple(triples))
    print("Overlap, pivots, distinct moves", sorted(preserved.items()), sorted(pivots.items()), len(moves))
    scores = Counter()
    for first, step in windows():
        for t in answers:
            if set(t) == original:
                continue
            values = tuple(first+6*step+(step//13)*x for x in t)
            score = sum(map(prime, values))
            scores[score] += 1
            if score == 13:
                assert sums(values) == sums(tuple(first+i*step for i in range(13)))
                print("Scaled hit", first, step, t)
    print("Scaled results", sorted(scores.items()))


def every_center(rows, binary):
    # All possible nonzero center classes modulo 13. Here the entries are y,
    # not normalized by the center. Some patterns work for several centers.
    all_rows = {tuple(sorted(k*x % 13 for x in row)) for row in rows for k in range(1, 13)}
    assert len(all_rows) == 53
    data = "".join(" ".join(map(str, t))+"\n" for t in sorted(all_rows))
    output = run([str(Path(binary).resolve())], text=True, input=data, capture_output=True, check=True)
    print(output.stderr.strip())
    answers = [tuple(map(int, line.split())) for line in output.stdout.splitlines()]
    assert len(answers) == len(set(answers))
    target = sums(tuple(13*i for i in INDICES))
    for t in answers:
        assert len(set(t)) == len(t) == 13 and sums(t) == target
        assert any(all((r+UNIT*y) % 13 for y in t) for r in range(1, 13))
    symmetric = {tuple(sorted((0, *t, *(-v for v in t)))) for t in fourth_shapes()}
    print("Every center, solutions, reflected", len(answers), len(set(answers) & symmetric))
    normalized = "".join(" ".join(map(str, t))+"\n" for t in sorted(answers))
    digest = sha256(normalized.encode()).hexdigest()
    print("SHA-256", digest)
    assert digest == "86df5e4f0db4e1f5f218e15d2a014677e6a24784f6391a690d2f54c85f37003f"
    survivors = [t for t in answers if all((CENTER+UNIT*y) % 13 for y in t)]
    through_83 = [t for t in survivors if all((CENTER+UNIT*y) % d for y in t for d in range(2, 84))]
    print("At saved center, through 13 and 83", len(survivors), len(through_83))
    near = Counter(sum(prime(CENTER+UNIT*y) for y in t) for t in survivors)
    print("Survivor prime counts", sorted(near.items()))
    print("Through 83", through_83)
    substitutions(answers)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    restrictions(6)
    rows = restrictions(5)[13]
    unrestricted(rows)
    restrictions(4)
    on_rows()
    if len(argv) > 1:
        every_center(rows, argv[1])
