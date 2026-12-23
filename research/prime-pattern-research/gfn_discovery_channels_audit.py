"""Exact small checks for noninteractive, one-message-per-seed disclosure."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


MODULI = (8, 10)
ROWS = (
    ((1, 2, 0, 0), (0, 1, 1, 1)),
    ((1, 1, 0, 1), (0, 1, 1, 1), (1, 0, 1, 2)),
    ((1, 1, 1, 0), (1, 1, 1, 0), (2, 2, 0, 2)),
)


def survivors(k, rows):
    return [point for point in product(range(k), repeat=3)
            if all((a*point[0]+b*point[1]+c*point[2]-target) % k
                   for a, b, c, target in rows)]


def channel(k, points, j, charge, total):
    """Check each directed cut, then count the two possible pivot parities per output."""
    allowed = [set() for _ in range(k)]
    fibers = {}
    for point in points:
        x = point[j]
        y = point[:j]+point[j+1:]
        allowed[x].add(y)
        fibers.setdefault(y, [0, 0])[x % 2] += 1
    alpha = F(charge, k-total)
    diameter = max(1-F(len(a & b), max(len(a), len(b))) for a, b in combinations(allowed, 2))
    drift = F(k*sum(len(a)**2 for a in allowed), len(points)**2)-1
    assert diameter <= alpha and drift <= alpha**2/4
    return Counter(map(tuple, fibers.values())), diameter, drift


def information(first, second, mask):
    """Chi-square upper bound on I(one pivot bit, both full nonpivot columns)."""
    counts = []
    for (x, nx), (y, ny) in product(first.items(), second.items()):
        cells = [a*b for a, b in product(x, y)]
        ones = sum(v for i, v in enumerate(cells) if mask >> i & 1)
        counts.append((nx*ny, sum(cells), ones))
    size = sum(n*d for n, d, _ in counts)
    p = F(sum(n*ones for n, _, ones in counts), size)
    if p == 0 or p == 1:
        return F(0)
    variance = sum(F(n*d, size)*(F(ones, d)-p)**2 for n, d, ones in counts)
    return variance/(p*(1-p))


def message_laws(columns):
    """Compare all joint bit laws with the product law on unconditioned inputs."""
    tags = [Counter(tuple(x % 2 for x in point) for point in col) for col in columns]
    cells = [(tuple(2*a+b for a, b in zip(x, y, strict=True)), nx*ny)
             for (x, nx), (y, ny) in product(tags[0].items(), tags[1].items())]
    size = len(columns[0])*len(columns[1])
    assert sum(n for _, n in cells) == size
    # Complementing an output permutes the joint atoms in both laws.
    for masks in product(range(8), repeat=3):
        table = Counter()
        for (a, b, c), n in cells:
            table[masks[0] >> a & 1, masks[1] >> b & 1, masks[2] >> c & 1] += n
        divergence = F(-1)
        for output, n in table.items():
            prior = 1
            for mask, bit in zip(masks, output, strict=True):
                prior *= mask.bit_count() if bit else 4-mask.bit_count()
            divergence += F(64*n*n, prior*size*size)
        yield divergence


def check(rows):
    total = sum(max(row[:3]) for row in rows)
    weight = sum(sum(row[:3]) for row in rows)
    columns = [survivors(k, rows) for k in MODULI]
    charges = []
    for j in range(3):
        charge = sum(min(v for i, v in enumerate(row[:3]) if i != j and v)
                     for row in rows if row[j])
        charges.append(charge)
        cuts = [channel(k, col, j, charge, total) for k, col in zip(MODULI, columns, strict=True)]
        worst = max(information(cuts[0][0], cuts[1][0], mask) for mask in range(16))
        assert worst <= F(2*charge, 3*(min(MODULI)-total))  # 2/3 < log 2
        print("Pivot, TV diameters, prior drift chi², bit chi² maximum", j,
              *(cut[1] for cut in cuts), *(cut[2] for cut in cuts), worst)
    assert sum(charges) <= weight
    ceiling = F(2*sum(charges), 3*(min(MODULI)-total))
    ceiling += sum(F(a*a, 4*(k-total)**2) for a in charges for k in MODULI)
    laws = list(message_laws(columns))
    assert len(laws)*8 == 4096 and 0 < max(laws) <= ceiling
    print("Survivors, joint bit laws, max chi², KL allowance lower", *map(len, columns),
          8*len(laws), max(laws), ceiling)


def controls():
    # Use the looser 15-per-row constant even for the unit coefficients.
    first = 1024
    alpha = F(15, first-15)
    # Consecutive moduli 1024 through 2046 give survival exactly one half.
    moduli = range(first, 2047)
    assert prod(F(k-1, k) for k in moduli) == F(1, 2)
    assert alpha+len(moduli)*alpha**2/4 < F(1, 2)
    # Even moduli 2t, 512 <= t <= 1022, reuse a common parity per seed.
    even = range(first, 2045, 2)
    conditional = prod(F(k-2, k) for k in even)
    posterior = conditional/(1+conditional)
    assert posterior == F(1, 3)
    assert alpha+len(even)*alpha**2/4 < 2*(posterior-F(1, 2))**2
    print("Singleton, joint encoder and shared column parity counterexamples passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable channel checks")
    for rows in ROWS:
        check(rows)
    controls()
