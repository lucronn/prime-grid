"""Count the union of a clipped, overlapping triple and pair grid by bitsets."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from heapq import heapify, heappop, heappush
from itertools import combinations
from math import exp, log, prod
from random import Random

from flint import fmpz
from gmpy2 import is_prime, jacobi

from gfn_aligned_octet_supply import GUARD, HIGH, N, SHIFT, bounds, fields
from structure import progression_primes


POOL = fields()
LOW, HIGH_FIXED = bounds()
X_MIN = 122 * 10**25
X_SIZE = 3400
Y_SIZE = 2100


def head_mask(row, head):
    return sum(1 << i for i in row if i < head)


@cache
def ceiling(excluded):
    free = [POOL[i] for i in range(11) if not (excluded >> i) & 1]
    if len(free) < 6:
        return 0
    return min(HIGH//SHIFT, prod(free[:6])//(GUARD*SHIFT**2))


def triples(first, head, size, threshold):
    last = bisect_right([-p for p in POOL], -threshold//(POOL[first]*POOL[first+1]))
    rows = []
    for a, b, c in combinations(range(first, last), 3):
        if b < head and head == 7:
            continue
        value = POOL[a]*POOL[b]*POOL[c]
        if value >= threshold:
            rows.append((value, (a, b, c)))
    result = tuple(sorted(rows)[:size])
    assert len(result) == size
    return result


def grid(templates=7, size=X_SIZE, total=X_SIZE+Y_SIZE, threshold=X_MIN):
    """templates=0 permits unrestricted choices among the eleven largest fields."""
    first, head = (7-templates, 7) if templates else (0, 11)
    left = triples(first, head, size, threshold)
    xs = [x for x, _ in left]
    containing = [0]*len(POOL)
    groups = defaultdict(int)
    for index, (_, row) in enumerate(left):
        for a in row:
            containing[a] |= 1 << index
        groups[head_mask(row, head)] |= 1 << index
    lo = -(-LOW//xs[-1])
    hi = HIGH_FIXED//xs[0]
    candidates = []
    for a, b in combinations(range(first, len(POOL)), 2):
        y = POOL[a]*POOL[b]
        if not lo <= y <= hi or (head == 7 and b < head):
            continue
        ym = head_mask((a, b), head)
        start = bisect_left(xs, -(-LOW//y))
        mask = 0
        for xm, group in groups.items():
            if xm & ym or (head == 7 and xm and ym):
                continue
            end = bisect_right(xs, ceiling(xm | ym)//y)
            if end > start:
                mask |= ((1 << end)-(1 << start)) & group
        mask &= ~(containing[a] | containing[b])
        if mask:
            candidates.append((-mask.bit_count(), y, (a, b), mask))
    right = tuple((y, pair, mask) for _, y, pair, mask in sorted(candidates)[:total-size])
    assert len(right) == total-size
    return left, right


def distinct(left, right):
    """Remove alternative pairs sharing one or zero factors with an earlier pair."""
    by_face = defaultdict(list)
    for i, (_, row) in enumerate(left):
        for pos, a in enumerate(row):
            by_face[row[:pos]+row[pos+1:]].append((a, i))
    # swap[old, new] marks triples that remain in the list after this exchange.
    swap = defaultdict(int)
    for completions in by_face.values():
        for old, i in completions:
            for new, _ in completions:
                if old != new:
                    swap[old, new] |= 1 << i
    neighbors = defaultdict(list)
    prior = defaultdict(int)
    canonical = []
    for _, (a, b), mask in right:
        for r in neighbors[a]:
            mask &= ~swap.get((r, b), 0)
        for r in neighbors[b]:
            mask &= ~swap.get((r, a), 0)
        for r, i in by_face[a, b]:
            mask &= ~prior[r]
            prior[r] |= 1 << i
        canonical.append(mask)
        neighbors[a].append(b)
        neighbors[b].append(a)
    return canonical


def verify(left, right, canonical, templates, trials=8192):
    """Check a uniform sample by enumerating all ten decompositions of a five-set."""
    rng = Random(20261221826)
    xset = {row for _, row in left}
    yindex = {pair: i for i, (_, pair, _) in enumerate(right)}
    accepted = repeated = 0
    for _ in range(trials):
        i = rng.randrange(len(left))
        j = rng.randrange(len(right))
        x, row = left[i]
        y, pair, mask = right[j]
        support = set(row+pair)
        valid = len(support) == 5
        if templates:
            valid &= min(support) >= 7-templates and sum(p < 7 for p in support) <= 1
        t = prod([POOL[k] for k in range(11) if k not in support][:6])
        valid &= LOW <= x*y <= HIGH//SHIFT and t >= GUARD*SHIFT**2*x*y
        assert valid == bool(mask >> i & 1)
        if valid:
            earliest = min(yindex[other] for other in combinations(sorted(support), 2)
                           if other in yindex and tuple(sorted(support.difference(other))) in xset)
            repeated += earliest != j
            valid = earliest == j
        assert valid == bool(canonical[j] >> i & 1)
        accepted += valid
    print("Direct checks, canonical and repeated", trials, accepted, repeated)


def count(templates, check=True):
    left, right = grid(templates)
    canonical = distinct(left, right)
    raw = sum(mask.bit_count() for _, _, mask in right)
    count = sum(mask.bit_count() for mask in canonical)
    xpool = {p for _, row in left for p in row}
    ypool = {p for _, pair, _ in right for p in pair}
    print("Templates, eligible, unique, repeats, X Y union fields",
          templates, raw, count, raw-count, len(xpool), len(ypool), len(xpool | ypool))
    if check:
        verify(left, right, canonical, templates)
    return count


def fixed_grid():
    left, right = grid(1, 3350, 5300, 117*10**25)
    return left, right, distinct(left, right)


def transpose_count(left, right):
    """Count by earliest triple instead of earliest pair, rebuilding every interval."""
    ys = sorted((y, pair) for y, pair, _ in right)
    values = [y for y, _ in ys]
    assert left[0][0] > POOL[6]*values[-1]
    partners = defaultdict(dict)
    for i, (_, (a, b)) in enumerate(ys):
        partners[a][b] = partners[b][a] = 1 << i
    containing = [sum(partners[i].values()) for i in range(len(POOL))]

    @cache
    def replaced(a, c):
        return sum(bit for b, bit in partners[a].items() if b in partners[c])

    prior = defaultdict(list)
    count = 0
    for x, row in left:
        start = bisect_left(values, -(-LOW//x))
        stop = bisect_right(values, HIGH_FIXED//x)
        mask = (1 << stop)-(1 << start)
        for pos, c in enumerate(row):
            mask &= ~containing[c]
            face = row[:pos]+row[pos+1:]
            for a in prior[face]:
                mask &= ~replaced(a, c)
            prior[face].append(c)
        count += mask.bit_count()
    return count


def cover(left):
    """Cover each triple by one pair and a third field. Break ties by field indices."""
    support = defaultdict(dict)
    for index, (_, row) in enumerate(left):
        for pos, a in enumerate(row):
            support[row[:pos]+row[pos+1:]][index] = a
    heap = [(-len(group), pair) for pair, group in support.items()]
    heapify(heap)
    remaining = set(range(len(left)))
    codes = [None]*len(left)
    while remaining:
        score, pair = heappop(heap)
        indices = remaining.intersection(support[pair])
        if -score > len(indices):
            heappush(heap, (-len(indices), pair))
            continue
        for index in indices:
            codes[index] = (pair, support[pair][index])
        remaining.difference_update(indices)
    return codes


def power_plan(left, right):
    codes = cover(left)
    edges = {pair for pair, _ in codes}
    xpool = sorted({p for _, row in left for p in row})
    ypool = sorted({p for _, row, _ in right for p in row})
    starts = {a for _, (a, _), _ in right}
    for pool in (xpool, ypool):
        k = Counter(((1 << 32)+POOL[p]//2)//POOL[p] for p in pool)
        print("Axis count, q min max, k histogram", len(pool),
              POOL[pool[-1]], POOL[pool[0]], sorted(k.items()))
    upward = Counter()
    downward = Counter()
    # Schedule products by subtree height and complements by depth.
    sizes = [len(xpool)]
    depth = 0
    while sizes:
        for n in sizes:
            if n > 1:
                upward[(n-1).bit_length()] += 1
        if depth >= 2:
            downward[depth] = len(sizes)
        sizes = [s for n in sizes if n > 1 for s in (n//2, n-n//2)]
        depth += 1
    assert sum(upward.values()) == len(xpool)-1
    assert sum(downward.values()) == 2*len(xpool)-4
    levels = [*upward.values(), *downward.values(), 1, 1, 1,
              len(starts), len(edges), len(left), len(right)]
    seeds = len(set(xpool) | set(ypool))+1
    print("Seed count, up and down levels, scaled starts, pair cache",
          seeds, sorted(upward.items()), sorted(downward.items()), len(starts), len(edges))
    print("Scalar products and warp issues", 21*seeds+sum(levels),
          21*((seeds+31)//32)+sum((v+31)//32 for v in levels))
    return xpool, set(xpool) | set(ypool), codes, edges, starts


def tree_keys(right, plan, q):
    """Balanced complement tree, including any common left and right factors once."""
    xpool, pool, codes, edges, starts = plan
    powers = {p: pow(POOL[p], N, q) for p in pool}
    products = {}

    def build(lo, hi):
        if hi == lo+1:
            result = powers[xpool[lo]]
        else:
            mid = (lo+hi)//2
            result = build(lo, mid)*build(mid, hi) % q
        products[lo, hi] = result
        return result

    complements = {}

    def propagate(lo, hi, outside):
        if hi == lo+1:
            complements[xpool[lo]] = outside
            return
        mid = (lo+hi)//2
        propagate(lo, mid, outside*products[mid, hi] % q)
        propagate(mid, hi, outside*products[lo, mid] % q)

    length = len(xpool)
    root = build(0, length)
    mid = length//2
    propagate(0, mid, products[mid, length])
    propagate(mid, length, products[0, mid])
    cached = {(a, b): complements[a]*complements[b] % q for a, b in edges}
    xs = [cached[pair]*complements[c] % q for pair, c in codes]
    scale = -pow(root, 3, q)*pow(SHIFT, N, q) % q
    marked = {p: scale*powers[p] % q for p in starts}
    ys = [marked[a]*powers[b] % q for _, (a, b), _ in right]
    return xs, ys


def packed(rows, width):
    return b"".join(mask.to_bytes((width+7)//8, "little") for mask in rows)


def census(left, right, canonical, plan):
    xpool = {POOL[p] for p in plan[0]}
    scale = prod(xpool)**3
    for q in (2417851639229258366189569, 2417851639229258349412353):
        xs, ys = tree_keys(right, plan, q)
        assert xs == [pow(scale//x, N, q) for x, _ in left]
        assert ys == [-pow(scale*SHIFT*y, N, q) % q for y, _, _ in right]
    live = canonical.copy()
    moduli = progression_primes(2*N, (1 << 32)-1)
    assert moduli == [q for q in range(2*N+1, 1 << 32, 2*N) if fmpz(q).is_prime()]
    hits = exceptional = 0
    for q in moduli:
        direct = defaultdict(int)
        for i, (x, _) in enumerate(left):
            z = pow(x, N, q)
            if z:
                direct[-pow(z, -1, q) % q] |= 1 << i
        keys = defaultdict(int)
        if q in xpool:
            exceptional += 1
            powers = {i: pow(POOL[i], N, q) for i in plan[1]}
            xs = [prod(powers[p] for p in row) % q for _, row in left]
            scale = pow(SHIFT, N, q)
            values = [scale*powers[a]*powers[b] % q for _, (a, b), _ in right]
            ys = [-pow(v, -1, q) % q if v else 0 for v in values]
        else:
            xs, ys = tree_keys(right, plan, q)
        for i, value in enumerate(xs):
            if value:
                keys[value] |= 1 << i
        for j, (y, _, _) in enumerate(right):
            expected = direct.get(pow(SHIFT*y, N, q), 0)
            assert expected == keys.get(ys[j], 0)
            hits += (canonical[j] & expected).bit_count()
            live[j] &= ~expected
    print("Moduli, nonunit scale, canonical strikes, survivors",
          len(moduli), exceptional, hits, sum(mask.bit_count() for mask in live))
    for rows in (canonical, live):
        print("Packed digest", sha256(packed(rows, len(left))).hexdigest())
    return live


def harmonic(left, right, live, *, seed, draws, depths, exponent, first_band=10):
    rng = Random(seed)
    stops = [5 << (j-24) for j in depths]
    if first_band < 10 or 1 << first_band >= stops[0]:
        raise ValueError("invalid first harmonic band")
    bands = stops[-1].bit_length()-first_band
    counts = [0]*len(stops)
    passed = 0
    population = sum(mask.bit_count() for mask in live)
    for _ in range(draws):
        first = 1 << rng.randrange(first_band, first_band+bands)
        k = rng.randrange(first, 2*first)
        if k >= stops[-1] or rng.randrange(k) >= first:
            continue
        q = 1+2*N*k
        if not is_prime(q):
            continue
        passed += 1
        while True:
            j, i = divmod(rng.randrange(len(left)*len(right)), len(left))
            if live[j] >> i & 1:
                break
        s = left[i][0]*right[j][0]
        match = jacobi(q, s) == (-1)**(k & 1)
        if passed <= 64:
            assert fmpz(q).is_prime()
            assert match == (pow(SHIFT*s, (q-1)//2, q) == (q-1 if k & 1 else 1))
        if match:
            for idx in range(bisect_right(stops, k), len(stops)):
                counts[idx] += 1
    print("Harmonic proposals and probable primes", draws, passed)
    bounds = {}
    for j, count in zip(depths, counts, strict=True):
        upper = count+1
        while upper-count-count*log(upper/count) < exponent:
            upper += 1
        minimum = 1 << first_band
        fraction = exp(-bands*upper/draws*minimum/(minimum-1))
        lower = population*fraction
        print("j, matches, upper count, fraction, mean lower", j, count, upper, fraction, lower)
        if j == 82:
            print("Mean gates at b=81.773", lower >= 1_600_000, lower >= 1_616_000)
        bounds[j] = (bands, count, upper)
    return bounds


def study():
    for templates in (7, 1, 0):
        count(templates)
    left, right, canonical = fixed_grid()
    verify(left, right, canonical, 1)
    raw = sum(mask.bit_count() for _, _, mask in right)
    unique = sum(mask.bit_count() for mask in canonical)
    assert unique == transpose_count(left, right) == 5_312_089
    print("Fixed raw, unique, duplicates", raw, unique, raw-unique)
    plan = power_plan(left, right)
    live = census(left, right, canonical, plan)
    assert sum(mask.bit_count() for mask in live) == 4_301_440
    harmonic(left, right, live, seed=20261221827, draws=1 << 20, depths=range(79, 84), exponent=25)
    harmonic(left, right, live, seed=20261221828, draws=1 << 22, depths=[82], exponent=27)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with exact checks enabled")
    study()
