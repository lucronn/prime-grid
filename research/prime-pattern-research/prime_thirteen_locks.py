"""Find exact synchronous row changes between optimum selections of side primes."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
import sys

from prime_thirteen_core import DIGEST, aligned
from prime_thirteen_core_shapes import bits
from prime_thirteen_swaps import FULL, N, SAVED, check_sites, read_hits, windows


def direct(left, right, shifts):
    """Enumerate all optimal common sets and compare row choice signatures."""
    width = shifts[-1]
    best, options = 0, []
    subset = left
    while True:
        compatible = right
        for j in shifts:
            compatible &= ~((subset << (2*j)) >> width)
        size = subset.bit_count()+compatible.bit_count()
        if size > best:
            best, options = size, []
        if size == best:
            options.append((subset, compatible))
        if not subset:
            break
        subset = (subset-1) & left
    groups = defaultdict(list)
    for col, j in enumerate(shifts):
        for i in bits((left << j) & (right << (width-j))):
            signature = tuple(((x >> (i-j)) & 1) - ((z >> (i-width+j)) & 1)
                              for x, z in options)
            if set(signature) == {-1, 1}:
                groups[signature].append(col*N+i)
    return best, sorted(group for group in groups.values() if len(group) > 1)


def matching(edges):
    adjacent = defaultdict(list)
    for x, z in edges:
        adjacent[x].append(z)
    partners = {}

    def add(x, visited):
        for z in adjacent[x]:
            if z in visited:
                continue
            visited.add(z)
            if z not in partners or add(partners[z], visited):
                partners[z] = x
                return True
        return False

    for x in adjacent:
        add(x, set())
    return partners


def implications(sites, left, right):
    # Number row bits first, then the common prime candidates, then 0 and 1.
    offset = len(sites)
    ids = {prime: offset+i for i, prime in enumerate(sorted(left | right))}
    zero, one = offset+len(ids), offset+len(ids)+1
    reach = [1 << i for i in range(one+1)]
    pairs = {}
    for i, (x, z) in enumerate(sites):
        if x is None:
            reach[i] |= 1 << zero
        if z is None:
            reach[one] |= 1 << i
        if x in left:
            reach[ids[x]] |= 1 << i
        if z in right:
            reach[i] |= 1 << ids[z]
        if x in left and z in right:
            assert (x, z) not in pairs
            pairs[x, z] = i
    partners = matching(pairs)
    for z, x in partners.items():
        reach[ids[z]] |= 1 << ids[x]
    for x in left - set(partners.values()):
        reach[one] |= 1 << ids[x]
    for z in right - partners.keys():
        reach[ids[z]] |= 1 << zero

    # Boolean transitive closure. Two vertices share a strong component
    # exactly when their sets of reachable vertices coincide.
    for node, successors in enumerate(reach):
        mask = 1 << node
        for i, seen in enumerate(reach):
            if seen & mask:
                reach[i] |= successors
    assert not reach[one] & (1 << zero)
    groups = defaultdict(list)
    for i in range(offset):
        if not (reach[one] >> i & 1 or reach[i] >> zero & 1):
            groups[reach[i]].append(i)
    return len(ids)-len(partners), groups, reach[one]


def common(state, sites):
    values = [site[0 if state >> i & 1 else 1] for i, site in enumerate(sites)]
    assert None not in values
    return set.intersection(*(set(values[i:i+N]) for i in range(0, len(values), N)))


def traverse(sites, start, group, best, geometry):
    """Move left to right. Complete each incoming prime before the next."""
    end = start ^ sum(1 << i for i in group)
    left, right = common(start, sites), common(end, sites)
    assert len(left) == len(right) == best
    assert left-right == {sites[i][0] for i in group}
    assert right-left == {sites[i][1] for i in group}
    incoming = sorted(right-left)
    orders = [incoming] if geometry else permutations(incoming)
    for order in orders:
        state, lost, moves, scores = start, set(), [], []
        for z in order:
            rows = [i for i in group if sites[i][1] == z]
            for i in sorted(rows, key=lambda i: sites[i][0] not in lost):
                lost.add(sites[i][0])
                state ^= 1 << i
                moves.append((chr(65+i//N), i % N+1))
                scores.append(len(common(state, sites)))
        assert state == end and max(scores) <= best
        loss = best-min(scores)
        if geometry or loss == 1:
            return loss, sorted(left-right), sorted(right-left), moves, scores
    raise AssertionError("one loss was insufficient")


def solve(a, step, signed, table, geometry=False):
    sites = []
    lefts, rights = [], []
    shifts = tuple((d-signed[0])//step for d in signed)
    for d, j in zip(signed, shifts, strict=True):
        assert d == signed[0]+j*step
        x, z = table[abs(d)]
        if d < 0:
            x, z = z, x
        lefts.append({a+i*step-d for i in bits(x)})
        rights.append({a+i*step+d for i in bits(z)})
        for i in range(N):
            p = a+i*step
            sites.append((p-d if x >> i & 1 else None, p+d if z >> i & 1 else None))
    assert set.union(*lefts).isdisjoint(set.union(*rights))
    left, right = set.intersection(*lefts), set.intersection(*rights)
    best, groups, minimum = implications(sites, left, right)
    locks = sorted(rows for rows in groups.values() if len(rows) > 1)
    assert len(common(minimum, sites)) == best
    if not geometry:
        x = sum(1 << ((p-a+signed[0])//step) for p in left)
        z = sum(1 << ((p-a-signed[-1])//step) for p in right)
        assert direct(x, z, shifts) == (best, locks)

    for rows in locks:
        start = minimum | next(key for key in groups if groups[key] == rows)
        loss, before, after, moves, scores = traverse(sites, start, rows, best, geometry)
        assert 1 <= loss <= 3 and len(rows) <= 19
        if not geometry and len(rows) == 12:
            print("Record", a, step, signed, best, before, after, moves, scores)
            print("Start words", ["".join("L" if start >> (i*N+j) & 1 else "R"
                                          for j in range(N)) for i in range(len(signed))])
    return best, sorted(map(len, locks)), sum(map(len, groups.values()))


def census(path):
    assert sha256(path.read_bytes()).hexdigest() == DIGEST
    lines = windows()
    counts, records, verified, locked = Counter(), [], set(), set()
    for (a, step), table in read_hits(path, lines).items():
        if (a, step) == SAVED:
            original(table)
        for key, (k, _) in aligned(table, step).items():
            signed = sorted(d if 2*(d % step) <= step else -d for d in key)
            best, sizes, variables = solve(a, step, signed, table)
            assert best == k and len(sizes) <= 1
            size = max(sizes, default=0)
            records.append((a, step, key, best, size))
            counts[len(key), size] += 1
            if size:
                locked.add((a, step))
            if (a, step) == SAVED:
                assert not size
                if len(key) == 3:
                    print("Original", signed, "free cells", variables)
            if size or (a, step) == SAVED:
                for d in key:
                    if (a, step, d) not in verified:
                        check_sites(a, step, d, table[d])
                        verified.add((a, step, d))
    digest = sha256(str(sorted(records)).encode()).hexdigest()
    print("Count, locked windows and runs, verified views", len(records), len(locked),
          len({lines[line] for line in locked}), len(verified))
    print("Groups by views and largest locked block", sorted(counts.items()))
    print("Census digest", digest)
    assert digest == "936a75019b499b92075c1c875f6267988f0c8b8c24dd88116eb49563e854747f"


def original(table):
    """Exercise every common-site mask at the saved shifts, by parity."""
    shifts = (0, 3, 4)
    signed = (1_247_046, 1_337_136, 1_367_166)
    left = right = FULL
    for j, d in zip(shifts, signed, strict=True):
        x, z = table[d]
        left &= x >> j
        right &= z >> (4-j)
    assert set(range(9))-set(bits(left)) == {3, 4}
    assert set(range(9))-set(bits(right)) == {2, 4}
    assert direct(left, right, shifts) == (9, [])
    for parity in (0, 1):
        positions = list(range(parity, 9, 2))
        masks = [sum(1 << positions[i] for i in bits(m)) for m in range(1 << len(positions))]
        locked = []
        for x, z in product(masks, repeat=2):
            best, groups = direct(x, z, shifts)
            assert best <= len(positions)
            if groups:
                locked.append((list(bits(x)), list(bits(z)), best, list(map(len, groups))))
        print("Original parity, masks, locking cases", parity, len(masks)**2, locked)
        expected = [([0, 2, 4, 6], [2, 4, 6, 8], 4, [8])]
        assert locked == ([] if parity else expected)


def geometry():
    table = {1+3*j: (FULL, FULL) for j in range(N)}
    largest = []
    for mask in range(1, 1 << (N-1)):
        shifts = (0, *(i+1 for i in bits(mask)))
        signed = [1+3*j for j in shifts]
        best, sizes, _ = solve(100, 3, signed, table, geometry=True)
        if sizes and sizes[-1] == 19:
            largest.append(shifts)
        if shifts in (tuple(range(5)), tuple(range(7))):
            print("All sides", shifts, best, sizes)
    print("All-side sets with a 19-cell block", largest)
    assert largest == [tuple(range(5))]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    census(Path(sys.argv[1]))
    geometry()
