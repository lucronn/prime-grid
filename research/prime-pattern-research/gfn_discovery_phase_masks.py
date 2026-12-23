"""All optimal four-layer product masks and sharp single-double schedules."""

from collections import Counter
from itertools import product

from gfn_skip_twiddle_cut import angle, constraints


def domains(order, rows):
    """Follow every simple path of tight edges from a fixed endpoint."""
    candidates = [set() for _ in range(4)]

    def spread(vertex, value, seen):
        candidates[vertex].add(value % order)
        for a, b, x, y, _ in rows:
            if vertex == a and b not in seen:
                spread(b, value+x-y, seen | {b})
            if vertex == b and a not in seen:
                spread(a, value+y-x, seen | {a})

    for a, b, x, y, fixed in rows:
        for value in fixed:
            spread(a, value-x, {a})
            spread(b, value-y, {b})
    return candidates


def votes(order, row, i, j):
    """Cheapest cost and all minimizing phases at an eliminated vertex."""
    _, _, x, y, fixed = row
    labels = ((i+x) % order, (j+y) % order, *(v % order for v in fixed))
    size = max(labels.count(v) for v in labels)
    return 4-size, tuple(v for v in set(labels) if labels.count(v) == size)


def middle(order, rows, full):
    """Minimize on the four-cycle without discarding any ties."""
    choices = [range(order)]*4 if full else domains(order, rows)
    costs = Counter()
    for row in rows:
        a, b = row[:2]
        for i, j in product(choices[a], choices[b]):
            costs[a, b, i, j] += votes(order, row, i, j)[0]

    best = 33
    answers = []
    for i, last in product(choices[0], choices[3]):
        upper = [(costs[0, 1, i, j]+costs[1, 3, j, last], j) for j in choices[1]]
        lower = [(costs[0, 2, i, k]+costs[2, 3, k, last], k) for k in choices[2]]
        u, v = min(upper)[0], min(lower)[0]
        if u+v < best:
            best = u+v
            answers.clear()
        if u+v == best:
            answers.extend((i, j, k, last) for x, j in upper if x == u
                           for y, k in lower if y == v)
    return best, answers


def replay(parity, roots, order, layers):
    """Evaluate the natural split graph directly on one offset parity."""
    previous = [0]*8
    arms = [0, 0]
    for level, phases in enumerate(layers):
        stride = 4 >> level
        current = [None]*8
        for pair, phase in enumerate(phases):
            group, offset = divmod(pair, stride)
            i = 2*stride*group+offset
            bit = 1 << (8*level+2*pair+parity)
            if phase != previous[i]:
                arms[0] |= bit
            if (phase+roots[level][group]-previous[i+stride]) % order:
                arms[1] |= bit
            current[i] = current[i+stride] = phase
        previous = current
    # A final split consumes one wire from each parity. Its phase is zero.
    for site, phase in enumerate(previous):
        if (parity*roots[3][site]-phase) % order:
            arms[parity] |= 1 << (24+site)
    return tuple(arms)


def optimum_masks(order, parity, full=False):
    """Map (left, right) masks to the three phase rows on this parity."""
    rows = list(constraints(order, parity))
    roots = [[angle(order, level, h) for h in range(1 << level)] for level in range(4)]
    best, centers = middle(order, rows, full)
    assert best == (12, 19)[parity]
    result = {}
    for center in centers:
        menus = [votes(order, row, center[row[0]], center[row[1]])[1] for row in rows]
        for labels in product(*menus):
            first = tuple(labels[i] for i in (0, 2, 1, 3))
            second = tuple(center[i] for i in (0, 2, 1, 3))
            phases = (first, second, labels[4:])
            arms = replay(parity, roots, order, phases)
            assert sum(word.bit_count() for word in arms) == best
            assert arms not in result
            result[arms] = phases
    return result


def profiles(masks, parity):
    """Counts (doubles 0..2, zero sites 1..3) over the assigned edges."""
    counts = Counter()
    for a, b in masks:
        assert a >> 24 == 0
        if parity == 0:
            assert b >> 24 == 0
        double = a & b
        # The even arm of every last split is free. Assign its whole
        # zero-site count to the odd parity so the profiles add.
        owned = (0x555555 << parity) | (0xff000000 if parity else 0)
        zero = owned & ~(a | b)
        assert zero & 255 == 0
        counts[tuple((double >> t & 255).bit_count() for t in (0, 8, 16)) +
               tuple((zero >> t & 255).bit_count() for t in (8, 16, 24))] += 1
    return counts


def histogram(even, odd):
    """Keys are (four double counts, four zero counts) in forward order."""
    counts = Counter()
    for (u, x), (v, y) in product(profiles(even, 0).items(), profiles(odd, 1).items()):
        combined = tuple(a+b for a, b in zip(u, v, strict=True))
        doubles, zeros = (*combined[:3], 0), (0, *combined[3:])
        assert sum(zeros) == sum(doubles)+1
        counts[doubles, zeros] += x*y
    return counts


def flip4(word):
    """Exchange first-layer offsets differing by four, keeping later sites."""
    return (word & ~255) | (word & 15) << 4 | ((word >> 4) & 15)


def compatible(masks, exchange):
    """First-layer XOR-4 compatibility, allowing different phases in each lane."""
    patterns = {(a & b, a | b) for a, b in masks} if exchange else set(masks)
    return Counter((a & b).bit_count() for a, b in patterns
                   if (flip4(a), flip4(b)) in patterns)


def one_double(depth, start):
    """Only specified sites override the rule of inheriting the left phase."""
    exponent = (depth-2-start)//2
    if exponent <= 0:
        return {}
    order = 1 << (depth+start)
    last = depth-2
    choices = {(0, 0, 3): 2}
    for m in range(1 << exponent):
        index = 1+(m << (start+2))
        freq = m*pow(1-(m << (start+1)), -1, 1 << last) % (1 << last)
        for layer in range(last):
            stride = 1 << (depth-1-layer)
            group = freq % (1 << layer)
            offset = index % stride
            phase = -(index-offset)*(1+(group << (start+1))) % order
            assigned = choices.setdefault((layer, group, offset), phase)
            assert assigned == phase
    return choices


def check_single(depth, start):
    """Replay every override and both children of every nonzero phase."""
    order = 1 << (depth+start)
    overrides = one_double(depth, start)
    previous = {}
    doubles = []
    zeros = []
    for level in range(depth):
        stride = 1 << (depth-1-level)
        active = {(a, v) for t, a, v in overrides if t == level}
        for a, v in previous:
            for bit in (0, 1):
                active.add((a+(bit << (level-1)), v % stride))
        current = {}
        for a, v in active:
            parent = a % (1 << max(0, level-1))
            left = previous.get((parent, v), 0)
            right = previous.get((parent, v+stride), 0)
            phase = overrides.get((level, a, v), left)
            root = stride*(1+(a << (start+1)))
            cost = (phase != left)+((phase+root-right) % order != 0)
            if cost == 2:
                doubles.append((level, a, v))
            if cost == 0:
                zeros.append((level, a, v))
            if phase:
                current[a, v] = phase
        previous = current
    assert not previous
    target = 1 << max(0, (depth-2-start)//2)
    assert len(doubles) == int(target > 1)
    assert len(zeros) == (target if target > 1 else 0)
    assert all(t == depth-2 for t, a, v in zeros)
    return depth*(1 << (depth-1))+len(doubles)-len(zeros)


def check_field(depth):
    """Compare the single-double plan with direct polynomial evaluation at d=0."""
    q = 1_103_626_241
    n = 1 << depth
    root = next(pow(x, (q-1)//(2*n), q) for x in range(2, 100) if pow(x, q//2, q) == q-1)
    assert pow(root, n, q) == q-1
    overrides = one_double(depth, 0)
    source = [(i+17)**3 % q for i in range(n)]
    values = source.copy()
    tags = [0]*n
    products = 0
    for layer in range(depth):
        stride = n >> (layer+1)
        for h in range(1 << layer):
            freq = int(f"{h:0{layer}b}"[::-1], 2)
            for v in range(stride):
                i = 2*h*stride+v
                j = i+stride
                phase = overrides.get((layer, freq, v), tags[i])
                a = pow(root, phase-tags[i], q)
                b = pow(root, phase+stride*(1+2*freq)-tags[j], q)
                products += (a not in (1, q-1))+(b not in (1, q-1))
                left, right = a*values[i], b*values[j]
                values[i], values[j] = (left+right) % q, (left-right) % q
                tags[i] = tags[j] = phase
    assert not any(tags)
    for h, value in enumerate(values):
        point = pow(root, 1+2*int(f"{h:0{depth}b}"[::-1], 2), q)
        expected = 0
        for coefficient in reversed(source):
            expected = (expected*point+coefficient) % q
        assert value == expected
    return products


def main():
    reference = {}
    for start in range(15):
        order = 16 << start
        even, odd = [optimum_masks(order, p) for p in (0, 1)]
        if start <= 1:
            assert all(optimum_masks(order, p, full=True) == masks
                       for p, masks in enumerate((even, odd)))
            reference[start] = (set(even), set(odd))
            if start:
                assert set(even) == reference[0][0] and set(odd) < reference[0][1]
        else:
            assert (set(even), set(odd)) == reference[1]
        assert len(even) == 768 and len(odd) == (4096 if start else 8192)
        counts = histogram(even, odd)
        assert len(counts) == (56 if start else 122)
        assert counts.total() == len(even)*len(odd)
        if start > 1:
            continue
        budget = Counter()
        for (doubles, zeros), count in counts.items():
            budget[sum(doubles)] += count
        print("Start", start, "layer profiles", len(counts), "masks", counts.total())
        print("Masks by number of doubles", sorted(budget.items()))
        print("At most two doubles", sorted((d, z, n) for (d, z), n in counts.items()
                                           if sum(d) <= 2))
        for exchange in (False, True):
            a, b = (compatible(masks, exchange) for masks in (even, odd))
            print("XOR-4, free exchange", exchange, "profiles", a.total()*b.total(),
                  "minimum doubles", min(a)+min(b))
    print("All optimal direction masks verified through starting depth 14")
    witnesses = {(depth, start): check_single(depth, start)
                 for depth in range(1, 19) for start in range(19-depth)}
    assert all(check_field(depth) == witnesses[depth, 0] for depth in (4, 9))
    print("Single-double checks", len(witnesses), "selected optima",
          *(witnesses[key] for key in ((4, 0), (4, 1), (9, 0), (9, 9), (18, 0))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable mask checks")
    main()
