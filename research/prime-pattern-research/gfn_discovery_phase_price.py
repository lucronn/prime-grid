"""Combined product and correction floors for one physical register run."""

from collections import Counter
from functools import lru_cache
from itertools import product

from gfn_discovery_parity_check import output_limit
from gfn_discovery_phase_common import minimum, steps, witness
from gfn_discovery_phase_folds import K, LIMIT, Q, alternating, biased, frontier, weighted
from gfn_discovery_phase_join import HALF, centered, internal
from gfn_discovery_phase_siblings import solve as sibling_floor


BITS = (0, 1)
STARTS = alternating(Q)


def branch_edges(m, a):
    """Select a witness for each claimed discount on one branch."""
    g = 1+a*m//8
    base = 4*a
    for first, second, b0, b1 in product(BITS, BITS, range(5), range(5)):
        edges = []
        for c, aligned in enumerate((first, second)):
            if aligned:
                edges.append((base+c, base+c+2, 2*g))
        for d, match in enumerate((b0, b1)):
            if match:
                u, v = divmod(match-1, 2)
                delta = (1+2*(v-u))*g+d*m//4
                edges.append((base+2*u, base+1+2*v, delta))
        yield edges


def component_shifts(edges, cross, modulus):
    """Enforce labels[j]-labels[i]=delta, then maximize anchor hits."""
    group = list(range(8))
    offset = [0]*8
    for i, j, delta in edges:
        start, end = group[i], group[j]
        shift = (offset[i]+delta-offset[j]) % modulus
        if start == end:
            if shift:
                return
            continue
        for k in range(8):
            if group[k] == end:
                group[k] = start
                offset[k] = (offset[k]+shift) % modulus
    score = len(edges)-8
    choices = {}
    for key in sorted(set(group)):
        hits = Counter()
        forbidden = set()
        for i in range(8):
            if group[i] != key:
                continue
            shifts = [(-offset[i]-4*t) % modulus for t in range(4)]
            if cross >> (i%4) & 1:
                forbidden.update(shifts)
            else:
                hits.update(shifts)
        optimum = max((v for k, v in hits.items() if k not in forbidden), default=0)
        score += optimum
        choices[key] = [k for k, v in hits.items() if k not in forbidden and v == optimum]
    if score > 0:
        return score, group, offset, choices


def profiles(m):
    """Bound W and recover every profitable projected phase vector at W=31."""
    modulus = m//2
    counts = Counter()
    labels = set()
    for left, right, cross in product(branch_edges(m, 0), branch_edges(m, 1), range(16)):
        if len(left)+len(right) <= cross.bit_count():
            continue
        edges = left+right+[(i, i+4, 0) for i in range(4) if cross >> i & 1]
        result = component_shifts(edges, cross, modulus)
        if result is None:
            continue
        score, group, offset, choices = result
        counts[score] += 1
        if m == 32:
            continue
        assert score == 1 and all(choices.values())
        for values in product(*choices.values()):
            shifts = dict(zip(choices, values, strict=True))
            labels.add(tuple((shifts[group[i]]+offset[i]) % modulus for i in range(8)))

    def branch(a, x):
        g = 1+a*m//8
        anchored = tuple((-v) % modulus in (0, 4, 8, 12) for v in x)
        y = [(v-2*(i//2)*g) % modulus for i, v in enumerate(x)]
        align = sum((y[c] == y[c+2]) << c for c in BITS)
        matches = []
        for d in BITS:
            matches.append(tuple((u, v) for u, v in product(BITS, repeat=2)
                                 if (y[1+2*v]-y[2*u]-g-d*m//4) % modulus == 0))
        return anchored, align, tuple(sorted(matches))

    pairs = {(branch(0, x[:4]), branch(1, x[4:])) for x in labels}
    if m > 32:
        assert (len(labels), len(pairs)) == (55808, 640)
    print("Order, discounts, labels, branch pairs", m, dict(counts), len(labels), len(pairs))
    return max(counts), pairs


@lru_cache(None)
def splits(x, y):
    """Return (nonunit flags, treated arms, radius) for the generic model."""
    def arm(radius):
        return ((0, 0, radius), (0, 1, centered(radius)), (1, 1, weighted(Q, radius)))

    rows = []
    for (a, c, u), (b, d, v) in product(arm(x), arm(y)):
        radius = u+v
        if c+d == 2 and a+b == 1:
            radius = min(radius, biased(Q, x if b else y, y if b else x, True))
        if c+d == 2 and a+b == 0:
            # Also grant the two biased unit folds U(x)+U(y)-q and U(x)-U(y).
            radius = min(radius, Q+2*(Q-K))
        if radius < LIMIT:
            rows.append(((a, b), c+d, radius))
    return rows


@lru_cache(None)
def leaf(x, y, require_product):
    return min(cost for mask, cost, _ in splits(x, y) if sum(mask) >= require_product)


@lru_cache(None)
def suffix(radii, zero, matches):
    """Price two level-two splits and the two level-three splits they feed."""
    left = splits(radii[0], radii[2])
    right = splits(radii[1], radii[3])
    best = 100
    for (a, cost, x), (b, other, y) in product(left, right):
        actual = int(not any(a))+2*int(not any(b))
        if actual != zero:
            continue
        # None grants one free terminal pair. A tuple requires saturation
        # of the projected savings at 31 products.
        allow_zero = True
        if matches is not None:
            doubles = int(all(a))+int(all(b))
            if matches and not any(not a[u] and not b[v] for u, v in matches):
                continue
            if doubles > 1:
                continue
            allow_zero = bool(matches or doubles)
        best = min(best, cost+other+leaf(x, y, True)+leaf(x, y, not allow_zero))
    return best


@lru_cache(None)
def branch_floor(entry, anchored, align, matches):
    """Relax the first two rows, then optimize both remaining row pairs."""
    first = min(r for mask, _, r in splits(entry, entry) if any(mask))
    second = splits(first, first)
    low = min(r for _, c, r in second if c == 2)
    high = min(r for _, c, r in second if c == 1)
    # A plain edge from a first-row double is too large to skip.
    if not all(anchored):
        assert 2*weighted(Q, entry)+HALF >= LIMIT
    choices = [[(2, low), (1, high)] if pin else [(2, low)] for pin in anchored]
    best = 100
    for row in product(*choices):
        radii = tuple(r for _, r in row)
        for zero in range(4):
            if zero & ~align:
                continue
            # One of the two siblings can use a given zero. In the
            # unrestricted test a zero can instead be absent altogether.
            other = align ^ zero
            first_cost = suffix(radii, zero, matches[0])
            second_cost = suffix(radii, other, matches[1])
            best = min(best, sum(c for c, _ in row)+first_cost+second_cost)
    return best


def forward():
    initial = STARTS[0]
    assert all(c == 2 for mask, c, _ in splits(initial, initial) if any(mask))
    # There may be zero, one or two offsets that have a level-two zero.
    weakest = min(branch_floor(initial, (True,)*4, align, (None, None))
                  for align in range(4))
    assert weakest == 16
    print("Unrestricted forward treatment floor", 16+2*weakest)
    gain, _ = profiles(32)
    assert gain == 2
    for start in (5, 9, 13):
        gain, pairs = profiles(16 << start)
        assert gain == 1
        floor = Counter(16+branch_floor(STARTS[start-1], *x)+branch_floor(STARTS[start-1], *y)
                        for x, y in pairs)
        assert min(floor) >= 49
        print("Start, treatments at 31 products", start, dict(floor))


def inverse():
    assert 4*HALF >= LIMIT
    entry = Q+2*((Q+3)//4)
    for _ in range(4):
        assert entry+HALF >= LIMIT
        for step in range(4):
            entry = biased(Q, entry, entry, step % 2 == 0)
    for doubles in range(9):
        free = max(s2+s1+8-max(doubles, s1) for s2, s1 in product(range(9), repeat=2)
                   if s1 <= 16-2*s2)
        assert 2*free <= 32-doubles
        assert 32-doubles+2*(64-free) >= 128
    print("Inverse floor under continuing high-entry contract", 128)


def prefix():
    """Price the common 39-product five-layer schedule, granting free swaps."""
    network, _ = steps(witness())
    masks = [[(a % 32 != 0, b % 32 != 0) for _, _, a, b in layer] for layer in network]
    assert all(row[:8] == row[8:] for row in masks)
    assert sum(sum(m) for row in masks for m in row) == 78
    # Both physical half-warp branches have exactly the same logical
    # masks. The first row pays once before its two copies are consumed.
    initial = [(c, r) for mask, c, r in splits(Q, Q) if mask == (0, 1)]
    menus = []
    for site in range(8):
        choices = []
        for (a, x), (b, y) in product(initial, repeat=2):
            for mask, cost, radius in splits(x, y):
                if mask == masks[1][site]:
                    choices.append((radius, a+b+2*cost))
        menus.append(frontier(choices))

    @lru_cache(None)
    def rest(level, group, radii):
        if level == 5:
            return 0 if radii[0] <= STARTS[4] else 1000
        span = len(radii)//2
        choices = []
        for i in range(span):
            target = masks[level][group*span+i]
            choices.append([(c, r) for mask, c, r in splits(radii[i], radii[i+span])
                            if mask == target])
        best = 1000
        for row in product(*choices):
            values = tuple(r for _, r in row)
            children = sum(rest(level+1, 2*group+b, values) for b in BITS)
            best = min(best, sum(c for c, _ in row)+children)
        return best

    total = 1000
    for row in product(*menus):
        radii = tuple(r for r, _ in row)
        # Each level-one gate emits two words. They enter two distinct
        # four-gate groups in each of the two identical half-warps.
        remaining = sum(rest(2, group, radii) for group in BITS)
        total = min(total, sum(c for _, c in row)+2*remaining)
    assert total == 78+36
    # Restrict the inverse internal check to the last four levels. The
    # first inverse output must meet the carry cap, charging eight folds.
    entry = Q+2*((Q+3)//4)
    for step in range(12):
        entry = biased(Q, entry, entry, step % 2 == 0)
    inverse_folds = 8
    for parity in BITS:
        layers = []
        for level in (4, 3, 2):
            flags = 0
            for i, j, a, b in network[level][:8]:
                for index, power in ((i, a), (j, b)):
                    if index % 2 == parity and power % 32:
                        flags |= 1 << (index//2)
            layers.append(flags)
        assert tuple(layers) == ((0, 170, 204), (246, 134, 192))[parity]
        bound = internal(tuple(layers), entry, True, True, ideal_unit=True)
        inverse_folds += min(c for _, c in bound)
    price = 6*39+(total-78)+2*inverse_folds
    print("Common prefix forward folds per two lanes, inverse floor per lane, price",
          total-78, inverse_folds, price)
    assert price == 330
    print("Full-square warp floor for the witness and reference for other runs",
          (price+3*256+80)*45056)


def pareto(rows):
    """Remove points dominated in both radii and treatment count."""
    keep = []
    for x, y, cost in sorted(set(rows)):
        if not any(u <= x and v <= y and c <= cost for u, v, c in keep):
            keep.append((x, y, cost))
    return keep


def prefix_ceiling():
    """Relax the five-layer prefix across every fixed-endpoint schedule."""
    products = sum(minimum(p) for p in BITS)
    assert products == 77
    first = [row for row in splits(Q, Q) if any(row[0])]
    second = []
    for (m, a, x), (n, b, y) in product(first, repeat=2):
        for (p, c, u), (q, d, v) in product(splits(x, y), repeat=2):
            # A second-layer zero requires a first-layer double. At
            # most one sibling can be zero, since their roots differ.
            if int(not any(p))+int(not any(q)) <= int(all(m) or all(n)):
                second.append((u, v, a+b+c+d))
    second = pareto(second)

    # Drop phase constraints here, including sibling exclusivity for
    # this one row. Identical input radii allow replicating the less
    # expensive subtree on both sides of each preceding split.
    third = []
    for (x, y, c), (u, v, d) in product(second, repeat=2):
        for (_, a, r), (_, b, s) in product(splits(x, u), splits(y, v)):
            third.append((r, s, c+d+2*(a+b)))
    third = pareto(third)
    assert (len(second), len(third)) == (13, 16)

    @lru_cache(None)
    def end(radii):
        costs = [suffix(radii, mask, None) for mask in range(4)]
        return min(costs[i]+costs[j] for i, j in product(range(4), repeat=2)
                   if not (i & j))

    forward_count = min(sum(item[2] for item in row)
                        +2*sum(end(tuple(item[j] for item in row)) for j in BITS)
                        for row in product(third, repeat=4))
    assert forward_count == 105
    assert sibling_floor(relax_middle=True, extra_bias=True) == forward_count
    forward_count = sibling_floor(extra_bias=True)
    assert forward_count == 108
    # Entry is high, and the final carry requires both arms compact.
    assert output_limit(Q) < 2*HALF
    untreated = max(a+b+c for a, b, c in product(range(17), repeat=3)
                    if b <= 32-2*a and c <= 32-2*b)
    inverse_count = 160-untreated
    assert inverse_count == 124
    price = 2*products+2*(forward_count+inverse_count)
    saving = (640-price)*45056//2
    print("Two-lane prefix lower bound, full-square ceiling in warp units", price, saving)
    assert price == 618 and saving == 495616


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable range checks")
    prefix()
    prefix_ceiling()
    inverse()
    forward()
