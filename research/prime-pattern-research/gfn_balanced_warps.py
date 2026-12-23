"""Replay the warp schedule with exact rational labels before exponentiation."""

from collections import Counter
from fractions import Fraction
from itertools import batched, combinations
from math import ceil, prod

from gfn_axis_pruning import plan
from gfn_balanced_groups import positions
from gfn_group_seeds import trial


def levels(graph):
    seeds, nodes, _ = graph
    depth = dict.fromkeys(seeds, 0)
    result = [[], [], []]
    for a, b in nodes:
        d = 1+max(depth[a], depth[b])
        depth[a*b] = d
        result[d-1].append((a, b))
    return result


def output(graph, cache, values, inverse=False):
    """Place triple products first and restore rank from the packed value."""
    rows = graph[2]
    order = sorted(range(len(rows)), key=lambda i: -len(rows[i]))
    packed = [(i << 18) | values[i] for i in order]
    restored = [None]*len(rows)
    for word, i in zip(packed, order, strict=True):
        x = word % (1 << 18)
        actual = prod(cache[t] for t in rows[i])
        assert actual == (Fraction(1, 16*x) if inverse else x)
        assert word < 1 << 32
        restored[word >> 18] = x
    assert restored == values
    extras = [sum(len(rows[i]) == 3 for i in w) for w in batched(order, 32)]
    assert extras == ([32, 32, 23]+[0]*72 if inverse else [32, 3]+[0]*73)
    return len(extras)+sum(bool(n) for n in extras)


def assemble(level, cache):
    writes = {a*b: cache[a]*cache[b] for a, b in level}
    assert not writes.keys() & cache.keys() and len(writes) == len(level)
    cache.update(writes)


def sectors(shared, private):
    # Preserve the original subtable offsets, even though the digit values change.
    from array import array
    from contextlib import redirect_stdout
    from gfn_group_seeds import schedule

    with redirect_stdout(None):
        old, _, _, _ = schedule()
    words = array("I", old[2*5830*4:2*5830*4+135*68])
    offsets, old_rows = {}, []
    for i in range(135):
        row = []
        for j in range(words[17*i+1]):
            index = 17*i+2+5*j
            p, offset = words[index:index+2]
            row.append(p)
            offsets[p] = offset
        old_rows.append(row)
    assert set(offsets) == set(shared+private)
    old_loads = [[row[j] for row in warp if len(row) > j]
                 for warp in batched(old_rows, 32) for j in range(3)]
    new_loads = list(batched(shared, 32))+list(batched(private, 32))
    for name, loads in (("391", old_loads), ("314", new_loads)):
        counts = [sum(len({(offsets[p]+k % p)//16 for p in lanes}) for lanes in loads)
                  for k in positions()]
        assert len(counts) == 18 and max(counts) <= 304
        print("Residue sectors", name, Counter(counts))


def early_pairs(graph, reverse, count):
    """Move products of two seed operands into earlier idle lanes."""
    seeds, _, rows = graph
    pool = set(seeds)
    triples = [i for i, row in enumerate(rows) if len(row) == 3]
    eligible = [i for i in triples if sum(p in pool for p in rows[i]) >= 2]
    assert len(eligible) == (82 if reverse else 35)
    early = eligible[:count]
    rest = [i for i in triples if i not in early]
    binary = [i for i, row in enumerate(rows) if len(row) == 2]
    order = rest+early+binary if reverse else rest+binary[:1]+early+binary[1:]
    assert sorted(order) == list(range(2400))
    # Compare all revised products as rationals, including the scale on a negative seed.
    labels = {p: Fraction(1, -16*p if p < 0 else p) if reverse else p for p in seeds}
    temporary = {}
    for i in early:
        row = rows[i]
        j, k = next((j, k) for j, k in combinations(range(3), 2) if row[j] in pool and row[k] in pool)
        temporary[i] = labels[row[j]]*labels[row[k]], row[3-j-k]
    for level in levels(graph):
        assemble(level, labels)
    for i, (value, third) in temporary.items():
        assert value*labels[third] == prod(labels[t] for t in rows[i])
    return order, early, rest


def compact(first, second, shared, private):
    """Check a second overlap retaining the left DAG through leaf publication."""
    front = levels(first)
    consumed = {p for row in first[2] for p in row}
    dead = {a*b for a, b in front[0]}-consumed
    assert len(dead) >= 9
    release = sorted(dead)[:9]
    labels = first[0]+sorted([a*b for a, b in front[0]], key=lambda p: p in release)
    labels.extend(a*b for level in front[1:] for a, b in level)
    slots = {p: i+1 for i, p in enumerate(labels)}
    assert len(slots) == 705 and {slots[p] for p in release} == set(range(521, 530))
    live = {slots[p] for p in consumed}
    # One warp produces level 3 of the ascent and passes its registers to levels
    # 4, D1 and D2. Pack the 30 independent products into unused lanes.
    assert len(front[2])+3 == 30
    for lane in range(32):
        parent = lane//2
        other = 2*(parent ^ 1)
        assert 0 <= other < other+1 < 32 and other//4 == lane//4
        assert (lane ^ 1)//2 == parent
    # In the next epoch a branch retires exactly the slots it or its warp read.
    # Map the final (padding) D2 location to slot zero.
    u1, u2, u3 = 769, 897, 961
    d2 = lambda i: (993+i) % 1024
    reads = [set() for _ in range(2)]
    writes = [set() for _ in range(2)]
    seeds = {2: 756, **{-p: 706+i for i, p in enumerate(private)}}
    for branch in range(64):
        warp = branch//32
        owned = [u2+(branch ^ 1), u1+2*branch, u1+2*branch+1,
                 d2(branch//2) if branch%2 else u3+branch//2]
        reads[warp].update(owned[:3]+[d2(branch//2)])
        assert not writes[warp].intersection(owned)
        writes[warp].update(owned)
        for p, slot in zip(shared[4*branch:4*branch+4], owned):
            assert slot and slot not in live
            seeds[-p if p > 478 else p] = slot
    assert not writes[0] & (reads[1] | writes[1]) and not writes[1] & reads[0]
    missing = sorted(set(second[0])-seeds.keys())
    marks = list(range(757, 765))+list(range(521, 530))
    assert not set(marks) & live and len(missing) == 17
    for p, slot in zip(missing, marks, strict=True):
        assert p == -2 or seeds[-p] in writes[0]
        seeds[p] = slot
    assert len(seeds) == len(set(seeds.values())) == 322
    assert min(seeds.values()) > len(second[1]) and max(seeds.values()) < 1024
    # In triple-first order, physical warp 1 has 29 free second-product lanes.
    # Assign branches 0..31 to that same warp, with a sync before reading marks.
    assert sum(len(row) == 3 for row in first[2]) == 35
    assert 35-32+len(marks) <= 32
    costs = [214, 13, 7, 4, 14+77, 8, 5, 1, 78]
    assert sum(costs) == 421
    print("Compact overlap, released labels, warp issues and count floor",
          release, costs, sum(costs), 214+ceil((13246-5352-1351)/32))
    # U3 is now register-only. Stage twenty early pairs in its old slots.
    order, early, rest = early_pairs(first, False, 20)
    assert len(rest) == 15 and order[16:36] == early
    assert len(rest)+len(marks) == 32
    for rank, product_id in enumerate(early, 16):
        slot = u3+rank-16
        warp = rank//32
        # The consumer preloads the pair before its own warp retires that slot.
        assert order[rank] == product_id and slot in writes[warp] and slot not in reads[1-warp]
    _, late, rest = early_pairs(second, True, 23)
    assert len(rest) == 64 and len(second[1])+len(late) < min(seeds.values())
    left_batches = [274+127+1+13, 149+63+1+7]
    right_batches = [242+14, 148+9, 29]
    issues = [214, *(ceil(n/32) for n in left_batches), 4, 14+75+1,
              *(ceil(n/32) for n in right_batches), 75+2]
    assert max(left_batches+right_batches) <= 416
    assert sum(issues) == 214+ceil((13246-5352-1351)/32) == 419
    print("Early-pair batch widths, issues, saving", left_batches, right_batches, issues, 1-419/506)


def study():
    left, right = trial.axes()
    first, second = plan(left, False), plan(right, True)
    shared = sorted(set(first[0])-{2})
    private = sorted({abs(p) for p in second[0]}-set(first[0]))
    groups = list(batched(shared, 32))
    sectors(shared, private)
    forward = dict(zip(first[0], first[0], strict=True))
    half = Fraction(1, 2)
    roots = [Fraction(1, prod(ps)*(16 if ps[0] > 478 else 1)) for ps in groups]
    private_seeds = {-p: Fraction(1, 16*p) for p in private}
    initial = len(forward)+len(roots)+len(private_seeds)+1
    assert initial == 314
    tree = {(g, 32+j): forward[p] for g, ps in enumerate(groups) for j, p in enumerate(ps)}
    ascent = []
    shadows = {}
    for stage, level in enumerate(levels(first)):
        base = 16 >> stage
        writes = {}
        count = 0
        for g in range(8):
            for i in range(base, 2*base):
                if (g, 2*i) in tree:
                    writes[g, i] = tree[g, 2*i]*tree.get((g, 2*i+1), 1)
                    count += (g, 2*i+1) in tree
        # A single unary node may alias its child. No new product slot is needed.
        if stage == 0:
            scale = half*half
            count += 1
        elif stage == 1:
            scale *= scale
            count += 1
        else:
            # Keys are the children receiving the scale on the way down.
            for node in (15, 29, 57):
                shadows[2, node] = tree[2, node ^ 1]*scale
            count += len(shadows)
        assemble(level, forward)
        tree.update(writes)
        ascent.append((len(level), count))
    assert ascent == [(274, 128), (149, 64), (27, 35)]
    left_warps = output(first, forward, left[0])
    # In the second triple-output warp, lanes 0..2 finish their left key.
    # Lanes 3..18 compute the sibling product needed for their own D1.
    d1 = []
    for lane in range(3, 19):
        g, child = divmod(lane-3, 2)
        other = (2+child) ^ 1
        sibling = tree[g, 2*other]*tree[g, 2*other+1]
        d1.append(roots[g]*sibling)
    # Each lane reads a D1 register in this warp via a three-word shuffle.
    d2 = []
    for lane in range(32):
        g, child = divmod(lane, 4)
        source = 3+lane//2
        assert 3 <= source < 19
        d2.append(d1[source-3]*tree[g, (4+child) ^ 1])
    # Index 0 is reserved. Count only stored internal products, aliasing the unary one.
    peak = 1+initial+1+(len(forward)-len(first[0]))+sum(n for _, n in ascent)-2+len(d2)
    assert peak == 1023
    del forward

    def down(g, node, parent):
        other = shadows.get((g, node), tree.get((g, node ^ 1), 1))
        value = parent*other
        return value, int(other != 1)

    # Each lane owns a four-leaf interval. It retains all internal inverses locally.
    inverse = {2: half, **private_seeds}
    by_warp = [Counter(), Counter()]
    for branch in range(64):
        g, local = divmod(branch, 8)
        warp = branch//32
        i = 8+local
        d3, used = down(g, i, d2[branch//2])
        by_warp[warp]["d3"] += used
        for j in (2*i, 2*i+1):
            if (g, j) not in tree:
                continue
            d4, used = down(g, j, d3)
            by_warp[warp]["d4"] += used
            for node in (2*j, 2*j+1):
                p = groups[g][node-32]
                value, used = down(g, node, d4)
                by_warp[warp]["d5"] += used
                label = -p if p > 478 else p
                assert label not in inverse
                inverse[label] = value
                if -p in second[0] and p in second[0]:
                    assert warp == 0
    assert [list(w.values()) for w in by_warp] == [[32, 64, 128], [32, 62, 126]]
    # Warp zero publishes then rereads its own 16 odd leaves after a warp sync.
    missing = sorted(set(second[0])-inverse.keys())
    assert len(missing) == 17 and -2 in missing
    for p in missing:
        inverse[p] = inverse[-p]*scale
    assert len(inverse) == 322 and set(inverse) == set(second[0])
    for p, x in inverse.items():
        assert x == Fraction(1, -16*p if p < 0 else p)

    right_widths = []
    for level in levels(second):
        right_widths.append(len(level))
        assemble(level, inverse)
    assert len(inverse) == 741
    right_warps = output(second, inverse, right[0], True)
    assert right_widths == [242, 148, 29]
    issue = [8*21+2*23, *(ceil((a+b)/32) for a, b in ascent), left_warps+2,
             2*(1+2+4)+1, *(ceil(w/32) for w in right_widths), right_warps]
    assert issue == [214, 13, 7, 2, 79, 15, 8, 5, 1, 78] and sum(issue) == 422
    print("Ascent, descent, slots incl zero", ascent, by_warp, peak)
    print("Warp products by epoch, sum, saving", issue, sum(issue), 1-sum(issue)/506)
    compact(first, second, shared, private)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable graph checks")
    study()
