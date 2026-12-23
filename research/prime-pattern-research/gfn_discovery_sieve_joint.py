"""Search a complete proper-divisor graph for the fixed shift-four sieve."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from itertools import batched
from math import ceil, gcd, prod
from random import Random
from time import process_time

from gfn_axis_pruning import counts, divisors, plan
from gfn_balanced_groups import expand, ladder, prepare, recovered
from gfn_balanced_warps import levels
from gfn_group_seeds import POWER, RADIX, trial
from gfn_strided_mask import ALL, STEP


def graph(axis, seeds, reverse):
    """A negative label carries the single 16 in a right-axis denominator."""
    values, factors = axis
    targets = [-v if reverse else v for v in values]
    parts = {}
    for v, row in zip(values, factors, strict=True):
        parts[v] = row
        for a in divisors(row):
            if a in parts:
                continue
            remaining = a
            chosen = []
            for p in row:
                if remaining % p == 0:
                    chosen.append(p)
                    remaining //= p
            assert remaining == 1
            parts[a] = chosen
    depth = dict.fromkeys(seeds, 0)
    options = {}
    minimum = min(values)
    for value in sorted(parts):
        if len(parts[value]) == 1:
            continue
        for v in ((value, -value) if reverse else (value,)):
            if reverse and v > 0 and value >= minimum:
                continue
            split = []
            for a in divisors(parts[value]):
                b = v//a
                if (a <= b or b < 0) and a in depth and b in depth:
                    split.append((1+max(depth[a], depth[b]), a, b))
            if not split:
                continue
            level = min(d for d, _, _ in split)
            if value >= minimum:
                if level <= 4:
                    options[v] = [(a, b) for d, a, b in split if d <= 4]
            elif level <= 3:
                depth[v] = level
                options[v] = [(a, b) for d, a, b in split if d == level]
    assert all(v in options for v in targets)
    consumers = defaultdict(set)
    for v, choices in options.items():
        for a, b in choices:
            consumers[a].add(v)
            consumers[b].add(v)
    print("Universe, feasible nodes, alternatives", len(parts), len(depth)-len(seeds),
          sum(map(len, options.values())))
    return depth, options, consumers, targets


def select(data, order, seeds):
    depth, choices, consumers, targets = data
    nodes = [v for v in depth if depth[v]]
    keys = (
        lambda v: (-depth[v], len(consumers[v]), -abs(v), v),
        lambda v: (-abs(v), v),
        lambda v: (len(consumers[v]), v),
    )
    live = choices.copy()
    for v in sorted(nodes, key=keys[order]):
        affected = {}
        for t in consumers[v]:
            if t in live:
                alternatives = [terms for terms in live[t] if v not in terms]
                if not alternatives:
                    break
                affected[t] = alternatives
        else:
            del live[v]
            live.update(affected)
    selected = {v: min(options, key=lambda pair: max(depth[t] for t in pair))
                for v, options in live.items()}
    used = set()
    for t in targets:
        used.update(selected[t])
    active = []
    for v in sorted(nodes, key=depth.get, reverse=True):
        if v in used:
            active.append(selected[v])
            used.update(selected[v])
    return seeds, active[::-1], [selected[t] for t in targets]


def search():
    start = process_time()
    axes = trial.axes()
    graphs = []
    for reverse, axis in enumerate(axes):
        control = plan(axis, reverse)
        print("Control", counts(control))
        data = graph(axis, control[0], reverse)
        accepted = []
        for order in range(3):
            candidate = select(data, order, control[0])
            slots = 1+len(candidate[0])+len(candidate[1])
            if slots > 1024:
                print("Order", order, "overflow", slots)
            else:
                print("Order", order, counts(candidate))
                accepted.append((*counts(candidate)[-2:], order, candidate))
        _, _, order, selected = min(accepted)
        assert order == 1
        graphs.append(selected)
    print("Planning CPU", process_time()-start)
    return axes, graphs


def operands(pairs):
    return {label for row in pairs for label in row}


def defer(level, next_level, count):
    demanded = operands(next_level)
    later = [pair for pair in level if prod(pair) not in demanded][:count]
    assert len(later) == count
    return [pair for pair in level if pair not in later], later


def staged(graphs):
    left, right = graphs
    first, second, third = levels(left)
    first, extra = defer(first, second+third, 29)
    second, late = defer(second, third, 11)
    front = [first, second+extra, third+late]
    first, second, third = levels(right)
    second, extra = defer(second, third, 21)
    back = [first, second, third+extra]
    for (seeds, nodes, outputs), stages in zip(graphs, (front, back), strict=True):
        available = set(seeds)
        for level in stages:
            assert operands(level) <= available
            made = {a*b for a, b in level}
            assert len(made) == len(level) and not made.intersection(available)
            available |= made
        assert len(available) == len(seeds)+len(nodes)
        assert operands(outputs) <= available
    print("Front and back node widths", list(map(len, front)), list(map(len, back)))
    assert list(map(len, front)) == [288, 160, 20]
    assert list(map(len, back)) == [318, 128, 28]
    dead = sorted({a*b for a, b in left[1]} - operands(left[2]))
    print("Retired left nodes", len(dead), dead[:25])
    return front, back, dead


def cache_check(graphs, front, back, dead):
    """Assign every temporary and verify the two descending warps independently."""
    left, right = graphs
    assert len(dead) == 19
    uses = defaultdict(list)
    for i, pair in enumerate(left[2]):
        for label in pair:
            uses[label].append(i)
    nodes = sorted({a*b for a, b in left[1]})
    early = {}
    for label in nodes:
        if len(uses[label]) == 1:
            early.setdefault(uses[label][0], label)
        if len(early) == 6:
            break
    assert len(early) == 6
    order = [*early, *(i for i in range(2400) if i not in early)]
    assert sorted(order) == list(range(2400))
    retired = set(dead+list(early.values()))
    labels = left[0]+[v for v in nodes if v not in retired]+dead+list(early.values())
    slots = {label: i+1 for i, label in enumerate(labels)}
    assert len(slots) == 723
    assert [slots[v] for v in dead] == list(range(699, 718))
    assert [slots[v] for v in early.values()] == list(range(718, 724))
    for rank, target in enumerate(order):
        for label in left[2][target]:
            if slots[label] >= 699:
                assert rank < 6 and early[target] == label
    print("Preloads by original rank", early)

    shared = sorted(set(left[0])-{2})
    private = sorted({abs(p) for p in right[0]}-set(left[0]))
    seeds = {2: 724, **{-p: 725+i for i, p in enumerate(private)}}
    roots = list(range(775, 783))
    scale = 783
    shadows = [784, 785, 786]
    extra = list(range(1011, 1024))+list(range(699, 718))
    assert len(extra) == 32 and max(seeds.values()) == 774
    reads = [set(shadows), set()]
    writes = [set(), set()]
    for branch in range(64):
        warp = branch//32
        u2 = 915+(branch ^ 1)
        u1 = 787+2*branch
        d2 = 979+branch//2
        owned = [u2, u1, u1+1, d2 if branch % 2 else extra[branch//2]]
        reads[warp].update([u2, u1, u1+1, d2])
        assert not writes[warp].intersection(owned)
        writes[warp].update(owned)
        for p, slot in zip(shared[4*branch:4*branch+4], owned):
            seeds[-p if p > 478 else p] = slot
    assert not writes[0].intersection(reads[1] | writes[1])
    assert not writes[1].intersection(reads[0])
    # Retire the roots after D2, the shadows after warp zero reads them,
    # and the six preloaded slots only after this warp has read the operands.
    missing = sorted(set(right[0])-seeds.keys())
    marks = roots+shadows+list(range(718, 724))
    assert len(missing) == len(marks) == 17
    assert not set(marks).intersection(reads[1] | writes[0] | writes[1] | {scale})
    for label, address in zip(missing, marks, strict=True):
        assert label == -2 or seeds[-label] in writes[0]
        seeds[label] = address
    assert len(seeds) == len(set(seeds.values())) == 322
    assert set(seeds) == set(right[0])
    assert len(right[1]) < min(seeds.values()) <= max(seeds.values()) < 1024
    assert all(slots[v] < 699 for v in operands(left[2])-set(early.values()))
    # Schedule width charges are per warp, after mixing independent products.
    assert len(front[2])+3 <= 32
    calls = 13246-5791+sum(counts(g)[-2] for g in graphs)
    widths = [len(front[0])+128, len(front[1])+64]
    assert max(widths) <= 416
    issues = [214, *(ceil(n/32) for n in widths), 4, 14+1, 75,
              *(ceil(len(level)/32) for level in back), 75]
    assert calls == 13197 and sum(issues) == 418
    print("Calls, integrated issues, fixed-ladder floor", calls, issues, sum(issues),
          214+ceil((calls-5352-1351)/32))


def positions():
    rng = Random(202612213876)
    for bits in (73, 79, 84):
        while True:
            k = rng.randrange(1 << (bits-25), 1 << (bits-24))
            if gcd(1+k*STEP, ALL) == 1:
                yield k
                break
    k = 1
    while gcd(1+k*STEP, ALL) != 1:
        k += 1
    yield k


def join(left, right):
    links = defaultdict(list)
    for i, value in enumerate(left):
        links[value].append(i)
    return sorted((i, j) for j, value in enumerate(right) for i in links.get(value, ()))


def separate(left, right):
    """Sorted lookup of independently powered keys in the opposite direction."""
    ordered = sorted((v, j) for j, v in enumerate(right))
    for i, value in enumerate(left):
        start = bisect_left(ordered, (value, -1))
        stop = bisect_right(ordered, (value, len(right)))
        for _, j in ordered[start:stop]:
            yield i, j


def replay(axes, graphs, front, back):
    forward, inverse = (graph[0] for graph in graphs)
    groups = list(batched(sorted(set(forward)-{2}), 32))
    specs = [prepare(ps, ps[0] > 478) for ps in groups]
    private = sorted({abs(p) for p in inverse}-set(forward))
    for k in positions():
        q = 1+k*STEP
        reducer = -pow(q, -1, RADIX)
        left = {p: pow(p, POWER, q) for p in forward}
        right = {2: pow(2, -POWER, q)}
        scale = pow(right[2], 4, q)
        counter = defaultdict(int)
        for g, (ps, spec) in enumerate(zip(groups, specs, strict=True)):
            seed = recovered(q, ps, spec)
            root = ladder(seed, q, reducer)*pow(RADIX, -1, q) % q
            expand(ps, root, left, scale, q, right, counter)
        for p in private:
            right[-p] = pow(16*p, -POWER, q)
        for p in inverse:
            if p not in right:
                right[p] = right[-p]*scale % q
        assert set(right) == set(inverse)
        assert counter == {"ascent": 238, "descent": 492, "subtree marks": 3}
        by_graph, direct = [], []
        for direction, (axis, model, levels_, data) in enumerate(zip(
                axes, graphs, (front, back), (left, right), strict=True)):
            for level in levels_:
                data.update({a*b: data[a]*data[b] % q for a, b in level})
            sign = -1 if direction else 1
            scale_base = 16 if direction else 1
            for value, terms in zip(axis[0], model[2], strict=True):
                assert len(terms) == 2 and prod(terms) == sign*value
                assert sum(label < 0 for label in terms) == direction
            output = [sign*data[a]*data[b] % q for a, b in model[2]]
            expected = [sign*pow(scale_base*v, sign*POWER, q) % q for v in axis[0]]
            assert output == expected
            by_graph.append(output)
            direct.append(expected)
        hits = join(*by_graph)
        assert all(a == b for a, b in zip(hits, separate(*direct), strict=True))
        assert all(pow(16*axes[0][0][i]*axes[1][0][j], POWER, q) == q-1 for i, j in hits)
        print("k, width, Fermat failure, hits", k, q.bit_length(), pow(2, q-1, q) != 1, len(hits))
        if q.bit_length() < 73:
            assert hits


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    axes, graphs = search()
    front, back, dead = staged(graphs)
    cache_check(graphs, front, back, dead)
    replay(axes, graphs, front, back)
