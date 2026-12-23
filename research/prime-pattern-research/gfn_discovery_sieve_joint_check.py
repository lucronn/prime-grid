"""Replay the joint sieve in a single cache using exact pre-power rational labels."""

from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import batched
from math import ceil, prod

from gfn_axis_pruning import counts, greedy, plan
from gfn_discovery_sieve_joint import search, staged


def controls(axes, graphs):
    """Count each assembly separately from the integrated placement."""
    totals = []
    for reverse, axis in enumerate(axes):
        variants = (greedy(axis, reverse, False), plan(axis, reverse), graphs[reverse])
        totals.append([counts(graph)[-2:] for graph in variants])
    combined = [(x+y, u+v) for (x, u), (y, v) in zip(*totals, strict=True)]
    assert combined == [(6386, 206), (5791, 184), (5742, 182)]
    print("Greedy, pruned and joint raw assembly calls and issues", combined)


def layout(left, dead):
    """Reconstruct the slots from terminal use counts and preserve original ranks."""
    uses = Counter(v for pair in left[2] for v in pair)
    nodes = sorted(prod(pair) for pair in left[1])
    assert dead == [v for v in nodes if not uses[v]]
    early = {}
    for v in nodes:
        if uses[v] == 1:
            index = next(j for j, pair in enumerate(left[2]) if v in pair)
            early.setdefault(index, v)
        if len(early) == 6:
            break
    assert list(early) == [2285, 813, 2328, 1926, 1165, 1286]
    active = [v for v in nodes if uses[v] and v not in early.values()]
    names = left[0]+active+dead+list(early.values())
    slots = {v: i for i, v in enumerate(names, 1)}
    assert len(names) == len(slots) == 723
    assert [slots[v] for v in early.values()] == list(range(718, 724))
    return early, slots


def upper_tree(graphs, front, slots):
    """Populate the primes, forward graph, shadows, and all 32 D2 results."""
    left, right = graphs
    cache = [None]*1024
    for p in left[0]:
        cache[slots[p]] = p
    common = sorted(set(left[0])-{2})
    private = sorted(set(map(abs, right[0]))-set(left[0]))
    inverse = {2: 724, **{-p: 725+i for i, p in enumerate(private)}}
    for p, pos in inverse.items():
        cache[pos] = Fraction(1, 2 if p == 2 else -16*p)
    for i, group in enumerate(batched(common, 32)):
        cache[775+i] = Fraction(1, prod(group)*(16 if i >= 3 else 1))
    for phase in front:
        updates = {p*q: cache[slots[p]]*cache[slots[q]] for p, q in phase}
        assert len(updates) == len(phase)
        for name, value in updates.items():
            assert cache[slots[name]] is None and name == value
            cache[slots[name]] = value

    # The empty last pair is a unit. Its parent forwards U1[126] for free.
    cache[783] = cache[724]**4
    for j in range(128):
        cache[787+j] = prod(common[2*j:2*j+2])
    for j in range(64):
        cache[915+j] = prod(cache[787+2*j:789+2*j])
    assert cache[914] == 1 and cache[978] == cache[913]
    cache[784] = cache[783]*cache[915+22]
    cache[785] = cache[783]*cache[787+44]
    cache[786] = cache[783]*common[88]

    # Retain U3 and D1 in the upper warp across the four product issues.
    u3 = [cache[915+2*i]*cache[916+2*i] for i in range(32)]
    d1 = [cache[775+i//2]*u3[2*(i^1)]*u3[2*(i^1)+1] for i in range(16)]
    for i in range(32):
        cache[979+i] = d1[i//2]*u3[i^1]
    return cache, common, inverse


def descent(warp, cache, common, inverse):
    """Finish all reads of one warp before overwriting any operand it uses."""
    leaves = {}
    for branch in range(32*warp, 32*warp+32):
        u2 = 915+(branch^1)
        u1 = 787+2*branch
        d2 = 979+branch//2
        scratch = 1011+branch//2 if branch < 26 else 699+branch//2-13
        locations = (u2, u1, u1+1, d2 if branch%2 else scratch)
        d3 = cache[d2]*cache[784 if branch == 23 else u2]
        for j in range(4):
            index = branch*4+j
            if index >= len(common):
                continue
            sibling = 785 if index in (90, 91) else u1+((j//2)^1)
            d4 = d3*cache[sibling]
            d5 = d4*(cache[786] if index == 89 else common[index^1])
            p = common[index]
            name = -p if p > 478 else p
            assert d5 == Fraction(1, 16*p if name < 0 else p)
            assert name not in inverse and locations[j] not in leaves
            inverse[name] = locations[j]
            leaves[locations[j]] = d5
    for slot, value in leaves.items():
        cache[slot] = value


def check_outputs(cache, slots, early, preload, inverse, axes, graphs, back):
    left, right = graphs
    assert set(inverse) == set(right[0]) and len(set(inverse.values())) == 322
    order = [*early, *(j for j in range(2400) if j not in early)]
    for i in order:
        operands = [preload[i] if early.get(i) == p else cache[slots[p]] for p in left[2][i]]
        packed = (i << 18) | prod(operands)
        assert packed >> 18 == i and (packed & ((1 << 18)-1)) == axes[0][0][i]
    # The six overwritten cells must no longer act as their original labels.
    assert all(cache[slots[v]] != preload[i] for i, v in early.items())
    address = 0
    for phase in back:
        computed = {p*q: cache[inverse[p]]*cache[inverse[q]] for p, q in phase}
        assert len(computed) == len(phase)
        for name, value in computed.items():
            address += 1
            assert address not in inverse.values() and name not in inverse
            assert value == Fraction(1, -16*name if name < 0 else name)
            cache[address] = value
            inverse[name] = address
    assert address == 474
    for i, (p, q) in enumerate(right[2]):
        assert cache[inverse[p]]*cache[inverse[q]] == Fraction(1, 16*axes[1][0][i])


def replay():
    with redirect_stdout(None):
        axes, graphs = search()
        front, back, dead = staged(graphs)
    controls(axes, graphs)
    early, slots = layout(graphs[0], dead)
    state, common, initial = upper_tree(graphs, front, slots)
    marks = sorted(p for p in graphs[1][0] if p < 0 and -p in graphs[1][0])
    addresses = [*range(775, 783), 784, 785, 786, *range(718, 724)]
    for order in ((0, 1), (1, 0)):
        cache, inverse = state.copy(), initial.copy()
        for warp in order:
            if warp == 0:
                preload = {i: cache[slots[t]] for i, t in early.items()}
            descent(warp, cache, common, inverse)
            if warp == 0:
                for name, slot in zip(marks, addresses, strict=True):
                    cache[slot] = cache[inverse[-name]]*cache[783]
                    inverse[name] = slot
        check_outputs(cache, slots, early, preload, inverse, axes, graphs, back)
        print("Warp order, seeds, keys, preloads", order, 322, 4800, early)

    ladders = 254*21+18+58*23+17
    calls = ladders+238+492+2+len(marks)+3+sum(len(g[1])+2400 for g in graphs)
    assembly = 150+sum(ceil(len(stage)/32) for stage in front+back)
    batches = [len(front[0])+128, len(front[1])+64]
    assert max(batches) <= 416 and len(front[2])+3 <= 32
    issues = 214+sum(ceil(n/32) for n in batches)+4+2*7+1+150
    issues += sum(ceil(len(stage)/32) for stage in back)
    floor = 214+ceil((calls-ladders)/32)
    assert (calls, assembly, issues, floor) == (13197, 180, 418, 417)
    print("Calls, deferred assembly issues, integrated issues, fixed-ladder floor",
          calls, assembly, issues, floor)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    replay()
