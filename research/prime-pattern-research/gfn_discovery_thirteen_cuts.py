"""Lower bounds on reducing the traced graphs using signed absolute intervals."""

from collections import Counter
from functools import cache

from gfn_discovery_thirteen_binary import BANK, WORD, cap, fold_cap
from gfn_discovery_thirteen_joint import COUNTS
from gfn_discovery_thirteen_schedule import circuit


def constraints(ops, limit):
    """Expand only enough additions to expose limit+1 leaves, counting repeated edges."""
    @cache
    def trees(i, additions):
        if additions == 0:
            return (frozenset(),)
        op, a, b = ops[i]
        if op not in ("+", "-"):
            return ()
        return tuple(left | right | {i} for k in range(additions)
                     for left in trees(a, k) for right in trees(b, additions-k-1))

    cuts = {tree-{i} for i in range(len(ops)) for tree in trees(i, limit)}
    assert all(cuts)
    return sorted((s for s in cuts if not any(other < s for other in cuts)),
                  key=lambda s: (len(s), sorted(s)))


def packing(cuts):
    """Greedy certificate. Every retained constraint charges a different reduction."""
    packed = []
    while cuts:
        degrees = Counter(node for edge in cuts for node in edge)
        chosen = min(cuts, key=lambda edge: sum(degrees[i] for i in edge))
        packed.append(chosen)
        cuts = [edge for edge in cuts if edge.isdisjoint(chosen)]
    assert sum(map(len, packed)) == len(set().union(*packed))
    return packed


def capacity(p):
    lower = min(p//2, 1 << 29)
    assert cap(lower, p) >= lower and fold_cap(lower, p) >= lower
    return (WORD//2-1)//lower


@cache
def fold_floor(mode, limit):
    ops = circuit(mode, BANK[0])[0]
    cuts = constraints(ops, limit)
    packed = packing(cuts)
    print(mode, limit, "minimal constraints, disjoint", len(cuts), len(packed))
    return len(packed)


@cache
def common_floor(mode):
    """Minimum reductions at capacity three in the relaxed unit-mass graph."""
    ops = circuit(mode, max(BANK))[0]
    assert capacity(max(BANK)) == 3
    cuts = constraints(ops, 3)
    forced = frozenset(i for edge in cuts if len(edge) == 1 for i in edge)
    neighbors = [set() for _ in ops]
    for edge in cuts:
        if forced.isdisjoint(edge):
            a, b = edge
            neighbors[a].add(b)
            neighbors[b].add(a)

    @cache
    def cover(active):
        if not active:
            return frozenset()
        first = min(active)
        component = {first}
        stack = [first]
        while stack:
            fresh = (neighbors[stack.pop()] & active)-component
            component.update(fresh)
            stack.extend(fresh)
        if len(component) == 1:
            return cover(active-component)
        if component != active:
            return cover(frozenset(component)) | cover(active-component)
        # A leaf can always be covered by choosing its neighbor.
        for i in sorted(active):
            adjacent = active & neighbors[i]
            if len(adjacent) == 1:
                return adjacent | cover(active-adjacent-{i})
        pivot = max(sorted(active), key=lambda i: len(neighbors[i] & active))
        rest = active-{pivot}
        adjacent = active & neighbors[pivot]
        take = cover(rest) | {pivot}
        skip = cover(rest-adjacent) | adjacent
        return min(take, skip, key=len)

    chosen = forced | cover(frozenset(i for i, adjacent in enumerate(neighbors) if adjacent))
    assert all(chosen & edge for edge in cuts)
    masses = []
    for i, (op, a, b) in enumerate(ops):
        mass = masses[a]+masses[b] if op in ("+", "-") else 1
        assert mass <= 3
        masses.append(1 if i in chosen else mass)
    assert len(chosen) >= fold_floor(mode, 3)
    print(mode, "common mass minimum", len(chosen))
    return len(chosen)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable cut checks")
    sizes = Counter(map(capacity, BANK))
    print("Terms per field", sizes)
    for mode in COUNTS:
        for limit in sizes:
            fold_floor(mode, limit)
        common_floor(mode)
