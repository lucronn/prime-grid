"""Compile and replay the 32,580-byte fourth-power screen metadata.

Use a block barrier between levels. Levels 5 through 8 also need a block
barrier after all operands are loaded and before any result is stored.
Run the left transforms and join insertion after level 9, then rebase the
triple array for levels 10 through 12. Transform indices restart per axis.
"""

from contextlib import redirect_stdout
from fractions import Fraction
from itertools import batched
from math import prod

from gfn_discovery_sieve_joint import search, staged
from gfn_fourth_slots import RIGHT, SCRATCH, SIDE, THREADS, label, tree


WIDTHS = [416, 224, 55, 16, 16, 32, 64, 126, 254, 17, 318, 128, 28]
OVERWRITE = {5, 6, 7, 8}
SHIFT = (RIGHT-SCRATCH)//3


def tree_levels(primes, forward, inverse):
    """Ascend eight groups, then publish one signed inverse per leaf."""
    leaves = forward[1:]  # The inverse of two starts independently at slot 724.
    assert len(leaves) == 254
    up1 = list(range(787, 914))
    # Forward the final unpaired node at each end of the tree without a unit.
    up2 = [*range(915, 978), up1[-1]]
    up3 = list(range(979, 1011))
    up4 = list(range(699, 715))
    down1 = [*range(715, 718), *range(1011, 1024)]
    down2 = up3
    down3 = list(range(915, 979))
    down4 = [*range(787, 913), down3[-1]]

    def ascend(inputs, outputs):
        return [(inputs[2*i], inputs[2*i+1], dst) for i, dst in enumerate(outputs)]

    def descend(parents, children, outputs):
        return [(parents[i//2], children[i ^ 1], dst) for i, dst in enumerate(outputs)]

    # Three scaled siblings split the group that crosses prime 478.
    siblings2, siblings1, siblings0 = up2.copy(), up1.copy(), leaves.copy()
    siblings2[22], siblings1[44], siblings0[88] = 784, 785, 786
    published = [inverse[-p if p > 478 else p] for p in primes[1:]]
    marks = sorted(v for v in inverse if v < 0 and -v in inverse)
    return [
        ascend(leaves, up1)+[(724, 724, 914)],
        ascend(up1, up2[:-1])+[(914, 914, 783)],
        ascend(up2, up3)+[(783, up2[22], 784), (783, up1[44], 785), (783, leaves[88], 786)],
        ascend(up3, up4),
        descend(range(775, 783), up4, down1),
        descend(down1, up3, down2),
        descend(down2, siblings2, down3),
        descend(down3, siblings1, down4[:-1]),
        descend(down4, siblings0, published),
        [(inverse[-v], 783, inverse[v]) for v in marks],
    ]


def descriptors(slots, pairs):
    first, second = map(set, zip(*pairs, strict=True))
    free = iter(sorted(slots[v] for v in slots.keys()-first-second))
    transforms, transformed = [], {}
    for rank, v in enumerate(sorted(first)):
        dst = next(free) if v in second else slots[v]
        transforms.append(slots[v] | (dst << 10))
        transformed[v] = dst | (rank << 20)
    terms = [transformed[a] | (slots[b] << 10) for a, b in pairs]
    return transforms, terms


def check_terms(data, cache, pairs, values, reverse):
    """Decode each descriptor, including both halves of transformed values."""
    transforms = data["transforms"][243:] if reverse else data["transforms"][:243]
    start = SIDE if reverse else 0
    terms = data["terms"][start:start+SIDE]
    first = sorted({a for a, _ in pairs})
    sources = {code & 1023 for code in transforms}
    low, high = {}, []
    for rank, (code, a) in enumerate(zip(transforms, first, strict=True)):
        src, dst = code & 1023, code >> 10
        assert dst < 1024 and dst not in low and (dst == src or dst not in sources)
        assert cache[src] == label(a, reverse)
        low[dst] = (rank, cache[src])
        high.append(cache[src])
    cache.update(low)
    for code, (a, b), value in zip(terms, pairs, values, strict=True):
        rank, u = cache[code & 1023]
        x = cache[(code >> 10) & 1023]
        assert rank == code >> 20 and u == high[rank] == label(a, reverse)
        assert x == label(b, reverse)
        assert u*x == (Fraction(1, 16*value) if reverse else value)


def check_tree(level, updates, odd, inverse):
    """Compare each tree label with its contiguous group, without using the DAG."""
    if level < 8:
        span = 2 << min(level, 7-level)
        groups = list(batched(odd, span))
        if level in (1, 7):
            groups.pop()  # Forwarded unary tail.
        # Each level emits its tree products before any scale and graph products.
        products = list(updates.values())[:len(groups)]
        for group, result in zip(groups, products, strict=True):
            scale = 16 if group[0] > 478 else 1
            expected = prod(group) if level < 4 else Fraction(1, scale*prod(group))
            assert result == expected
        if level == 0:
            assert updates[914] == Fraction(1, 4)
        elif level == 1:
            assert updates[783] == Fraction(1, 16)
        elif level == 2:
            for i, width in enumerate((4, 2, 1)):
                assert updates[784+i] == Fraction(prod(odd[88:88+width]), 16)
    elif level == 8:
        for p in odd:
            v = -p if p > 478 else p
            assert updates[inverse[v]] == label(v, True)


def verify(data, axes, graphs, stages, slot_maps, inverse):
    """Replay only the emitted indices, using exact rational seed labels."""
    primes = sorted(graphs[0][0])
    private = sorted(set(map(abs, graphs[1][0]))-set(primes))
    assert primes[0] == 2 and len(private) == 50
    cache = dict(zip(data["forward"], map(Fraction, primes), strict=True))
    cache[724] = Fraction(1, 2)
    for i, p in enumerate(private):
        cache[725+i] = Fraction(1, 16*p)
    for i, group in enumerate(batched(primes[1:], 32)):
        cache[775+i] = Fraction(1, prod(group)*(16 if group[0] > 478 else 1))
    assert len(cache) == 314
    start = 0
    for level, stop in enumerate(data["levels"]):
        assert stop-start == WIDTHS[level] <= THREADS
        reads, updates = set(), {}
        for code in data["steps"][start:stop]:
            i, j, dst = code & 1023, (code >> 10) & 1023, code >> 20
            assert dst not in updates
            reads.update((i, j))
            updates[dst] = cache[i]*cache[j]
        assert bool(reads & updates.keys()) == (level in OVERWRITE)
        cache.update(updates)
        start = stop
        reverse = level >= 10
        if not reverse:
            check_tree(level, updates, primes[1:], inverse)
        if level < 3 or reverse:
            phase = stages[reverse][level-10 if reverse else level]
            for a, b in phase:
                assert cache[slot_maps[reverse][a*b]] == label(a*b, reverse)
        if level in (9, 12):
            check_terms(data, cache, graphs[reverse][2], axes[reverse][0], reverse)
        if level == 9:
            assert cache[724] == Fraction(1, 2)
            assert all(cache[i] == label(v, True) for v, i in inverse.items())
            cache = {i-SHIFT: cache[i] for i in inverse.values()}
    assert start == len(data["steps"]) == 1694


def plan() -> dict[str, list[int]]:
    if not __debug__:
        raise RuntimeError("enable graph checks")
    with redirect_stdout(None):
        axes, graphs = search()
        front, back, dead = staged(graphs)
    left, _, inverse = tree(graphs, front, dead)
    primes = sorted(graphs[0][0])
    forward = [left[v] for v in primes]
    levels = tree_levels(primes, forward, inverse)
    for stage, pairs in zip(levels[:3], front, strict=True):
        stage.extend((left[a], left[b], left[a*b]) for a, b in pairs)

    right = {v: i-SHIFT for v, i in inverse.items()}
    available = iter([*range(357), *range(688, 805)])
    for pairs in back:
        for a, b in pairs:
            right[a*b] = next(available)
        levels.append([(right[a], right[b], right[a*b]) for a, b in pairs])
    assert next(available, None) is None

    steps, stops = [], []
    for level, stage in enumerate(levels):
        for i, j, dst in stage:
            assert 0 <= i < 1024 and 0 <= j < 1024
            assert 0 <= dst < (1030 if level == 9 else 1024)
            steps.append(i | (j << 10) | (dst << 20))
        stops.append(len(steps))
    transforms, terms = descriptors(left, graphs[0][2])
    other, outputs = descriptors(right, graphs[1][2])
    data = dict(forward=forward, levels=stops, steps=steps,
                transforms=transforms+other, terms=terms+outputs)
    assert list(map(len, data.values())) == [255, 13, 1694, 499, 4800]
    verify(data, axes, graphs, (front, back), (left, right), inverse)
    return data


if __name__ == "__main__":
    result = plan()
    print("Plan word counts", {field: len(words) for field, words in result.items()})
    print("Widths and read-before-store levels", WIDTHS, sorted(OVERWRITE))
