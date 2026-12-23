"""Nonuniform forward radii on the 18-layer generalized Fermat square."""

from fractions import Fraction
from itertools import product
from math import ceil
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from typing import NamedTuple

import gfn_discovery_phase_coupling as coupling
import gfn_discovery_phase_siblings as siblings
from gfn_discovery_phase_folds import K, LIMIT, Q, alternating, biased, weighted
from gfn_discovery_phase_inverse import DEPTH, GATES, WARP_SCALE, capacity
from gfn_discovery_phase_join import centered
from gfn_discovery_phase_lanes import count, mapping
from gfn_half_fold_check import folded_bound, raw_bounds
from structure import progression_primes


# A and B are corrected outputs with a low and high weighted input respectively.
A, B, HIGH = range(3)


class Tree(NamedTuple):
    state: int
    cost: int
    left: "Tree | None" = None
    right: "Tree | None" = None


def choices(depth, left, right):
    """List certified outcomes for one orientation, charging every frequency."""
    low = B if right.state == HIGH else A
    cost = left.cost + right.cost
    yield Tree(low, cost+(1 << depth), left, right)
    if left.state == A or (left.state == B and right.state != HIGH):
        yield Tree(HIGH, cost, left, right)


def merges(depth, left, right):
    for x, y in product(left, right):
        yield from choices(depth, x, y)


def cheapest(rows):
    """Keep the least aggregate price for each ordered tuple of states."""
    best = {}
    for row in rows:
        key = tuple(node.state for node in row)
        cost = sum(node.cost for node in row)
        if key not in best or cost < best[key][0]:
            best[key] = cost, row
    return [row for _, row in best.values()]


def singles(nodes):
    return [node for node, in cheapest((t,) for t in nodes)]


def free_tree(levels=DEPTH):
    nodes = [Tree(A, 0)]
    for d in range(levels):
        nodes = singles(merges(d, nodes, nodes))
    return min((n for n in nodes if n.state != HIGH), key=lambda n: n.cost)


def mask(row):
    return tuple(node.state != HIGH for node in row)


def combine(depth, rows, *, tie_inputs=False, tie_outputs=False):
    """Merge pairs of pending offset groups with optional warp equalities."""
    def candidates():
        for x, y in product(rows, repeat=2):
            if tie_inputs and mask(x) != mask(y):
                continue
            for row in product(*(choices(depth, a, b) for a, b in zip(x, y, strict=True))):
                if not tie_outputs or len(set(mask(row))) == 1:
                    yield row
    return cheapest(candidates())


def reduce_rows(depth, rows):
    """Consume the highest remaining bit within a vector of pending offsets."""
    def candidates():
        for row in rows:
            k = len(row)//2
            yield from product(*(choices(depth, row[i], row[i+k]) for i in range(k)))
    return cheapest(candidates())


def uniform_tree(*, preexchange=True):
    """Natural orientation and one fold choice per offset across all groups."""
    # In columns level 0 is tied across the bit consumed at level 4.
    leaf = Tree(A, 0)
    rows = [(node, node) for node in choices(0, leaf, leaf)]
    rows = combine(1, rows)
    rows = combine(2, rows, tie_inputs=preexchange)
    rows = combine(3, rows)
    rows = reduce_rows(4, rows)
    rows = combine(5, rows)
    rows = combine(6, rows, tie_inputs=preexchange)
    rows = combine(7, rows)
    rows = combine(8, rows)
    columns = [node for node, in rows]

    # Middle levels 9..12 agree across the two bits consumed at 15 and 16.
    # The first four copies can start with independently optimized columns.
    nodes = singles(merges(9, columns, columns))
    rows = [row for row in product(nodes, repeat=4) if len(set(mask(row))) == 1]
    for depth in (10, 11, 12):
        rows = combine(depth, rows, tie_outputs=True)
    rows = combine(13, rows)
    rows = combine(14, rows, tie_inputs=preexchange)
    rows = reduce_rows(15, rows)
    rows = reduce_rows(16, rows)

    # Level 17 must correct. Duplicate the cheaper side to make all earlier
    # required decisions identical across the final bit.
    side = min((node for node, in rows), key=lambda t: t.cost)
    return next(choices(17, side, side))


def offsets(root, depth):
    rows = []
    nodes = [root]
    for _ in range(depth):
        rows.append([int(n.state != HIGH) for n in nodes])
        nodes = [n.left for n in nodes]+[n.right for n in nodes]
    return rows[::-1], nodes


def slots(tree, *, preexchange=True):
    """Map every decision to an unrolled register site and its 32 lanes."""
    middle, columns = offsets(tree, 9)

    def price(row, masks):
        physical = [layer*(1 << i) for i, layer in enumerate(masks)]
        return count(physical, mapping(row, False, preexchange=preexchange))

    # One column block takes two adjacent offsets of eight octet positions.
    assert all(x is y for x, y in zip(columns[::2], columns[1::2], strict=True))
    prices = {}
    for node in columns[::2]:
        if id(node) not in prices:
            prices[id(node)] = price(None, offsets(node, 9)[0])
    middle_slots = [price(i, middle) for i in range(4)]
    assert all(x == middle_slots[0] for x in middle_slots)
    return tuple(11*(sum(prices[id(t)][i] for t in columns[::2])+512*middle_slots[0][i])
                 for i in range(4))

def check_classes():
    """Prove the three-state necessary test and sufficiency using bias alone."""
    high_min = Q+weighted(Q, Q)
    low_min = min(centered(Q)+weighted(Q, Q), biased(Q, Q, Q, True))
    high_later = low_min+weighted(Q, low_min)
    b_min = min(centered(Q)+weighted(Q, high_min), biased(Q, Q, high_min, True))
    assert low_min > Q and high_min > 3*K//2
    assert high_min+weighted(Q, Q) >= LIMIT
    assert b_min+weighted(Q, high_later) >= LIMIT
    low_max = biased(Q, Q, LIMIT-1, True)
    a_max = biased(Q, Q, low_max, True)
    assert Q < a_max < low_max < 3*K//2
    assert a_max+weighted(Q, LIMIT-1) < LIMIT
    assert low_max+weighted(Q, low_max) < LIMIT
    print("First H, later H floor, B floor, forbidden excess",
          high_min, high_later, b_min, b_min+weighted(Q, high_later)-LIMIT)

    # Giving every unit correction the ideal radius q//2 breaks this lemma.
    ideal = Q//2+weighted(Q, Q)
    ideal_b = Q//2+weighted(Q, high_min)
    other = ideal+weighted(Q, ideal)
    assert ideal_b+weighted(Q, other) < LIMIT


def miniature():
    """Exhaust independent decisions at every site of a small transform."""
    for levels, actions in ((2, range(6)), (3, range(2))):
        gates = 1 << (levels-1)
        optimum = levels*gates
        for row in product(actions, repeat=levels*gates):
            words = [Q]*(2*gates)
            folds = 0
            for i, code in enumerate(row):
                depth, pair = divmod(i, gates)
                span = gates >> depth
                x = 2*(pair//span)*span+pair%span
                y = x+span
                a, b = words[x], words[y]
                if code >= 3:
                    a, b = b, a
                fold = code % 3
                folds += int(fold > 0)
                r = centered(a)+weighted(Q, b) if fold == 2 else biased(Q, a, b, fold)
                if r >= LIMIT:
                    break
                words[x] = words[y] = r
            else:
                if max(words) < 3*K//2:
                    optimum = min(optimum, folds)
        assert optimum == free_tree(levels).cost
        print("Small levels, schedules, minimum folds", levels, len(actions)**(levels*gates), optimum)


def verify_radii(tree, fields):
    """Replay actual biased rules once per distinct subtree for each field."""
    nodes = {}
    def visit(node):
        key = id(node)
        if key in nodes:
            return
        if node.left is not None:
            visit(node.left)
            visit(node.right)
        nodes[key] = node

    visit(tree)
    increased = []
    for q in fields:
        seen = {}
        for key, node in nodes.items():
            if node.left is None:
                seen[key] = q
                continue
            a, b = seen[id(node.left)], seen[id(node.right)]
            r = biased(q, a, b, node.state != HIGH)
            assert r < LIMIT
            seen[key] = r
        final = seen[id(tree)]
        assert final < 3*K//2
        loose = folded_bound(final, q)
        difference = loose-folded_bound(alternating(q)[-1], q)
        if difference > 0:
            increased.append(difference)
        raw = raw_bounds(q, loose, 0xff)
        assert all(x+folded_bound(x, q) < LIMIT for x in raw)
        if q == Q:
            print("Subtrees, peak before terminal, final at q", len(nodes), max(seen.values()), final)
    print("Fields, increased terminal bounds, largest increase", len(fields), len(increased), max(increased, default=0))


def ties(*, preexchange=True):
    """Recover offset equalities in the existing layout, removing group bits."""
    column = {0: {0, 16}, 1: {0, 64}, 5: {0, 4}}
    middle = {i: {0, 2, 4, 6} for i in range(4)}
    middle[4] = {0, 1, 8, 9}
    middle.update({i: {0, 1} for i in (5, 6, 7)})
    if not preexchange:
        column = {0: {0, 16}}
        middle[4] = {0, 1}
    for row in (None, 0, 1, 2, 3):
        required = column if row is None else middle
        for d, (_, warps) in enumerate(mapping(row, False, preexchange=preexchange)):
            span = 256 >> d
            for warp in warps:
                for site in zip(*warp, strict=True):
                    differences = {(pair ^ site[0]) % span for pair in site}
                    assert differences == required.get(d, {0})


def check_forward():
    check_classes()
    miniature()
    ties()
    ties(preexchange=False)
    fields = [q for q in progression_primes(1 << 19, Q) if q >= 810_024_961]
    assert len(fields) == 64 and fields[-1] == Q
    free = free_tree()
    uniform = uniform_tree()
    plain = uniform_tree(preexchange=False)
    assert (free.cost, uniform.cost, plain.cost) == (1_043_226, 1_106_432, 1_078_336)
    for tree in (free, uniform, plain):
        verify_radii(tree, fields)
        print("Forward corrections, ideal slots", tree.cost, tree.cost*WARP_SCALE)
    packed = slots(uniform)
    assert packed == (3_042_688,)*4
    assert packed[0] == uniform.cost*WARP_SCALE
    assert slots(plain, preexchange=False) == (2_965_424,)*4
    layers, _ = offsets(uniform, DEPTH)
    assert sum(sum(row) << d for d, row in enumerate(layers)) == uniform.cost
    # At group 2 the inherited orientation puts the right input on the
    # plain side. Any pending high input there invalidates a skip.
    conflicts = sum(not fold and not layers[d-1][len(row)+i]
                    for d, row in enumerate(layers) if d >= 2
                    for i, fold in enumerate(row))
    assert conflicts
    print("Warp-uniform slots, reversed-arm conflicts by offset", packed[0], conflicts)
    reference = WARP_SCALE*(3*36+2*19)*GATES
    assert reference == 52_625_408 and capacity(1) == 8*GATES
    for tree in (free, uniform, plain):
        delta = 2*WARP_SCALE*(9*GATES-tree.cost)
        print("Forward-only price reduction, square, percentage", delta, reference-delta,
              float(100*delta/reference))
    return layers


def reset_bound():
    """Cancel input and output credits on each side of the three interior runs."""
    assert coupling.unrestricted() == 242 and coupling.minimum_masks() == 215
    assert coupling.LOW < 3*(Q//2)
    scaled = siblings.solve(extra_bias=True, credit_exit=True)
    assert scaled == 316
    forward = Fraction(77, 2)+Fraction(scaled, 3)+3*120+40

    # The first two inverse inequalities are checked by the coupling replay.
    # Carry an additional 3/8 credit per compact join from the third run.
    coupling.inverse()
    for a, b, c, d in product(range(9), repeat=4):
        if 2*a+b > 16 or 2*b+c > 16 or c+d > 8:
            continue
        # Every 31-product mask has at least two doubles at the last inverse
        # level. More than six skips there forces at least 32 products.
        products = 31+int(d > 6)
        price = products+2*(64-a-b-c-d)
        assert 8*price+4*((a+1)//2)-3*(8-d) >= 8*121
    prefix = min(8*(77+2*(160-a-b-c-d))+3*((a+1)//2)
                 for a, b, c, d in product(range(17), repeat=4)
                 if 2*a+b <= 32 and 2*b+c <= 32 and 2*c+d <= 32)
    assert prefix == 2455
    inverse = 40+127+122+121+Fraction(prefix, 16)
    total = ceil(45_056*(forward+inverse))
    assert total == 49_889_195
    print("Forward, inverse, rounded warp floor, ceiling", forward, inverse, total,
          52_625_408-total)


def replay_square(layers):
    from gfn_discovery_phase_square import ROOT, setup

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        fields = setup(folder)
        mask = "".join(str(flag) for row in layers for flag in row)
        assert len(mask) == (1 << DEPTH)-1
        binary = folder/"square"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
             "-I", ROOT, ROOT/"gfn_discovery_phase_square.cpp", "-o", binary], check=True)
        result = run([binary, "--forward-folds"], input=fields+mask+"\n",
                     text=True, stdout=PIPE, timeout=90, check=True)
        forward = next(line for line in result.stdout.splitlines() if line.startswith("scalar "))
        assert "verified 23068672 scale and wrap controls 22 " in result.stdout
        assert int(forward.split()[4]) == 32*3_042_688
        print("Square across 11 fields, 23,068,672 words, 22 controls", forward)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification")
    masks = check_forward()
    reset_bound()
    replay_square(masks)
