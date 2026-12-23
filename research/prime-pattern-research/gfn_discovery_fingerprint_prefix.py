"""Build and audit a nine-level shared prefix from the frozen 5,350-key table."""

from array import array
from hashlib import sha256
from itertools import accumulate, chain
from pathlib import Path
import sys


FROZEN = "df66077f871466faea58be58cc0c2a60a0892c63482612bd9ac7172a24f89cd7"
LEVELS = (23, 17, 32, 32, 32, 13, 32, 25, 61)
SIDE = 2675
EXTRA = 340
# Exact exponents of 2 relative to the ordinary Montgomery-domain seed powers.
# Variable input p²·2^22, multiplier input (md/2)^8, spare input R² with
# its first four squaring bits 0011, then fourteen plain squares.
VARIABLE_SHIFT = (22-87) << 20
MULTIPLIER_SHIFT = (-8-87) << 18
SPARE_SHIFT = (16*87+3) << 14


def replay(slots, stops, steps, scaled):
    """Carry formal seed exponents and a signed power of two through each barrier."""
    # One byte per exponent. Even the whole cube has total degree only 162.
    state = {}
    for i, slot in enumerate(slots):
        shift = VARIABLE_SHIFT if i < 58 else MULTIPLIER_SHIFT
        state[slot] = (1 << (8*i), shift if scaled else 0)
    if scaled:
        state[EXTRA] = (0, SPARE_SHIFT)
    begin = 0
    for end in stops:
        if not begin < end <= min(begin+320, len(steps)):
            raise ValueError("Invalid prefix level size")
        pending = {}
        for code in steps[begin:end]:
            a, b, dest = code & 1023, (code >> 10) & 1023, code >> 20
            if a not in state or b not in state:
                raise ValueError("Input read before its barrier")
            if not 0 < dest < 397 or dest in state or dest in pending:
                raise ValueError("Invalid or aliased prefix slot")
            first, s = state[a]
            second, t = state[b]
            pending[dest] = first+second, s+t
        state.update(pending)
        begin = end
    if begin != len(steps):
        raise ValueError("Unscheduled prefix operations")
    return state


def check_outputs(words, original, proposed):
    """Independently compare each cached product with its original direct triple."""
    for slot in range(1, 174):
        if original[slot][0] != proposed[slot][0]:
            raise ValueError(f"Changed monomial at slot {slot}")
    pairs = words[484:1343]
    direct = words[1343:1343+2*SIDE]
    cached = words[1343+2*SIDE:1343+4*SIDE]
    common = 3*53*VARIABLE_SHIFT
    seen = set()
    # The two row batches reuse the same 318 positions from slot 120.
    for offset, count, first_pair, left, codes in (
        (0, 223, 174, True, cached[:SIDE]),
        (223, 318, 120, False, cached[SIDE:SIDE+2092]),
        (541, 318, 120, False, cached[SIDE+2092:]),
    ):
        for code in codes:
            pair, single, index = code & 1023, (code >> 10) & 1023, code >> 20
            if not first_pair <= pair < first_pair+count or not 0 <= index < SIDE:
                raise ValueError("Pair or output outside its batch")
            index += 0 if left else SIDE
            if index in seen:
                raise ValueError("Duplicate output")
            seen.add(index)
            previous = direct[index]
            target = sum(original[(previous >> shift) & 1023][0] for shift in (0, 10, 20))
            product = pairs[offset+pair-first_pair]
            inputs = product & 1023, product >> 10, single
            if not all(0 < slot < first_pair for slot in inputs):
                raise ValueError("Overwritten operand")
            signature, shift = (sum(values) for values in zip(*(proposed[i] for i in inputs)))
            if signature != target or shift != common:
                raise ValueError(f"Wrong monomial or scale at key {index}")
    if len(seen) != 2*SIDE:
        raise ValueError("Missing comparison key")


def prefix(words):
    """Return 119 original slots, cumulative stops and encoded product instructions."""
    if not __debug__:
        raise RuntimeError("Enable the structural assertions")
    if words.typecode != "I" or words.itemsize != 4 or sha256(words).hexdigest() != FROZEN:
        raise ValueError("Expected the frozen fingerprint grid")
    slots = list(words[135:254])
    assert slots == [*range(1, 59), *range(174, 235)]
    assert list(words[74:135]) == [d for d in range(458, 639, 2) if d % 3]
    original = replay(slots, words[254:264], words[264:484], False)
    assert set(original) == set(range(1, 340))

    # Columns use the 54 variable primes in slots 5..58. Infer destinations
    # from the old graph, so the later 859 pairs and both probe batches agree.
    fields = range(5, 59)
    total = sum(original[p][0] for p in fields)
    destinations = {original[i][0]: i for i in range(59, 174)}
    assert len(destinations) == 115
    temporary = chain(range(235, EXTRA), range(EXTRA+1, 388))
    levels = [[] for _ in LEVELS]
    depth = dict.fromkeys([*slots, EXTRA], 0)

    def combine(a, b, level=None, dest=None):
        earliest = max(depth[a], depth[b])+1
        if level is None:
            level = earliest
        if dest is None:
            dest = next(temporary)
        assert earliest <= level <= len(levels) and dest not in depth
        levels[level-1].append(a | (b << 10) | (dest << 20))
        depth[dest] = level
        return dest

    correction = EXTRA
    for _ in range(4):
        correction = combine(correction, correction)

    children = {}
    local = {}
    # These complement leaves have no consumers before level 7. Delay them
    # to keep each of the first eight layers within one 32-thread warp.
    due = {3: iter([3]+[5]*9), 4: iter([4]*27+[5]*13+[6]*4)}

    def tree(items):
        if len(items) == 1:
            return items[0]
        mid = len(items)//2
        a, b = tree(items[:mid]), tree(items[mid:])
        node = combine(a, b)
        children[node] = a, b
        return node

    def descend(node, outside):
        a, b = children[node]
        for child, sibling in ((a, b), (b, a)):
            if child in children:
                descend(child, combine(outside, sibling))
            else:
                ready = max(depth[outside], depth[sibling])+1
                local[child] = combine(outside, sibling, next(due[ready]))

    ends = list(accumulate([7]*6+[6]*2, initial=0))
    groups = [fields[a:b] for a, b in zip(ends, ends[1:])]
    roots = [tree(group) for group in groups]
    for root in roots:
        a, b = children[root]
        descend(a, b)
        descend(b, a)

    # The opposite half contributes four roots. Inside the same half use
    # the neighboring root and the opposite pair to omit just this group.
    pairs = [combine(roots[i], roots[i+1]) for i in range(0, 8, 2)]
    halves = [combine(pairs[i], pairs[i+1]) for i in (0, 2)]
    root = combine(*halves)
    for i, group in enumerate(groups):
        triple = combine(roots[i ^ 1], pairs[(i//2) ^ 1])
        outside = combine(triple, halves[(i//4) ^ 1])
        for p in group:
            dest = destinations[total-original[p][0]]
            combine(outside, local[p], 7 if p < 35 else 8, dest)

    cube = combine(combine(root, root), combine(root, correction))
    for seed in slots[58:]:
        combine(cube, seed, dest=destinations[3*total+original[seed][0]])

    assert tuple(map(len, levels)) == LEVELS and next(temporary, None) is None
    stops = list(accumulate(LEVELS))
    steps = list(chain.from_iterable(levels))
    proposed = replay(slots, stops, steps, True)
    assert set(proposed) == set(range(1, 388))
    check_outputs(words, original, proposed)
    return slots, stops, steps


if __name__ == "__main__":
    table = array("I", bytes.fromhex(Path(sys.argv[1]).read_text()))
    original_slots, boundaries, products = prefix(table)
    print("Seeds, stops, products, verified keys", len(original_slots), boundaries, len(products), 2*SIDE)
    print("Packed product SHA-256", sha256(array("I", products)).hexdigest())
