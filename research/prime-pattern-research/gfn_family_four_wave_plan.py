"""Pack the frozen fourth-power graph into two consecutive CUDA cache lifetimes."""

from array import array
from hashlib import sha256
from itertools import accumulate, chain
from pathlib import Path
from sys import byteorder
from tempfile import TemporaryDirectory

import gfn_family_four_mark as mark


SIDE = 2675
SLOTS = 1002
FIRST_PRODUCT = 160
COUNTS = (830, 842)
TRANSFORMS = (358, 341)
STOPS = [592, 815, 830, 1026, 1639, 1672]
MASK = 1023
DIGEST = "2150b042628b6efa07cf28e27c541b389d95c0c310c6453bd319996bfb7c26d3"


def pack_axis(products, terminals, operands, product_base, rank_base):
    # Ascending original IDs supply a topological order. Each level reads
    # only values from earlier levels, independent of block width.
    def local(slot):
        if slot < FIRST_PRODUCT:
            return slot
        assert product_base <= slot < product_base+len(products)
        return FIRST_PRODUCT+slot-product_base

    levels = [[], [], []]
    depth = [0]*FIRST_PRODUCT
    for dest, (i, j) in enumerate(products, FIRST_PRODUCT):
        a, b = local(i), local(j)
        level = max(depth[a], depth[b])
        levels[level].append(a | b << 10 | dest << 20)
        depth.append(level+1)

    # A converted value occupies its source unless a terminal still
    # needs the unconverted value. Five left-hand nodes need both.
    raw = {local(j) for _, j in terminals}
    transforms = []
    extra = len(depth)
    for i in operands:
        src = local(i)
        dest = src
        if src in raw:
            dest = extra
            extra += 1
        transforms.append(src | dest << 10)
    assert extra <= SLOTS
    terms = []
    for i, j in terminals:
        rank = i-rank_base
        assert 0 <= rank < len(transforms)
        dest = transforms[rank] >> 10
        terms.append(local(j) | dest << 10 | rank << 20)
    return levels, transforms, terms


def verify(payload, x, y):
    """Decode the actual stream, committing an entire level at each barrier."""
    words = array("I", payload)
    assert byteorder == "little" and words.itemsize == 4 and len(words) == 13_159
    seeds, stops = words[:82], words[82:88]
    steps, transforms, terms = words[88:1760], words[1760:2459], words[2459:7809]
    assert words[7809:].tolist() == x+y and stops.tolist() == STOPS
    assert seeds[:2].tolist() == [2, 5] and max(seeds) == 431 and len(set(seeds)) == 82

    # On the left (v,h) means v^(-4N) lambda^h, on the right v^(4N) lambda^h.
    # Disjoint seed sets prevent stale reads from the preceding phase.
    start = transform_start = 0
    for axis, values in enumerate((x, y)):
        if axis == 0:
            cache = {82+i: (p, 0) for i, p in enumerate(seeds[:77])}
        else:
            cache = {i: (p, 0) for i, p in enumerate(seeds)}
            cache[159] = (1, 1)
        for stop in stops[3*axis:3*axis+3]:
            writes = {}
            for op in steps[start:stop]:
                a, b, dest = op & MASK, (op >> 10) & MASK, op >> 20
                assert a in cache and b in cache
                assert FIRST_PRODUCT <= dest < FIRST_PRODUCT+COUNTS[axis]
                assert dest not in writes and dest not in cache
                u, h = cache[a]
                v, k = cache[b]
                writes[dest] = u*v, h+k
            cache.update(writes)
            start = stop

        stop = transform_start+TRANSFORMS[axis]
        ops = transforms[transform_start:stop]
        transform_start = stop
        source = [op & MASK for op in ops]
        target = [op >> 10 for op in ops]
        assert len(set(source)) == len(set(target)) == len(ops)
        for src, dst in zip(source, target, strict=True):
            assert src in cache and dst < SLOTS
            assert dst == src or dst not in cache
            if axis == 0:
                assert dst >= 82 and dst != 159
        assert len(set(target)-set(source)) == (5 if axis == 0 else 0)
        converted = [cache[src] for src in source]
        for dst in target:
            cache.pop(dst, None)

        ranks = set()
        for word, expected in zip(terms[axis*SIDE:(axis+1)*SIDE], values, strict=True):
            raw, dst, rank = word & MASK, (word >> 10) & MASK, word >> 20
            assert raw in cache and rank < len(ops) and dst == target[rank]
            a, h = cache[raw]
            b, k = converted[rank]
            assert a*b == expected and h == axis and k == 0
            ranks.add(rank)
        assert len(ranks) == len(ops)


def build(folder):
    """Return the little-endian Plan bytes and the original ordered axes."""
    if not __debug__:
        raise RuntimeError("Enable schedule checks")
    body, x, y = mark.build(folder)
    words = iter(array("I", body))
    seeds = [next(words) for _ in range(82)]
    original = [next(words) for _ in range(2*SIDE)]
    assert original == x+y
    products = [(next(words), next(words)) for _ in range(sum(COUNTS))]
    terminals = [(next(words), next(words)) for _ in range(2*SIDE)]
    operands = list(words)
    assert len(operands) == sum(TRANSFORMS)
    left = pack_axis(products[:830], terminals[:SIDE], operands[:358], FIRST_PRODUCT, 0)
    right = pack_axis(products[830:], terminals[SIDE:], operands[358:], FIRST_PRODUCT+830, 358)
    levels, transforms, terms = [a+b for a, b in zip(left, right, strict=True)]
    stops = list(accumulate(map(len, levels)))
    payload = array("I", chain(seeds, stops, *levels, transforms, terms, x, y)).tobytes()
    verify(payload, x, y)
    digest = sha256(payload).hexdigest()
    assert digest == DIGEST
    print("Fourth-power plan bytes, SHA-256, stops", len(payload), digest, stops)
    return payload, x, y


def damage_checks(payload, x, y):
    """Challenge the symbolic replay without using the expected digest."""
    words = array("I", payload)
    right = 2459+SIDE
    changes = {
        "concurrent read": (88, (words[88] & ~MASK) | (words[89] >> 20)),
        "duplicate product": (89, words[88]),
        "stale left product": (88+830, (words[88+830] & ~MASK) | 160),
        "overwritten scale": (1760, (words[1760] & MASK) | 159 << 10),
        "duplicate transform": (1761, words[1760]),
        "wrong high word": (2459, words[2459] ^ (1 << 20)),
        "missing multiplier": (right, words[right] & ~MASK),
    }
    for name, (index, value) in changes.items():
        changed = words[:]
        changed[index] = value
        try:
            verify(changed.tobytes(), x, y)
        except AssertionError:
            continue
        raise AssertionError(f"Undetected damage: {name}")
    print("Rejected plan mutations", len(changes))


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        damage_checks(*build(Path(tmp)))
