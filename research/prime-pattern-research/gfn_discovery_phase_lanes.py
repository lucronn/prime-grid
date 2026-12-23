"""Warp product counts for two length-512 phase schedules on the d=484 grid."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import sys

from gfn_discovery_phase_folds import LIMIT, Q, alternating, biased, natural
from structure import progression_primes


LAYOUT = "e61f3b521411df75e14fecbd48c610b9088ba759b0b28a8dc3e4eceda6ffa4d7"


def weights(phases, modulus):
    """Per natural butterfly, mark nonunit A and B factors modulo signs."""
    tags = [0]*512
    for layer in range(9):
        stride = 256 >> layer
        result = []
        for pair in range(256):
            group, t = divmod(pair, stride)
            i = 2*stride*group+t
            z = phases[256*layer+pair] if stride > 1 else 0
            origin = (t-z) % 1024
            assert origin < 512
            moved = (t-origin+(z-t+origin)//1024*(modulus//256)) % modulus
            h = int(f"{group:0{layer}b}"[::-1], 2)
            exponent = stride+h*(modulus >> layer)
            a = moved != tags[i]
            b = (moved+exponent) % modulus != tags[i+stride]
            result.append(int(a)+2*int(b))
            tags[i] = tags[i+stride] = moved
        yield result
    assert not any(tags)


def mapping(row, inverse, *, preexchange=True):
    """Logical coefficient pairs at each unrolled register site, by warp."""
    column = row is None
    copies = 16 if column else 8
    runs = [(512, 1), (256, 4), (16, 4)] if column else [(256, 4), (16, 4), (1, 1)]
    layer = 0
    for pitch, depths in runs:
        for depth in range(depths):
            stride = 256 >> layer
            dist = 8 >> depth
            assert dist*pitch == stride*copies
            lanes = []
            sites = []
            for lane in range(32*copies):
                logical = lane
                if column and pitch >= 256:
                    logical = (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4)
                if not column and pitch == 256:
                    logical = (lane & 215) | ((lane & 8) << 2) | ((lane & 32) >> 2)
                block, tail = divmod(logical, pitch)
                # Only the low bits of an entry swap survive as pair offsets.
                # Inverse exit swaps and the single terminal swap affect arms alone.
                start = row if not column and pitch == 256 else block
                mask = 0 if inverse or pitch == 1 or not preexchange else (4*start) % dist
                pairs = []
                for site in range(8):
                    group, offset = divmod(site, dist)
                    register = 2*dist*group+(offset ^ mask)
                    index, copy = divmod((16*block+register)*pitch+tail, copies)
                    assert not index & stride
                    pair = index//(2*stride)*stride+index%stride
                    pairs.append(pair)
                    sites.append(pair*copies+copy)
                lanes.append(tuple(pairs))
            assert sorted(sites) == list(range(256*copies))
            yield depth == depths-1, [lanes[i:i+32] for i in range(0, len(lanes), 32)]
            layer += 1
    assert layer == 9


def count(cost, warps):
    """Allow increasing freedom to reorder products, always keeping lane ownership."""
    fixed = exchanged = packed = run_packed = 0
    cumulative = Counter()
    for layer, (last, groups) in zip(cost, warps, strict=True):
        for warp, group in enumerate(groups):
            masks = [[layer[i] for i in lane] for lane in group]
            products = [sum((m != 0)+(m == 3) for m in lane) for lane in masks]
            packed += max(products)
            for lane, n in enumerate(products):
                cumulative[warp, lane] += n
            if last:
                run_packed += max(cumulative[warp, lane] for lane in range(32))
            for site in zip(*masks):
                fixed += any(m & 1 for m in site)+any(m & 2 for m in site)
                exchanged += any(site)+(3 in site)
        if last:
            cumulative.clear()
    assert fixed >= exchanged >= packed >= run_packed and not cumulative
    return fixed, exchanged, packed, run_packed


def measure(name, phases, expected):
    total = [0]*4
    physical = [(i >> 1) ^ (511 if i & 1 else 0) for i in range(512)]
    middle = [512+(p % 32)*16+p//32 for p in physical]
    assert sorted(middle) == list(range(512, 1024))
    residues = Counter(row % 4 for row in middle)
    for modulus, rows in ((512, {None: 256}), (262144, residues)):
        cost = list(weights(phases, modulus))
        assert sum((m != 0)+(m == 3) for layer in cost for m in layer) == expected
        for inverse in (False, True):
            counts = {count(cost, mapping(row, inverse)) for row in rows}
            assert len(counts) == 1
            per_block = counts.pop()
            print(name, modulus, "inverse" if inverse else "forward", per_block)
            for i, value in enumerate(per_block):
                total[i] += value*sum(rows.values())*11
    print(name, "full square", *total)
    return tuple(total)


def fold_offsets(tree):
    """Read the natural fold tree by low input offset, outside in."""
    levels = []
    nodes = [tree]
    while nodes[0] is not None:
        levels.append([node[0] for node in nodes])
        nodes = [node[side] for side in (1, 2) for node in nodes]
    assert len(levels) == 9 and not any(nodes)
    return levels[::-1]


def fold_bound(q, start, offsets):
    # Every group makes the same choices for each offset. The natural
    # left arm is plain and both outputs acquire the same radius.
    words = [start]*512
    for layer in offsets:
        s = len(layer)
        assert len(words) == 2*s
        words = [biased(q, words[i], words[i+s], fold) for i, fold in enumerate(layer)]
        assert max(words) < LIMIT
    return words[0]


def folds():
    h, low = alternating(Q)[-2:]
    staggered = (fold_offsets(natural(Q, h)[2]), fold_offsets(natural(h, low)[2]))
    # A witness with paired subtrees identical at distances 4, 16, 64
    # in the column and 1, 2, 4, 8 in the middle.
    uniform = (
        [[0]*256, [1]*128, [0]*64, [1]*32,
         [int(i in (2, 6)) for i in range(16)], [int(i not in (2, 6)) for i in range(8)],
         [0, 1, 1, 0], [1, 0], [0]],
        [[1]*256, [0]*32+[1]*64+[0]*32, [1]*32+[0]*32, [0]*32,
         [1]*16, [0]*8, [1]*4, [0]*2, [1]])
    fields = [q for q in progression_primes(1 << 19, Q) if q >= 810_024_961]
    assert len(fields) == 64 and fields[-1] == Q
    for name, (column, middle) in (("staggered", staggered), ("uniform", uniform)):
        for q in fields:
            mid = fold_bound(q, q, column)
            final = fold_bound(q, mid, middle)
            assert final <= alternating(q)[-1]
        assert mid <= h and final <= low
        print(name, "natural fold bounds at Q", mid, final, "fields checked", len(fields))
        for offsets, rows, copies in ((column, [None], 16), (middle, range(4), 8)):
            cost = [layer*(1 << d) for d, layer in enumerate(offsets)]
            scalar = sum(map(sum, cost))
            counts = {count(cost, mapping(row, False)) for row in rows}
            assert len(counts) == 1
            slots = counts.pop()
            if name == "uniform":
                assert 32*slots[0] == scalar*copies
            print(name, "scalar folds", scalar, "slots", slots)


def main(layout, *schedules):
    if layout == "--generated":
        from gfn_discovery_parity_kernel import sources
        header = sources()["gfn_pair_transform.cuh"].encode()
    else:
        header = Path(layout).read_bytes()
    assert sha256(header).hexdigest() == LAYOUT
    print("Root product slots, fixed logical arms / exchange / pack layer / pack entire run")
    assert measure("natural", [0]*2048, 2304) == (12976128,)*4
    for schedule in schedules:
        header, *lines = Path(schedule).read_text().splitlines()[-9:]
        assert header.startswith("levels 9 ")
        phases = [int(v) for line in lines for v in line.split()]
        assert len(phases) == 2048
        measure(Path(schedule).name, phases, int(header.split()[7]))
    folds()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable layout and schedule checks")
    main(*sys.argv[1:])
