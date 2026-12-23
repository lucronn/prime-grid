"""Symbolic replay of the deployed shift-four block with static fraction slots."""

from array import array
from collections import defaultdict
from hashlib import sha256

from gfn_group_seeds import schedule


THREADS = 416
AXIS = 6+1024+4800
P, HEAD, LINK = 3692, 3700, 5748
WORDS = LINK+2400
SCRATCH = 975
WBASE = (2724, 2640)
OWNER = 154


def fields(code):
    return [x for k in (0, 10, 20) if (x := (code >> k) & 1023)]


def encode(slots):
    assert all(0 < x < 1024 for x in slots) and len(slots) <= 3
    return sum(x << (10*i) for i, x in enumerate(slots))


def node(side, i):
    return i if side else i-255


def build(words, side):
    start = side*AXIS
    seeds, *ends = words[start:start+6]
    code = words[start+6:start+6+1024]
    outputs = words[start+1030:start+3430]
    rows = [fields(x) for x in outputs]
    cover = defaultdict(set)
    for i, row in enumerate(rows):
        for x in row:
            cover[x].add(i)

    def original(x):
        if side:
            return x
        return x-600 if x > 600 else x+255

    selected = []
    while cover:
        x = min(cover, key=lambda j: (-len(cover[j]), original(j)))
        selected.append(x)
        for i in tuple(cover[x]):
            for j in set(rows[i]):
                cover[j].remove(i)
                if not cover[j]:
                    del cover[j]
            rows[i].remove(x)
            rows[i].insert(0, x)

    # Keep all inputs and destinations of level five disjoint from the weights.
    keep = {x for row in rows for x in row[1:]}
    for i in range(ends[3], ends[4]):
        keep.update(fields(code[i]))
        keep.add(node(side, i))
    available = set(selected)-keep
    if not side:
        dropped = {x for x in available if x <= 600}
        assert len(dropped) == 84
        normal = sorted(set(range(1, 601))-dropped)+list(range(601, 992))
        slots = normal+sorted(dropped)
    else:
        early = set(range(1, 386))
        nodes = set(range(386, 975))
        move = sorted(early & available)[:32]
        assert len(move) == 32
        dropped = (nodes & available) | set(move)
        normal = sorted(early-set(move))+sorted(nodes-dropped)
        slots = normal+sorted(nodes & dropped)+move
    at = {x: i for i, x in enumerate(slots, 1)}
    assert len(at) == len(slots) == (974 if side else 991)
    assert 3*(len(normal)+1) <= WBASE[side]
    assert not dropped.intersection(node(side, i) for i in range(ends[2], ends[4]))
    assert len(selected) == (262 if side else 242)
    assert OWNER+len(selected) <= THREADS and WBASE[side]+4*len(selected) <= P
    order = sorted(dropped)+[x for x in selected if x not in dropped]
    rank = {x: i+1 for i, x in enumerate(order)}
    for i in range(seeds+1, ends[-1]):
        a, b = fields(code[i])
        words[start+6+i] = encode([at[a], at[b], at[node(side, i)]])
    for i, (x, *others) in enumerate(rows):
        words[start+1030+i] = encode([rank[x]]+[at[y] for y in others])
        assert sorted([x]+others) == sorted(fields(outputs[i]))
    sizes = [stop-first for first, stop in zip([seeds+1]+ends, ends)]
    assert max(sizes) <= THREADS and max(sizes[3:]) <= OWNER
    print("side, levels, normal, preload, designated, max triple",
          side, sizes, len(normal), len(dropped), len(order), max(at.values()))
    return at, order, len(dropped), rows


class Block:
    """No two instructions in one phase can rely on inter-lane ordering."""

    def __init__(self):
        self.state = [None]*WORDS
        self.reads = set()
        self.writes = set()
        self.barriers = 0

    def access(self, lane, start, size, label, write=False):
        assert 0 <= lane < THREADS and 0 <= start <= WORDS-size
        for i in range(size):
            address = start+i
            assert address not in self.writes, (lane, address, label)
            if write:
                assert address not in self.reads, (lane, address, label)
                self.writes.add(address)
                self.state[address] = label, i
            else:
                assert self.state[address] == (label, i), (lane, address, label)
                self.reads.add(address)

    def triple(self, lane, slot, label, write=False):
        self.access(lane, 3*slot, 3, label, write)

    def barrier(self):
        self.reads.clear()
        self.writes.clear()
        self.barriers += 1


def assemble(block, raw, words, side, plan):
    at, order, preload, rows = plan
    start = side*AXIS
    seeds, *ends = raw[start:start+6]
    first = seeds+1
    held = {}
    for level, stop in enumerate(ends, 1):
        block.barrier()
        for i in range(first, stop):
            lane = i-first
            a, b, target = fields(words[start+6+i])
            old_a, old_b = fields(raw[start+6+i])
            block.triple(lane, a, (side, old_a))
            block.triple(lane, b, (side, old_b))
            block.triple(lane, target, (side, node(side, i)), True)
        if level in (4, 5):
            for w, old in enumerate(order):
                lane = OWNER+w
                j = side*242+w
                source = (words[6+856+j//3] >> (10*(j % 3))) & 1023
                assert source == at[old]
                if level == 4 and w < preload:
                    block.triple(lane, source, (side, old))
                    held[lane] = old
                if level == 5:
                    if w < preload:
                        assert held.pop(lane) == old
                    else:
                        block.triple(lane, source, (side, old))
                    block.access(lane, P, 8, "quotient")
                    block.access(lane, WBASE[side]+4*w, 4, ("v", side, old), True)
        first = stop
    assert not held
    block.barrier()
    for i, (x, *other) in enumerate(rows):
        lane = i % THREADS
        w, *inputs = fields(words[start+1030+i])
        block.access(lane, WBASE[side]+4*(w-1), 4, ("v", side, x))
        for src, old in zip(inputs, other, strict=True):
            block.triple(lane, src, (side, old))
        if not side:
            block.access(lane, LINK+i, 1, ("link", i), True)
        else:
            # Any chain can visit any left record. Cover the whole domain.
            block.access(lane, LINK+i, 1, ("link", i))
    for i in range(2048):
        # Insertion uses atomicExch exclusively. Model each head as one
        # serialized chain of zero or more exchanges on its initialized word.
        block.access(i % THREADS, HEAD+i, 1, ("head", i))


def expand(block, raw, words, plans):
    left, right = plans[0][0], plans[1][0]
    groups = 2*AXIS
    for i in range(135):
        pos = groups+17*i
        assert raw[pos+1] == (3 if i < 84 else 2 if i == 84 else 1)
        for j in range(raw[pos+1]):
            k = pos+5+5*j
            words[k] = left.get(raw[k], 0)
            words[k+1] = right[raw[k+1]]
    block.barrier()
    for lane in range(168):
        group = lane//2
        pos = groups+17*group+5+(0 if lane % 2 else 10)
        block.triple(lane, 772+group, ("inverse", group))
        block.triple(lane, words[pos], (0, raw[pos]))
        block.triple(lane, SCRATCH+lane, ("scratch", lane), True)
    block.triple(168, 907, "half")
    block.triple(168, SCRATCH+168, "scale", True)
    block.barrier()
    for lane in range(304):
        if lane < 252:
            group, child = divmod(lane, 3)
            pos = groups+17*group+5
            other = pos+(0 if child == 1 else 5)
            index = 2*group+int(child == 2)
            block.triple(lane, SCRATCH+index, ("scratch", index))
            block.triple(lane, words[other], (0, raw[other]))
            dest = pos+5*child+1
        elif lane < 254:
            pos = groups+17*84+5
            other = pos+5*(253-lane)
            block.triple(lane, 772+84, ("inverse", 84))
            block.triple(lane, words[other], (0, raw[other]))
            dest = pos+5*(lane-252)+1
        else:
            group = 85+lane-254
            block.triple(lane, 772+group, ("inverse", group))
            dest = groups+17*group+6
        block.triple(lane, words[dest], (1, raw[dest]), True)
    words[-1] = right[raw[-1]]
    block.triple(304, 907, "half")
    block.triple(304, words[-1], (1, raw[-1]), True)
    block.barrier()
    for i in range(80):
        pos = groups+135*17+2*i
        words[pos], words[pos+1] = right[raw[pos]], right[raw[pos+1]]
        block.triple(i, words[pos], (1, raw[pos]))
        block.triple(i, SCRATCH+168, "scale")
        block.triple(i, words[pos+1], (1, raw[pos+1]), True)


def run():
    assert WORDS <= 8192 and not any(x % 4 for x in (*WBASE, P, HEAD, LINK))
    data, *_ = schedule()
    raw = array("I", data[:-2*283076])
    words = raw[:]
    plans = [build(words, side) for side in (0, 1)]
    sources = [at[x] for at, order, _, _ in plans for x in order]
    assert len(sources) == 3*(1024-856) and not any(raw[6+856:6+1024])
    for i in range(0, len(sources), 3):
        words[6+856+i//3] = encode(sources[i:i+3])
    block = Block()
    for i in range(2048):
        block.access(i % THREADS, HEAD+i, 1, ("head", i), True)
    for lane in range(255):
        block.triple(lane, 517+lane, (0, 601+lane), True)
    block.triple(255, 907, "half", True)
    for i in range(135):
        block.triple(256+i, 772+i, ("inverse", i), True)
    block.access(391, P, 8, "quotient", True)
    assemble(block, raw, words, 0, plans[0])
    expand(block, raw, words, plans)
    assemble(block, raw, words, 1, plans[1])
    assert block.barriers == 15 and all(block.state[HEAD:])
    print("bytes, slack, barriers, global plan bytes, digest", 4*WORDS, 4*(8192-WORDS),
          block.barriers, len(words)*4, sha256(words.tobytes()).hexdigest())
    return words


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable dataflow checks")
    run()
