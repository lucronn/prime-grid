"""Verify alternating column owners, transpose reuse and flag progress."""

from graphlib import CycleError, TopologicalSorter

from gfn_skip_signal_order import GROUPS, LAST, PIECES, Order, access_checks


def slot(stride, lane, digit):
    raw = (16*(lane//stride)+digit)*stride+lane%stride
    return raw ^ (raw >> 4)


def owners(stride, mask, lane_xor=0):
    """Replay all physical shared addresses, preserving the issuing thread."""
    owner = [-1]*8192
    for lane in range(512):
        logical = lane ^ lane_xor
        base = slot(stride, logical, mask(32+lane//16)) ^ ((logical >> 4) & 16)
        for digit in range(16):
            address = base ^ slot(stride, 0, digit)
            assert owner[address] == -1
            owner[address] = lane
    assert -1 not in owner
    return owner


def shared():
    def forward(second):
        j = second-32
        return 4*((j & 3) ^ ((j >> 3) & 2))

    def inverse(second):
        return (second & 1)*8

    reads = owners(16, forward)
    assert reads == owners(16, inverse)
    for stride, swapped in ((256, 0), (16, 1)):
        writes = owners(stride, inverse, swapped)
        wrong = sum(r != w for r, w in zip(reads, writes, strict=True))
        assert wrong > 0
        print("Wrong stride or lane", stride, swapped, "ownership conflicts", wrong)


def bank_inputs(t):
    return [("ready", 32*(t & 1)+p, (t+3)//2) for p in PIECES]


def dependencies(early, combined):
    """Enumerate the two column loops and carry loop independently of epoch order."""
    edges = {}
    for bank in (0, 1):
        for i in range(65):
            t = 2*i-bank
            waits = [("publish", t-1, g) for g in GROUPS] if i else []
            for p in PIECES:
                if i < 64:
                    tile = LAST if t < 0 else t
                    load = ("load", tile, p)
                    store = ("held" if t < 0 else "inverse", tile, p)
                    post = ("post", tile, p)
                    flag = ("ready", 32*bank+p, i+1)
                    # First transition is I to I. Later transitions permit
                    # next wide loads while other lanes finish F outputs.
                    if i == 0:
                        edges[load] = []
                        edges[store] = [load]
                    elif i == 1:
                        edges[load] = [("post", LAST if bank else 0, p)]
                        edges[store] = [load, ("ready", 32*bank+p, 1)]
                    else:
                        edges[load] = [("read", t-3, p)]
                        # The next inverse transpose includes every prior
                        # shared reader. Before it, ownership is lane-local.
                        edges[store] = [load, ("output", t-3, p)]
                    edges[post] = [store, *waits] if bank in early else [store]
                    edges[flag] = [post]
                if not i:
                    continue
                start = ("start", t-1, p)
                read = ("read", t-1, p)
                if i == 64:
                    # Final F to F transition needs its own barrier.
                    edges[start] = [("output", t-3, p), *waits]
                    edges[read] = [start]
                elif bank in early:
                    edges[start] = [post]
                    edges[read] = [start, flag]  # leader joins F transpose
                else:
                    edges[start] = [flag, *waits]
                    edges[read] = [start]
                edges["output", t-1, p] = [read]

    for g in GROUPS:
        edges["boot", 0, g] = [("ready", 32+p, 1) for p in PIECES[1::2]]
    for t in range(LAST+1):
        current = bank_inputs(t) if t < LAST else []
        following = bank_inputs(t+1) if combined and t < LAST-1 else []
        for g in GROUPS:
            prior = [("publish", t-1, g)] if t else []
            if not t:
                inputs = [("boot", 0, g), *current]
            elif combined or t == LAST:
                inputs = [("barrier", t-1, g)]
            else:
                inputs = [*prior, *current]
            edges["carry", t, g] = inputs
            edges["barrier", t, g] = [("carry", t, g), *prior, *following]
            edges["publish", t, g] = [("barrier", t, g)]
    assert len(edges) == 32032
    assert all(key in edges for parents in edges.values() for key in parents)
    return edges


def progress(edges, early, combined):
    """Run every enabled phase to exhaustion, including on a cyclic graph."""
    sorter = TopologicalSorter(edges)
    try:
        sorter.prepare()
    except CycleError:
        assert early and combined
    path = []
    while sorter.is_active():
        enabled = sorter.get_ready()
        assert enabled
        path.extend(enabled)
        sorter.done(*enabled)
    if len(path) == len(edges):
        assert not (early and combined)
        return path

    # Trace each short cycle, independently of which one the sorter found.
    assert early and combined
    stopped = set(edges).difference(path)
    cycles = 0
    for t in range(1, LAST):
        if (t & 1) not in early:
            continue
        for p, ready in enumerate(bank_inputs(t)):
            post = ("post", t, p)
            assert post in edges[ready] and post in stopped
            for g in GROUPS:
                barrier = ("barrier", t-1, g)
                publish = ("publish", t-1, g)
                assert publish in edges[post] and barrier in edges[publish]
                assert ready in edges[barrier]
                cycles += 1
    assert cycles == 63*len(early)*22*32
    first = min(t for op, t, g in stopped if op == "publish")
    assert first == (0 if 1 in early else 1)
    print("Blocked at carry publication", first, "short cycles", cycles)
    return []


def boundaries(order):
    """Verify bootstrap, same-owner reuse, drain and monotonically increasing flags."""
    before = order.before
    for p in PIECES:
        for bank in (0, 1):
            for i in range(1, 64):
                assert before(("ready", 32*bank+p, i), ("ready", 32*bank+p, i+1))
            assert before(("post", LAST if bank else 0, p), ("load", 2-bank, p))
            assert before(("output", 125-bank, p), ("start", 127-bank, p))
        for t in range(3, LAST):
            assert before(("read", t-3, p), ("load", t, p))
            assert not before(("output", t-3, p), ("load", t, p))
            assert not before(("load", t, p), ("output", t-3, p))
        for g in GROUPS:
            boot = ("boot", 0, g)
            assert before(("held", LAST, p), boot) == bool(p & 1)
            assert before(("held", LAST, p), ("carry", 3, g))
            assert not before(("read", 124, p), ("carry", LAST, g))
            assert not before(("carry", LAST, g), ("read", 124, p))
    for g in GROUPS:
        for owner in GROUPS:
            assert before(("boot", 0, g), ("carry", 3, owner))
        for t in range(LAST):
            assert before(("publish", t, g), ("publish", t+1, g))
        # A delayed F0 poll can see generation two before observing one.
        assert not before(("start", 0, 0), ("publish", 1, g))


def faults(order, combined):
    """Remove one critical edge and verify that the remaining paths cannot replace it."""
    def drop(first, second, replacement=None):
        source, target = order.index[first], order.index[second]
        parents = list(order.parents[target])
        parents.remove(source)
        if replacement:
            parents.append(order.index[replacement])
        assert all(p != source and not (order.ancestors[p] >> source) & 1 for p in parents)

    drop(("ready", 33, 1), ("boot", 0, 0), ("ready", 32, 1))
    drop(("ready", 0, 1), ("carry", 0, 0), ("ready", 32, 1))
    target = ("barrier", 0, 0) if combined else ("carry", 1, 0)
    drop(("ready", 33, 2), target, ("ready", 33, 1))
    drop(("post", LAST, 0), ("load", 1, 0))
    drop(("output", 124, 0), ("start", 126, 0))
    drop(("publish", LAST, 31), ("start", LAST, 21), ("publish", LAST-1, 31))


def check(early, combined):
    print("Early banks", early, "combined carry", combined)
    edges = dependencies(early, combined)
    path = progress(edges, early, combined)
    if not path:
        return
    order = Order(combined)
    for node in path:
        order.add(node, edges[node])
    counts = access_checks(order)
    boundaries(order)
    faults(order, combined)
    print("Events", len(path), "accesses", counts.total(), "boundary and fault checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable order checks")
    shared()
    for combined in (False, True):
        for early in ((), (0,), (1,), (0, 1)):
            check(early, combined)
