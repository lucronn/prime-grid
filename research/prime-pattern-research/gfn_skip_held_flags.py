"""Check the proposed ring handoffs for every interleaving of complete block phases."""

from argparse import ArgumentParser
from collections import Counter


PIECES = range(22)  # one field and one half of a 32-column tile
GROUPS = range(32)  # sixteen consecutive rows
TILES = 128
LAST = TILES-1


class Schedule:
    """Build the weakest ordering allowed by monotonically increasing flags."""

    def __init__(self, *, flat=False):
        self.flat = flat
        self.node = {}
        self.parents = []
        self.wait_start = []
        self.past = []
        self.epoch = []
        self.previous = {}
        self.published = {}
        self.generation = Counter()
        self.incoming = Counter()
        self.sectors = 0

    def add(self, epoch, block, key, *, wait=(), publish=None):
        number = len(self.past)
        assert key not in self.node
        self.node[key] = number
        parents = [self.previous[block]] if block in self.previous else []
        self.wait_start.append(len(parents))
        self.previous[block] = number
        for role, writers, threshold in wait:
            self.sectors += len({i//8 for i in writers})
            for writer in writers:
                source = self.published[role, writer, threshold]
                assert self.epoch[source] < epoch
                self.incoming[epoch] += 1
                parents.append(source)
        # The old epoch order is a topological witness. It adds no edges
        # between independent operations. An integer stores each ancestor set.
        seen = 0
        for source in parents:
            assert source < number
            seen |= self.past[source] | (1 << source)
        self.past.append(seen)
        self.parents.append(parents)
        self.epoch.append(epoch)
        if publish:
            role, writer, generation = publish
            self.generation[role, writer] += 1
            assert generation == self.generation[role, writer]
            self.published[publish] = number

    def before(self, first, second):
        return bool((self.past[second] >> first) & 1)

    def build(self):
        # In the compact layout the last tile has its own slot. It only
        # supplies columns 30 and 31 at startup, then waits until carry 127.
        boot_pieces = PIECES[1::2] if self.flat else PIECES
        for epoch in range(TILES+2):
            if epoch == 0:
                for p in PIECES:
                    self.add(epoch, 22+p, ("load", LAST, p))
                    self.add(epoch, 22+p, ("inverse", LAST, p), publish=("F", p, 1))
            if epoch < LAST:
                t = epoch
                for p in PIECES:
                    reuse = [("F", (p,), t-1)] if t >= 3 else []
                    self.add(epoch, p, ("load", t, p), wait=reuse)
                    self.add(epoch, p, ("inverse", t, p), publish=("I", p, t+1))
            if 1 <= epoch <= TILES:
                t = epoch-1
                for g in GROUPS:
                    if t == 0:
                        self.add(epoch, 44+g, ("boot", 0, g), wait=[("F", boot_pieces, 1)])
                    ready = [("I", PIECES, t+1)]
                    if t == LAST:
                        ready = [] if self.flat else [("F", PIECES, 126)]
                    self.add(epoch, 44+g, ("carry", t, g), wait=ready, publish=("C", g, t+1))
            if epoch >= 2:
                t = epoch-2
                for p in PIECES:
                    # Only inverses up through tile 126 reuse a flat slot.
                    release = None if self.flat and t+3 >= LAST else ("F", p, t+2)
                    self.add(epoch, 22+p, ("read", t, p), wait=[("C", GROUPS, t+1)], publish=release)
                    self.add(epoch, 22+p, ("output", t, p))
        assert set(self.previous) == set(range(76))
        assert set(self.incoming) == set(range(1, 130))
        assert len(self.node) == 15392
        totals = len(self.published), self.sectors, sum(self.incoming.values())
        assert totals == ((9640, 26280, 182600) if self.flat else (9728, 26376, 183656))
        # With an exact-equality wait a consumer could permanently miss
        # a generation if the producer can issue its next store first.
        bypass = 0
        for (role, writer, generation), source in self.published.items():
            previous = self.published.get((role, writer, generation-1))
            if previous is not None:
                assert self.before(previous, source)
        following = {source: self.published.get((role, writer, generation+1))
                     for (role, writer, generation), source in self.published.items()}
        for consumer, parents in enumerate(self.parents):
            for producer in parents[self.wait_start[consumer]:]:
                later = following.get(producer)
                if later is not None and not self.before(consumer, later):
                    bypass += 1
        assert bypass == (180818 if self.flat else 181544), bypass
        assert not self.before(self.node["carry", 0, 0], self.node["inverse", 1, 0])
        return bypass


def check_lanes():
    """Match each carry lane to one input/output word per field and one parity byte."""
    # One 32-column slice covers every slot and every tile by translation.
    # lift_at and emit_at use the same (plane, local) for all regular tiles.
    plane = 512*32
    written = bytearray(11*plane)
    for g in GROUPS:
        for lane in range(512):
            row = 16*g+lane//32
            col = lane%32
            local = row*32+col
            assert local == 512*g+lane
            for field in range(11):
                address = field*plane+local
                plane_id, offset = divmod(address, plane)
                assert 2*plane_id+(offset%32)//16 == 2*field+col//16
                assert offset//512 == g
                written[address] += 1
    assert all(n == 1 for n in written)
    # The immutable parity input is disjoint from next[row*4096+t*32+col].
    assert 32*TILES == 4096
    assert [32*t+c for t in range(TILES) for c in range(32)] == list(range(4096))


def check_ports(graph):
    """Order conflicting accesses independently of the wait formulas."""
    node = graph.node
    counts = Counter()
    boundaries = set()
    check_lanes()
    if graph.flat:
        from gfn_skip_rotor import FOUR

        slots = [(t*FOUR & 0xffffffff) >> 30 for t in range(TILES)]
        assert slots == [(-t) % 3 for t in range(LAST)]+[3]
        final_tiles = (126, 125, 124, 127)
    else:
        slots = [t % 3 for t in range(TILES)]
        final_tiles = (126, 127, 125)

    def require(space, conflict, a, b):
        assert graph.before(a, b), (space, conflict, a, b)
        counts[space, conflict] += 1
        if graph.epoch[a]+1 == graph.epoch[b]:
            boundaries.add(graph.epoch[b])

    # A common cell contains 16 rows x 16 columns of one field. The
    # independent reference order alternates writes and reads per address.
    # Every carry lane reads the same cell position it subsequently writes.
    # That lane-local WAR is not an all-thread barrier.
    for p in PIECES:
        for g in GROUPS:
            prior = [None]*len(final_tiles)
            for t in range(TILES):
                load = node["load", t, p]
                inverse = node["inverse", t, p]
                carry = node["carry", t, g]
                read = node["read", t, p]
                output = node["output", t, p]
                if t < LAST or graph.flat:
                    require("wide", "WAR", load, output)
                    require("scratch", "RAW", inverse, carry)
                    require("scratch", "WAW", inverse, carry)
                    counts["scratch", "lane WAR"] += 1
                    overwrite = inverse
                else:
                    require("wide", "WAR", load, inverse)
                    require("wide", "RAW", inverse, carry)
                    require("wide", "WAR", carry, output)
                    require("wide", "WAW", inverse, output)
                    overwrite = carry
                slot = slots[t]
                if prior[slot] is not None:
                    last_write, last_read = prior[slot]
                    require("scratch", "WAW", last_write, overwrite)
                    require("scratch", "WAR", last_read, overwrite)
                require("scratch", "RAW", carry, read)
                prior[slot] = (carry, read)
            for slot, final in enumerate(final_tiles):
                assert prior[slot] == (node["carry", final, g], node["read", final, p])

    # Does a release at the transpose actually allow independent progress?
    def unordered(a, b):
        assert not graph.before(a, b) and not graph.before(b, a)

    if graph.flat:
        # First reuse forces every held half and every bootstrap reader
        # to finish by carry 3, well before any write to the last slot.
        for g in GROUPS:
            first_reuse = node["carry", 3, g]
            assert all(graph.before(node["inverse", LAST, p], first_reuse) for p in PIECES)
            assert all(graph.before(node["boot", 0, other], first_reuse) for other in GROUPS)

    for p in PIECES:
        for t in range(124):
            unordered(node["output", t, p], node["inverse", t+3, p])
        for g in GROUPS:
            unordered(node["output", 124, p], node["carry", LAST, g])
            if graph.flat:
                # A fallback to periodic storage would allow a live overwrite.
                unordered(node["read", 124, p], node["carry", LAST, g])

    # Each boot warp uses only columns 30,31. Its first predecessor
    # belongs to the previous group, including row zero wrapping to 511.
    positions = set()
    for g in GROUPS:
        boot = node["boot", 0, g]
        for lane in range(32):
            index = ((16*g+lane//2)*4096-2+lane%2) % (512*4096)
            row, col = divmod(index, 4096)
            assert col//32 == LAST and row//16 == (g-int(lane < 2)) % 32
            for field in range(11):
                piece = 2*field+(col%32)//16
                require("bootstrap", "RAW", node["inverse", LAST, piece], boot)
                overwrite = node["carry", LAST, row//16] if graph.flat else node["output", LAST, piece]
                require("bootstrap", "WAR", boot, overwrite)
                positions.add((field, index))
        previous = boot
        for t in range(TILES):
            carry = node["carry", t, g]
            require("row edge", "RAW", previous, carry)
            previous = carry
    assert len(positions) == 11264
    assert boundaries == set(range(1, 130))
    return counts


def faults(graph):
    """Remove or weaken one real synchronization edge and check the lost order."""
    ids = graph.node
    failures = []

    def delay(label, producer, consumer, replacement=None, *, early=False):
        source, target = ids[producer], ids[consumer]
        parents = graph.parents[target].copy()
        parents.remove(source)
        if replacement is not None:
            parents.append(ids[replacement])
        if early:
            # Release after the producer's own waits but before its accesses.
            parents.extend(graph.parents[source])
        # No other predecessor can force this writer to finish first.
        # A topological order can now run the consumer before the producer.
        assert graph.before(source, target)
        assert all(p != source and not graph.before(source, p) for p in parents)
        if consumer[0] == "load":
            # The overwrite immediately follows this wait and wide load.
            _, tile, piece = consumer
            assert graph.parents[ids["inverse", tile, piece]] == [target]
        failures.append(label)

    delay("missing inverse half", ("inverse", 0, 21), ("carry", 0, 0))
    delay("late held bootstrap", ("inverse", LAST, 1), ("boot", 0, 0))
    delay("missing last carry row", ("carry", LAST, 31), ("read", LAST, 21))
    delay("early inverse release", ("inverse", 8, 6), ("carry", 8, 4), early=True)
    delay("stale carry generation", ("carry", 12, 7), ("read", 12, 6), ("carry", 11, 7))
    assert graph.generation["I", 0] == 127  # A prior launch passes a >= 1 wait.
    delay("uncleared flag", ("inverse", 0, 0), ("carry", 0, 31))
    delay("early forward release", ("read", 0, 0), ("load", 3, 0), early=True)
    delay("wrong forward half", ("read", 11, 4), ("load", 14, 4), ("read", 11, 5))
    if graph.flat:
        delay("last regular reuse", ("read", 123, 21), ("load", 126, 21), ("read", 122, 21))
    else:
        delay("last slot reuse", ("read", 124, 21), ("carry", LAST, 0), ("read", 123, 21))
    # Requiring F(t) before I(t) would close a directed cycle.
    assert graph.before(ids["load", 3, 0], ids["read", 3, 0])
    failures.append("future generation cycle")
    return failures


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable schedule checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--flat", action="store_true", help="use a fourth slot and omit redundant handoffs")
    graph = Schedule(flat=cli.parse_args().flat)
    bypass = graph.build()
    print("Events, publications, waits, polling sectors, boundaries",
          len(graph.node), len(graph.published), sum(graph.incoming.values()), graph.sectors,
          len(graph.incoming))
    print("Next generation can precede consumer", bypass)
    print("Ordered dependencies", dict(check_ports(graph)))
    print("Rejected", faults(graph))
