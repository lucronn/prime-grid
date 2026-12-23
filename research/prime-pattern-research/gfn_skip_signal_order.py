"""Check both carry wait placements in gfn_skip_signal.cuh without a GPU."""

from collections import Counter


PIECES = range(22)
GROUPS = range(32)
LAST = 127


class Order:
    """Transitive closure of the required block, warp and flag dependencies."""

    def __init__(self, combined):
        self.combined = combined
        self.index = {}
        self.parents = []
        self.ancestors = []

    def add(self, key, parents=()):
        # Construction order witnesses acyclicity. It adds no dependencies.
        assert key not in self.index
        sources = tuple(self.index[parent] for parent in parents)
        past = 0
        for source in sources:
            past |= self.ancestors[source] | (1 << source)
        self.index[key] = len(self.parents)
        self.parents.append(sources)
        self.ancestors.append(past)

    def before(self, first, second):
        return bool((self.ancestors[self.index[second]] >> self.index[first]) & 1)

    def finish_carry(self, t):
        # The block barrier gathers stores. Combined mode also gathers the
        # next acquisition. The leader of the prior tile must arrive too.
        next_inputs = []
        if self.combined and t < LAST-1:
            next_inputs = [("inverse", t+1, p) for p in PIECES]
        for g in GROUPS:
            prior = [("publish", t-1, g)] if t else []
            self.add(("barrier", t, g), [("carry", t, g), *prior, *next_inputs])
            self.add(("publish", t, g), [("barrier", t, g)])

    def forward(self, t):
        ready = [("publish", t, g) for g in GROUPS]
        for p in PIECES:
            # The input barrier protects the preceding shared transpose.
            old = ("output", t-1, p) if t else ("held", LAST, p)
            self.add(("read", t, p), [old, *ready])
            self.add(("output", t, p), [("read", t, p)])

    def build(self):
        for p in PIECES:
            self.add(("held", LAST, p))
        for g in GROUPS:
            self.add(("boot", 0, g), [("held", LAST, p) for p in PIECES[1::2]])

        for t in range(LAST+1):
            if t < LAST:
                for p in PIECES:
                    prior = [("inverse", t-1, p)] if t else []
                    self.add(("load", t, p), prior)
                    # A matching read is acquired at the transpose. Early
                    # loads only touch the wide image. Narrow stores follow.
                    reuse = [("read", t-3, p)] if t >= 3 else []
                    self.add(("inverse", t, p), [("load", t, p), *reuse])
            if t:
                self.finish_carry(t-1)

            inputs = [("inverse", t, p) for p in PIECES] if t < LAST else []
            for g in GROUPS:
                if t == 0:
                    # Warp zero completes bootstrap while warp one polls I0.
                    start = [("boot", 0, g), *inputs]
                elif self.combined or t == LAST:
                    # Other warps may advance before lane zero publishes.
                    start = [("barrier", t-1, g)]
                else:
                    # A separate pre-read barrier also includes lane zero.
                    start = [("publish", t-1, g), *inputs]
                self.add(("carry", t, g), start)
            if t:
                self.forward(t-1)

        self.finish_carry(LAST)
        self.forward(LAST)
        assert len(self.index) == 23562


def access_checks(order):
    """Trace physical overwrite, read and wraparound hazards."""
    counts = Counter()

    def require(label, first, second):
        assert order.before(first, second), (label, first, second)
        counts[label] += 1

    previous = {}
    for t in range(LAST+1):
        slot = ((t*0xaad60000) & 0xffffffff) >> 30
        assert slot == (3 if t == LAST else (-t) % 3)
        for p in PIECES:
            writer = ("held" if t == LAST else "inverse", t, p)
            if t < LAST:
                require("wide", ("load", t, p), ("output", t, p))
            if slot in previous:
                require("reuse", ("read", previous[slot], p), writer)
            for g in GROUPS:
                require("input", writer, ("carry", t, g))
                require("output", ("carry", t, g), ("read", t, p))
        previous[slot] = t
    assert previous == {0: 126, 1: 125, 2: 124, 3: 127}
    for g in GROUPS:
        for owner in GROUPS:
            require("boot before last overwrite", ("boot", 0, g), ("carry", LAST, owner))
    assert counts.total() == 186770
    return counts


def concurrency_checks(order):
    """Check which waits impose order and which phases may overlap."""
    def independent(first, second):
        assert not order.before(first, second) and not order.before(second, first)

    delayed = 0
    for g in GROUPS:
        for p in PIECES:
            independent(("boot", 0, g), ("inverse", 0, p))
            independent(("read", 124, p), ("carry", LAST, g))
            if p % 2:
                assert order.before(("held", LAST, p), ("boot", 0, g))
            else:
                independent(("held", LAST, p), ("boot", 0, g))
            for t in range(LAST-1):
                # In combined mode I(t+1) delays release of C(t).
                source, release = ("inverse", t+1, p), ("publish", t, g)
                waits = order.before(source, release)
                assert waits == order.combined
                assert not order.before(release, source)
                delayed += waits
        for t in range(LAST):
            leader, other = ("publish", t, g), ("carry", t+1, g)
            if order.combined or t == LAST-1:
                independent(leader, other)
            else:
                assert order.before(leader, other)
    for p in PIECES:
        assert order.before(("held", LAST, p), ("output", LAST, p))
        for t in range(3, LAST):
            independent(("read", t-3, p), ("load", t, p))
            independent(("output", t-3, p), ("inverse", t, p))
    return delayed


def negative_controls(order):
    """Weaken one edge and prove an adverse interleaving is then possible."""
    rejected = []

    def weaken(label, source, target, *, replacement=(), victim=None):
        # Walk the altered graph backwards from the actual memory access.
        # Each replacement is earlier in the same topological order.
        end = victim or target
        assert order.before(source, end)
        start, changed = order.index[source], order.index[target]
        edited = list(order.parents[changed])
        edited.remove(start)
        edited.extend(order.index[key] for key in replacement)
        assert all(parent < changed for parent in edited)
        todo = [order.index[end]]
        seen = set()
        while todo:
            event = todo.pop()
            assert event != start, label
            if event in seen or event < start:
                continue
            seen.add(event)
            todo.extend(edited if event == changed else order.parents[event])
        rejected.append(label)

    weaken("wrong boot half", ("held", LAST, 1), ("boot", 0, 0),
           replacement=[("held", LAST, 0)])
    weaken("lost row wrap", ("boot", 0, 0), ("carry", 0, 0),
           victim=("carry", LAST, 31))
    weaken("missing warp-one acquire", ("inverse", 0, 4), ("carry", 0, 0))
    target = ("barrier", 7, 4) if order.combined else ("carry", 8, 4)
    weaken("early inverse release", ("inverse", 8, 6), target,
           replacement=[("load", 8, 6)], victim=("carry", 8, 4))
    # Moving F0's release before its global reads still preserves its inputs.
    ready = [("publish", 0, g) for g in GROUPS]
    weaken("early forward release", ("read", 0, 0), ("inverse", 3, 0),
           replacement=[("held", LAST, 0), *ready])
    weaken("stale last reuse", ("read", 123, 21), ("inverse", 126, 21),
           replacement=[("read", 122, 21)])
    weaken("early carry release", ("carry", LAST, 31), ("barrier", LAST, 31),
           victim=("read", LAST, 21))
    weaken("missing last row", ("publish", LAST, 31), ("read", LAST, 21),
           replacement=[("publish", LAST-1, 31)])
    # Making I3 wait for F2 instead of F0 closes a cycle only when C2
    # waits for I3 before publishing. Waiting for F3 always closes a cycle.
    cycle = order.before(("inverse", 3, 0), ("read", 2, 0))
    assert cycle == order.combined
    assert order.before(("inverse", 3, 0), ("read", 3, 0))
    print("Cycle if inverse 3 waits for forward 2", cycle)
    return rejected


def check(combined):
    order = Order(combined)
    order.build()
    print("Combined" if combined else "Separate", "events", len(order.index))
    counts = access_checks(order)
    print("Ordered accesses", counts.total(), dict(counts))
    print("Next inverse before current carry publication", concurrency_checks(order))
    print("Rejected", negative_controls(order))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable order checks")
    check(False)
    check(True)
