"""Stress delayed block handoffs in the four-slot ring using live scratch tags."""

from random import Random


INVERSE = range(22)
FORWARD = range(22, 44)
CARRY = range(44, 76)
LAST = 127
SLOTS = [(t*0xaad60000 & 0xffffffff) >> 30 for t in range(LAST+1)]
LAST_USE = {slot: tile for tile, slot in enumerate(SLOTS)}


def streams(block):
    """Yield operations, tiles, polled blocks, threshold and release generation."""
    if block in INVERSE:
        previous = {}
        for tile in range(LAST):
            old = previous.get(SLOTS[tile])
            if old is None:
                yield "inverse", tile, (), 0, tile+1
            else:
                yield "inverse", tile, (22+block,), old+2, tile+1
            previous[SLOTS[tile]] = tile
    elif block in FORWARD:
        yield "held", LAST, (), 0, 1
        for tile in range(LAST+1):
            reused = LAST_USE[SLOTS[tile]] > tile
            yield "read", tile, CARRY, tile+1, tile+2 if reused else 0
            yield "output", tile, (), 0, 0
    else:
        yield "boot", LAST, FORWARD[1::2], 1, 0
        for tile in range(LAST):
            yield "carry", tile, INVERSE, tile+1, tile+1
        yield "carry", LAST, (), 0, LAST+1


class Conflict(Exception):
    """A concrete access encountered an unexpected scratch generation."""


class Launch:
    def __init__(self, *, equality=(), delayed=None, early=False, omit_join=False):
        self.equality = equality
        self.delayed = delayed
        self.early = early
        self.omit_join = omit_join
        self.flags = [0]*76
        self.blocked = {}
        self.workers = {b: self.worker(b) for b in range(76)}
        self.scratch = [[[0]*32 for _ in INVERSE] for _ in range(4)]
        self.wide = [bytearray(LAST+1) for _ in INVERSE]
        self.edge = [-1]*32
        self.waits = self.releases = self.overshot = 0
        self.last_carry_in_read = False

    def acquire(self, block, writers, threshold):
        """A vote succeeds if all required flags pass in the same poll."""
        while True:
            later = 0
            for writer in writers:
                seen = self.flags[writer]
                if seen < threshold or (seen > threshold and writer in self.equality):
                    self.blocked[block] = writer, threshold
                    if self.omit_join and block == 75 and writer == 21 and threshold == 1:
                        # A non-polling carry warp ran before the acquire barrier.
                        self.access("carry", 0, 21, 31)
                    yield False
                    break
                later += seen > threshold
            else:
                self.blocked.pop(block, None)
                self.waits += len(writers)
                self.overshot += later
                return

    def publish(self, block, value):
        assert self.flags[block]+1 == value
        self.flags[block] = value
        self.releases += 1

    def access(self, kind, tile, piece, group):
        # Each cell stands for 16 rows of one half-field. Positive tags
        # mark raw inverses, negative tags mark carried data, zero is free.
        row = self.scratch[SLOTS[tile]][piece]
        if kind in ("held", "inverse"):
            expected, new = 0, tile+1
        elif kind == "read":
            expected, new = -(tile+1), 0
        elif kind == "carry":
            expected, new = tile+1, -(tile+1)
        else:
            assert kind == "boot"
            expected = new = LAST+1
        if row[group] != expected:
            raise Conflict(kind, tile, piece, group, expected, row[group])
        row[group] = new

    def worker(self, block):
        """Yield True after progress and False when a poll blocks this stream."""
        for kind, tile, writers, threshold, release in streams(block):
            if writers:
                yield from self.acquire(block, writers, threshold)
            if kind == "boot":
                group = block-44
                # Columns 30 and 31 of the preceding row, including 0 -> 511.
                for piece in INVERSE[1::2]:
                    for source in ((group-1) % 32, group):
                        self.access(kind, tile, piece, source)
                self.edge[group] = 0
                yield True
                continue
            if kind == "output":
                piece = block-22
                assert self.wide[piece][tile] == 1
                self.wide[piece][tile] = 2
                yield True
                continue

            if kind == "carry":
                group = block-44
                assert self.edge[group] == tile
                for piece in range(21):
                    self.access(kind, tile, piece, group)
                piece = 21
            else:
                piece = block % 22
                if kind != "read":
                    assert self.wide[piece][tile] == 0
                    self.wide[piece][tile] = 1
                for group in range(31):
                    self.access(kind, tile, piece, group)
                group = 31

            # One part of the block has yet to finish its access. An early
            # release lets the next user race exactly that part.
            delayed = (kind, tile, block) == self.delayed
            watch_last = delayed and kind == "read" and tile == 124
            if watch_last:
                assert self.edge[group] <= LAST
            if delayed and self.early:
                self.publish(block, release)
            for _ in range(96 if delayed else 1):
                yield True
            self.access(kind, tile, piece, group)
            if kind == "carry":
                self.edge[group] += 1
            if watch_last:
                self.last_carry_in_read = self.edge[group] == LAST+1
            if release and not (delayed and self.early):
                self.publish(block, release)
            yield True

    def run(self, order, *, quantum=16, shuffle=None):
        """Stop at completion or a full sweep with no runnable worker."""
        assert sorted(order) == list(range(76))
        for _ in range(2048):
            if shuffle:
                shuffle.shuffle(order)
            progress = False
            for block in order:
                if block not in self.workers:
                    continue
                for _ in range(quantum):
                    outcome = next(self.workers[block], None)
                    if outcome is None:
                        del self.workers[block]
                        break
                    if not outcome:
                        break
                    progress = True
            if not self.workers:
                assert self.flags == [127]*22+[125]*22+[128]*32
                assert self.edge == [128]*32 and not self.blocked
                assert all(not any(row) for slot in self.scratch for row in slot)
                assert all(row == bytes([2])*128 for row in self.wide)
                assert (self.waits, self.releases) == (182600, 9640)
                return True
            if not progress:
                assert self.workers.keys() == self.blocked.keys()
                return False
        raise AssertionError("schedule exceeded sweep limit")


def reject(launch, order, witness):
    try:
        launch.run(order)
    except Conflict as error:
        assert error.args == witness, (error.args, witness)
        print("Conflict", *witness)
        return
    raise AssertionError(("missing conflict", witness))


def check():
    assert SLOTS == [(-t) % 3 for t in range(LAST)]+[3]
    order = list(range(76))
    for family, consumers, need, seen in (
        (INVERSE, CARRY, 1, 3),
        (CARRY, FORWARD, 1, 3),
        (FORWARD, INVERSE, 2, 4),
    ):
        run = Launch(equality=family)
        assert not run.run(order)
        misses = [(b, w, value, run.flags[w]) for b, (w, value) in run.blocked.items()
                  if w in family and run.flags[w] > value]
        assert len(run.blocked) == 76
        assert {b for b, *_ in misses} == set(consumers)
        assert {(required, actual) for _, _, required, actual in misses} == {(need, seen)}
        print("Blocked, missed, first consumer/writer/needed/seen", len(run.blocked), len(misses), misses[0])
        run.equality = ()
        assert run.run(order) and run.overshot

    for delay, witness in (
        (("held", LAST, 43), ("boot", LAST, 21, 31, 128, 0)),
        (("inverse", 0, 21), ("carry", 0, 21, 31, 1, 0)),
        (("carry", 0, 75), ("read", 0, 21, 31, -1, 1)),
        (("read", 0, 43), ("inverse", 3, 21, 31, 0, -1)),
        (("read", 123, 43), ("inverse", 126, 21, 31, 0, -124)),
        (("carry", LAST, 75), ("read", LAST, 21, 31, -128, 128)),
    ):
        reject(Launch(delayed=delay, early=True), order, witness)
        assert Launch(delayed=delay).run(order)
    reject(Launch(delayed=("inverse", 0, 21), omit_join=True), order,
           ("carry", 0, 21, 31, 1, 0))
    overlap = Launch(delayed=("read", 124, 43))
    assert overlap.run(order, quantum=1) and overlap.last_carry_in_read
    reverse = order[::-1]
    stale = Launch()
    stale.flags = overlap.flags.copy()
    reject(stale, reverse, ("boot", LAST, 1, 30, 128, 0))
    assert Launch().run(reverse)
    for quantum in (1, 4, 16):
        run = Launch()
        assert run.run(order.copy(), quantum=quantum, shuffle=Random(20261221))
        print("Quantum, successful waits, releases, later generations", quantum,
              run.waits, run.releases, run.overshot)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable order checks")
    check()
