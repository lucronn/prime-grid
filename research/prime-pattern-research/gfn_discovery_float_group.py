"""Group packed columns by arithmetic path while both carry streams advance."""

from collections import Counter

from gfn_discovery_float_pack import BLOCKS, EPOCHS, JOBS, reject_damage, verify


def grouped():
    """Return the grouped schedule and peak live count in dispatch() format."""
    # First letter selects integer, small FP or large FP. Second is direction.
    fields = {"I": range(8), "S": range(8, 10), "L": range(10, 12)}
    order = [tile for t in range(128) for tile in (t, t+128)]
    seeds_first = order[-2:]+order[:-2]
    start, inverse, forward = {}, {}, {}
    counts = Counter()
    epoch = peak = 0

    def emit(batch, spare="II", size=32):
        nonlocal epoch, peak
        released = len(forward)
        for role, length in ((batch, size), (spare, BLOCKS-size)):
            if not role:
                continue
            family = fields[role[0]]
            times, tiles = (inverse, seeds_first) if role[1] == "I" else (forward, order)
            for j in range(counts[role], counts[role]+length):
                t, f = divmod(j, len(family))
                times[tiles[t], family[f]] = epoch
            counts[role] += length
        # Same-epoch forwards cannot release inputs before all reads finish.
        peak = max(peak, len(inverse)-released)
        epoch += 1

    # Eight active epochs advance 16 half-tiles. Each FP family therefore
    # needs one batch of 32 per direction, and integer forwards need four.
    # Preload both FP seed batches. Delay early forwards and pull the final
    # inverses ahead of the last carries to respect both ends of the stream.
    emit("LI")
    emit("SI")
    first = "II II IF II IF LI SI IF"
    edge = "LF SF IF IF II LI SI IF"
    steady = "LF SF IF IF IF LI SI IF"
    last = "LF SF II IF IF IF IF IF"
    batches = " ".join([first, edge]+[steady]*12+[edge, last]).split()
    for t, batch in enumerate(batches):
        # Two seed tiles plus both streams through t must be ready. Insert
        # an all-inverse epoch only when the eight spare slots fall behind.
        while counts["II"] < 16*min(t+2, 128):
            emit("II", size=BLOCKS)
        start[t] = start[t+128] = epoch
        # At t=7 the first 112 integer forwards are ready. Use eight
        # spare slots for them, leaving 56 for the three drain epochs.
        spare = "IF" if t == 7 else "II"
        emit(batch, spare if t < 126 else None)

    emit("LF", "IF")
    emit("SF", "IF")
    emit("IF", size=BLOCKS)
    assert epoch == EPOCHS and len(inverse) == len(forward) == JOBS
    verify(start, inverse, forward)
    return start, inverse, forward, peak


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable grouped schedule checks")
    start, inverse, forward, peak = grouped()
    usage = Counter(inverse.values())+Counter(forward.values())
    assert Counter(usage.values()) == {40: 152, 32: 2}
    active = Counter(start.values())
    assert len(active) == 128 and set(active.values()) == {2}
    # All 32 carry blocks can pair with one homogeneous column batch.
    batches = Counter((epoch, direction, field//2 if field >= 8 else 0)
                      for direction, jobs in enumerate((inverse, forward))
                      for (_, field), epoch in jobs.items())
    assert {e for (e, _, _), n in batches.items() if n >= 32} == set(usage)
    assert peak == 296
    reject_damage(start, inverse, forward)
    print("Epochs, active epochs, live half-fields, jobs",
          EPOCHS, len(active), peak, sum(usage.values()))
