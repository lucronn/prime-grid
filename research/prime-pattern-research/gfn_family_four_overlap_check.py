"""Independent block geometry audit of the packed fourth-power overlap plan."""

from struct import unpack_from


SIDE = 2675
SLOTS = 1002
MASK = (1 << 32) - 1


def schedule(words, width):
    """Track actual CUDA thread owners between consecutive block barriers."""
    live = set(range(96)) | {159}
    start = 88
    rounds = 0
    for level, end in enumerate(words[82:88]):
        right = level < 3
        final = level % 3 == 2
        stop = 88 + end
        assert start < stop <= 1960
        rounds += (stop-start+31)//32
        reads = set()
        writers = {}
        quartet = set()
        for thread in range(width):
            for index in range(start+thread, stop, width):
                target, inputs = divmod(words[index], 1 << 22)
                b, a = divmod(inputs, 2048)
                if not final:
                    target += 160
                assert a in live and b in live
                assert target < (SLOTS+124 if right else SLOTS)
                assert target not in writers, "duplicate product"
                writers[target] = thread
                reads.update((a, b))
                if right and final and 155 <= target <= 158:
                    quartet.update(i for i in (a, b) if i < 82)
        assert reads.isdisjoint(writers)
        live.update(writers)
        start = stop
        if not final:
            continue

        # There is no barrier between the last products and the conversions.
        codes = words[2318:2659] if right else words[1960:2318]
        sources = {code % 1024 for code in codes}
        assert len(sources) == len(codes) and sources <= live
        assert len(sources & writers.keys()) == (9 if right else 10)
        if right:
            assert quartet == {73, 74, 75, 76} and quartet <= sources
        packed = {}
        for rank, code in enumerate(codes):
            target, source = divmod(code, 1024)
            assert target < SLOTS and target not in packed
            assert target not in reads, "overwritten operand"
            assert target == source or target not in sources
            for slot in (target, source):
                if slot in writers:
                    assert writers[slot] == rank % width, "cross-thread conversion"
            packed[target] = rank
        live.difference_update(packed)
        base = 2659 + (SIDE if right else 0)
        for code in words[base:base+SIDE]:
            rank, pair = divmod(code, 1 << 20)
            slot, raw = divmod(pair, 1024)
            assert raw < SLOTS and raw in live and packed.get(slot) == rank
        if right:
            # Insertion reclaims every scratch word. Only inverse seeds survive.
            assert 124*3 <= SIDE and set(range(82, 159)) <= live
            live = set(range(82, 159))
    assert start == 1960 and rounds == 59


def ballots(width):
    """Model all 84 warp leaders, including 19 keys and 13 zeros in the last vote."""
    for residue in range(4):
        tags = [(i*0x9E3779B1 + residue) & MASK for i in range(SIDE)]
        votes = {}
        for leader in range(0, width, 32):
            for start in range(leader, 2688, width):
                assert start+32 <= 2688 and start//32 not in votes
                bits = 0
                for bit in range(32):
                    i = start+bit
                    value = -tags[i] if i < SIDE else 0
                    bits |= int(value % 4 == 0) << bit
                votes[start//32] = bits
        assert len(votes) == 84 and votes[83] >> 19 == (1 << 13)-1
        for i, tag in enumerate(tags):
            aligned = (votes[i//32] >> (i % 32)) & 1
            right = -tag & MASK
            saved = right & ~3
            for delta in (-4, 0, 4, 8, 12, 16):
                lo = (saved-delta) & MASK
                original = ((right-lo) & MASK) <= 12
                distance = (saved-lo) & MASK
                assert original == (distance < 12 or (distance == 12 and bool(aligned)))


def check(plan):
    if not __debug__:
        raise RuntimeError("Enable concurrency checks")
    assert len(plan) == 82708
    words = unpack_from("<8009I", plan)
    damaged = [(89, (words[88],), "duplicate product")]
    for stop in (words[83], words[86]):
        # Exchange the first two producers without changing their dependencies.
        first = 88 + stop
        damaged.append((first, (words[first+1], words[first]), "cross-thread conversion"))
    for seed in range(73, 77):
        index = next(i for i in range(2318, 2659) if words[i] % 1024 == seed)
        damaged.append((index, (seed | seed << 10,), "overwritten operand"))
    for width in (256, 320, 384):
        schedule(words, width)
        ballots(width)
        for index, replacement, reason in damaged:
            bad = list(words)
            bad[index:index+len(replacement)] = replacement
            try:
                schedule(bad, width)
            except AssertionError as failure:
                assert str(failure) == reason
            else:
                raise AssertionError(f"Accepted {reason} at {width} threads")
    print("Overlap geometry: 3 widths, 84 flag words, 7 rejected plans per width")
