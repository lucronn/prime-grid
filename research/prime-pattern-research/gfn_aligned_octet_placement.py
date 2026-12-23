"""Critical-load bounds and finite retimings for eleven octet fields."""

from collections import Counter
from itertools import product


INVERSE, FORWARD, MIDDLE, CARRY = 1022, 1039, 2382, 770
LANES = 8257*256
WORK = 11*(1 << 17)*(INVERSE+FORWARD+MIDDLE)+LANES*CARRY
ORIGINAL = 127*2*INVERSE+2*(FORWARD+CARRY)+FORWARD
TASKS, TILES = 22, 128
PER_STEP_US = 4999.562
BARRIER_US = 1.395411


def load(pairs, weights):
    return max(sum(weights[role] for role in pair) for pair in pairs)


def transient(c, column):
    # 22 active column blocks, 32 carries and 26 inactive or vacant slots.
    best = -1
    for aa, ac, cc in product(range(12), range(23), range(17)):
        a = 22-2*aa-ac
        b = 32-2*cc-ac
        if min(a, b) < 0 or a+b+aa+ac+cc > 40:
            continue
        pairs = [pair for pair, count in zip(("AA", "AC", "CC", "A", "C"),
                                              (aa, ac, cc, a, b), strict=True) if count]
        gap = load(pairs, {"A": column, "C": CARRY})-load(pairs, {"A": column, "C": c})
        best = max(best, gap)
    return best


def fixed_saving(pairs, c):
    total = 0
    assert len(pairs) <= 40 and all(len(pair) <= 2 for pair in pairs)
    assert Counter("".join(pairs)) == {"I": 22, "F": 22, "C": 32}
    for epoch in range(130):
        weights = {"I": INVERSE if epoch < 127 else 0,
                   "F": INVERSE if epoch == 0 else FORWARD if epoch >= 2 else 0,
                   "C": CARRY if 1 <= epoch <= 128 else 0}
        old = load(pairs, weights)
        if weights["C"]:
            weights["C"] = c
        saving = old-load(pairs, weights)
        if epoch not in (1, 127, 128):
            assert saving == 0
        total += saving
    return total


def duplex(c):
    return (2*INVERSE+max(INVERSE, 2*c)+125*(INVERSE+FORWARD)
            +2*max(FORWARD, 2*c)+FORWARD)


def fixed_test():
    assert WORK == 8_033_501_696 and ORIGINAL == 264245
    assert 2*INVERSE > FORWARD+CARRY > 2*CARRY
    for c, exit_c in ((658, 641), (660, 643), (0, 0)):
        upper = transient(c, INVERSE)+2*transient(c, FORWARD)
        paired = fixed_saving(["IF"]*22+["CC"]*16, c)
        split = fixed_saving(["IF"]*4+["IC"]*18+["FC"]*14+["F"]*4, c)
        assert max(paired, split) == upper
        assert paired == duplex(CARRY)-duplex(c)
        # Credit a full carry to one bootstrap warp on each of two blocks.
        bootstrap = 2*CARRY/16
        bulk = (upper+bootstrap)*40*512
        for length in (32, 33):
            fraction = ((length-1)*bulk+(CARRY-exit_c)*LANES)/(length*WORK)
            print("Carry, slice, paired/split, optimistic saving %", c, length, paired, split,
                  round(fraction*100, 8))
            assert fraction < .015559


def pattern(r, extra=2, first_forward=None):
    """Return to (extra, 22) after the gap and r consecutive carries."""
    assert 4 <= r <= 10
    b = extra if first_forward is None else first_forward
    assert min(extra, b) >= 0 and max(extra, b) <= 22-2*r and extra+b >= 4
    yield 22-extra, 22-b, 0
    yield 18+2*r, b, 1
    for t in range(2, r):
        d = 2*r+4-4*t
        inverse = TASKS+max(0, d-4)-max(0, d)
        yield inverse, 40-inverse, 1
    yield extra, 18+2*r, 1


def capacity_check(r, extra=2, first_forward=None):
    u, v = extra, 22
    peaks = []
    for i, f, carry in pattern(r, extra, first_forward):
        assert u >= 22*carry and v >= f and i+f <= 40
        peaks.append(u+v+i)
        u += i-22*carry
        v += 22*carry-f
    assert (u, v) == (extra, 22) and max(peaks) == 58+2*r


def longest(cap):
    """Reachable during a run of carries, allowing arbitrary initial stock."""
    states = {(u, v) for u in range(22, cap+1) for v in range(cap-u+1)}
    steps = 0
    while states:
        upcoming = set()
        for u, v in states:
            for i in range(min(40, cap-u-v)+1):
                nxt = u+i-22
                if nxt < 22:
                    continue
                # Consume as many ready forwards as possible. Fewer leftovers dominate.
                upcoming.add((nxt, v-min(40-i, v)+22))
        steps += 1
        assert steps <= 12
        states = upcoming
    return steps


def schedule(r, extra=2, first_forward=None):
    count = (TILES+r-1)//r
    length, remainder = divmod(TILES, count)
    yield extra, 0, 0
    for j in range(count):
        yield from pattern(length+(j < remainder), extra, first_forward)
    yield 0, TASKS, 0


def columns(r, capacity, c, extra=2, first_forward=None):
    """Issue tasks in FIFO order. Check slots before releasing any of them."""
    pending = {}
    inverted = forwarded = carried = 0
    limit = TASKS*TILES
    held = limit-TASKS
    critical = 0
    peak = 0
    for e, (i, f, step) in enumerate(schedule(r, extra, first_forward)):
        i = min(i, limit-inverted)
        f = min(f, carried-forwarded)
        # Reserve virtual destinations for the last tile, inverted wide at epoch zero.
        real = min(i, max(0, held-inverted)) + (TASKS if e == 0 else 0)
        assert real+f <= 40
        for j in range(inverted, inverted+i):
            slot = j % capacity
            if slot in pending:
                raise ValueError("overlapping live slots")
            pending[slot] = (j, "I")
        peak = max(peak, len(pending))
        assert carried+step*TASKS <= inverted and forwarded+f <= carried
        for j in range(carried, carried+step*TASKS):
            slot = j % capacity
            assert pending[slot] == (j, "I")
            pending[slot] = (j, "F")
        for j in range(forwarded, forwarded+f):
            assert pending.pop(j % capacity) == (j, "F")
        inverted += i
        carried += step*TASKS
        forwarded += f
        # Lower halves take forward tasks first on the 8 SMs without a carry.
        active = [FORWARD]*f+[INVERSE]*real+[0]*(40-real-f)
        critical += max(w+(c if step and sm >= 8 else 0) for sm, w in enumerate(active))
    assert inverted == carried == forwarded == limit and not pending
    assert peak == capacity
    return e+1, critical


def study():
    fixed_test()
    for r in range(4, 11):
        cap = 58+2*r
        capacity_check(r)
        assert longest(cap) == r and longest(cap-1) < r
        epochs, old = columns(r, cap, CARRY)
        _, hot = columns(r, cap, 660)
        try:
            columns(r, cap-1, 660)
        except ValueError:
            pass
        else:
            raise AssertionError("smaller ring accepted")
        penalty = (epochs-130)*BARRIER_US
        ratio = (ORIGINAL-hot)*40*512/WORK
        delta = PER_STEP_US*ratio-penalty
        print("Run, slots, epochs, old/new H, extra sync us, net internal us, exit-adjusted %",
              r, cap, epochs, old, hot, round(penalty, 4), round(delta, 4),
              round(100*delta/PER_STEP_US*31/32, 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    study()
