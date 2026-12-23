"""Certify minimal 3.5 MiB phase traffic at fixed task order and whole-slot ownership."""

from collections import Counter
from dataclasses import dataclass
from itertools import combinations, permutations

import gfn_aligned_octet_lru as lru
from gfn_aligned_octet_placement import schedule


ROWS = 512
TILE = 22
TOTAL = 128*TILE
HELD = TOTAL-TILE
CAPACITY = 112  # 32 KiB blocks in 3.5 MiB


@dataclass(frozen=True)
class Epoch:
    inverse: range
    carry: range
    forward: range

    def phases(self):
        # Distinguish ordinary scratch tasks by their logical ID. The held
        # tile stays at the same wide address through all six visits.
        def wide(group):
            return [j+TOTAL if j < HELD else j for j in group]

        draws = [2*TOTAL+self.carry.start//TILE] if self.carry else []
        inv = list(self.inverse)
        if self.inverse.start == 0:
            inv = list(range(HELD, TOTAL))+inv
        return (wide(inv), [*self.carry, *draws], list(self.forward),
                inv, list(self.carry), wide(self.forward))


def epochs(r):
    inverted = carried = forwarded = 0
    result = []
    for i, f, c in schedule(r):
        epoch = Epoch(range(inverted, min(inverted+i, HELD)),
                      range(carried, carried+TILE*c),
                      range(forwarded, min(forwarded+f, carried)))
        result.append(epoch)
        inverted = epoch.inverse.stop
        carried = epoch.carry.stop
        forwarded = epoch.forward.stop
    assert inverted == HELD and carried == forwarded == TOTAL
    assert result[2].carry.start == 0 and len(result[2].carry) == TILE
    assert result[-2].carry == result[-1].forward == range(HELD, TOTAL)
    assert not result[-2].inverse and not result[-1].inverse
    return result


def lifetimes(waves):
    """One epoch per task for each of the three roles, in logical order."""
    inv = [e for e, w in enumerate(waves) for _ in w.inverse]
    carry = [e for e, w in enumerate(waves) for _ in w.carry]
    fwd = [e for e, w in enumerate(waves) for _ in w.forward]
    assert len(inv) == HELD and len(carry) == len(fwd) == TOTAL
    assert set(inv) == set(range(inv[-1]+1))
    assert all(carry[j]-inv[j] in (1, 2) and fwd[j]-carry[j] in (1, 2)
               for j in range(HELD))
    return inv, carry, fwd


def mandatory_misses(waves, inv, carry, fwd):
    """Enclose the stack distance over every row and in-row sector order."""
    batches = [group for wave in waves for group in wave.phases()]
    # Through the first carry read, the held seam is already resident.
    # Charge the extra half-block draw of tile 127 a full block here.
    assert len(set().union(*batches[:14]))+1 < CAPACITY
    # All intervening accesses before the final held carry include enough
    # new wide reads to evict every held word and the bootstrap draw.
    assert HELD-waves[2].inverse.stop > CAPACITY
    contexts = {}

    def miss(left, right):
        if (left, right) not in contexts:
            touched = set().union(*batches[left:right+1])
            scratch = [t for t in touched if t < HELD]
            # A common epoch forces distinct physical slots even if a task
            # is released or born during that exact epoch.
            assert max(inv[t] for t in scratch) <= min(fwd[t] for t in scratch)
            middle = set().union(*batches[left+1:right])
            a = set(batches[left])-middle
            b = set(batches[right])-middle
            base = ROWS*len(middle)
            # At most two sectors per distinct endpoint block in this row,
            # excluding the sector being revisited. Other rows are complete.
            first = 2*(base+(ROWS-1)*min(len(a), len(b)))
            last = 2*(base+(ROWS-1)*max(len(a), len(b))+len(a | b))-1
            threshold = 2*ROWS*CAPACITY
            assert (first >= threshold) == (last >= threshold)
            contexts[left, right] = first >= threshold
        return contexts[left, right]

    carry_miss, forward_miss = set(), set()
    exceptional = Counter()
    for j in range(HELD):
        i, c, f = inv[j], carry[j], fwd[j]
        if miss(6*i+3, 6*c+1):
            assert c-i == 2
            carry_miss.add(j)
        elif c-i == 2:
            exceptional["I to C", i, c] += 1
        assert not miss(6*c+1, 6*c+4)
        if miss(6*c+4, 6*f+2):
            assert f-c == 2
            forward_miss.add(j)
        elif f-c == 2:
            assert f > inv[-1]
            exceptional["C to F", c, f] += 1
    assert not any(j in carry_miss for j in range(TILE))
    print("Two-epoch hits", dict(exceptional))
    return len(carry_miss), forward_miss


def saved_drains(waves, last_inverse, dirty_lost):
    """Sharp upper bound on dirty hits crossing two tasks in the same slot."""
    skipped = []
    saving = 0
    for e in range(last_inverse):
        now, nxt = waves[e:e+2]
        if not now.forward:
            continue
        f, i = len(now.forward), len(nxt.inverse)
        assert e > 2 and i
        draw = int(bool(nxt.carry))
        if e+2 <= last_inverse:
            # Between a release and a write two or more epochs later.
            wide = f+i+len(nxt.forward)+len(waves[e+2].inverse)
            scratch = len(nxt.inverse)+len(nxt.carry)+len(nxt.forward)
            skipped.append(wide+scratch+draw)

        active = set(now.inverse).union(now.carry, nxt.carry, nxt.forward)
        assert not active.intersection(now.forward)
        assert not active.intersection(nxt.inverse)
        middle = len(active)+f+i+draw
        flags = [j not in dirty_lost for j in now.forward]
        assert flags == sorted(flags)
        eligible = min(sum(flags), i)
        slack = ROWS*(CAPACITY-middle)-(ROWS-1)*f
        for row in range(ROWS):
            saving += 2*max(0, min(eligible, slack+row*(f-i)))
    assert min(skipped) > CAPACITY
    return min(skipped), saving


def rank_controls():
    """Enumerate partial matches, including untouched old and new slots."""
    count = 0
    for f in range(1, 5):
        for i in range(1, 5):
            for n in range(min(f, i)+1):
                for old in combinations(range(f), n):
                    for new in permutations(range(i), n):
                        pairs = list(zip(old, new, strict=True))
                        ranks = []
                        for x, y in pairs:
                            shared = sum(a < x and b < y for a, b in pairs)
                            ranks.append((x, x+y-shared))
                        for dirty in range(f+1):
                            for threshold in range(max(f, i)+1):
                                hits = sum(x < dirty and z < threshold for x, z in ranks)
                                assert hits <= min(dirty, i, threshold)
                                if old == new == tuple(range(min(f, i))):
                                    assert hits == min(dirty, i, threshold)
                                count += 1
    print("Partial matching checks", count)


def certify(r):
    waves = epochs(r)
    inv, carry, fwd = lifetimes(waves)
    c, lost = mandatory_misses(waves, inv, carry, fwd)
    delay, saved = saved_drains(waves, inv[-1], lost)
    fills = (TOTAL+128+TILE+c+len(lost))*2*ROWS+ROWS
    drains = (2*TOTAL+c)*2*ROWS-saved
    mib = 176+(fills+drains)/32768

    # A concrete assignment must attain the independent bound.
    actual, load, slots = lru.schedule(r, 2)
    trace = lru.batches(actual, slots, False)
    assert lru.compressed(trace, ROWS, 2*CAPACITY) == (fills, drains)
    gain = 4999.562*(264245-load)*20480/8033501696-(len(waves)-130)*1.395411
    margin = gain-3.2768*(mib-360.140625)-4999.562*.02382*32/31
    assert len(actual) == len(waves) and margin < 0
    print("Run, misses C/F, delayed floor, saved, fills, drains, MiB, margin us",
          r, c, len(lost), delay, saved, fills, drains, mib, round(margin, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all lifetime and distance checks")
    rank_controls()
    for run in range(4, 11):
        certify(run)
