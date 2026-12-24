"""Audit the consecutive-digit dispatch and construct shorter retimings."""

from hashlib import sha256
from pathlib import Path
import re
from struct import pack
import sys


B = "dc9eea20550ff74e4e19e71147eed0dca1f3cf7282cf085ab289bb8d8b9e67c5"
CHAIN = "40145397982fb4e3c744c1ed9254d2ef9beb6307770a874c2d0725efb81737d5"
EPOCHS = 142


def digest(rows):
    return sha256(b"".join(pack("<152I", *row, *([0]*(152-len(row)))) for row in rows)).hexdigest()


def dispatch():
    if len(sys.argv) == 3:
        def read(name):
            body = Path(name).read_text().split("static constexpr U dispatch_words", 1)[1]
            return [list(map(int, row.split(","))) for row in re.findall(r"\{([\d, ]+)\}", body)[:80]]
        old, new = map(read, sys.argv[1:])
    else:
        from gfn_discovery_direct_kernel import table
        from gfn_discovery_shift_order import words
        from gfn_family_chain_slots import retime, SLOTS
        from gfn_family_column_slots import assign
        original = words(table())
        plain = list(zip(*original, strict=True))
        tags = [a[0] | (a+(15,))[1] << 4 for a in SLOTS]
        mapped = list(map(list, zip(*map(assign, original), tags, strict=True)))
        old = plain+mapped
        new = plain+list(map(retime, mapped))
    assert digest(old) == B and digest(new) == CHAIN
    return old[40:], new[40:]


def jobs(table):
    slots = [[[] for _ in range(EPOCHS)] for _ in range(11)]
    when = {}
    phases = {}
    for b, row in enumerate(table):
        tag = row[-1]
        for e, word in enumerate(row[:-1]):
            phase, low = divmod(word, 1 << 24)
            if b < 8:
                assert phase == 255
            if phase != 255:
                assert phases.setdefault(phase, e) == e
            if b >= 8:
                assert phase == table[8][e] >> 24
            if not low:
                continue
            plane, offset = divmod((low & 0xffe008)*2, 16384)
            tile, field = divmod(plane, 11)
            assert offset in (0, 16) and tile < 128 and not low & 0x1f00
            assert (tag >> (low & 4)) & 15 == field == (low >> 4) & 15
            assert 3*(plane-field) % 8 == tile % 8
            key = low & 3, tile, offset//16, field
            assert key[0] in (1, 2) and key not in when
            when[key] = e
            slots[field][e].append(b)
    assert len(when) == 5632
    return slots, phases, when


def deadline(tile, half, phases, length):
    if not length:
        return phases[0] if tile == 127 and half else phases[tile]
    group, i = divmod(tile, length)
    if i < length-2:
        return phases[tile]
    # The last column of the preceding row is in the upper half.
    if tile >= 126 and half:
        group = 0
    return phases[128+2*group+i-(length-2)]


def audit(table, length, expected=None):
    slots, dates, job = jobs(table)
    groups = 128//length if length else 0
    assert sorted(dates) == list(range(128+2*groups))
    order = [dates[t] for t in range(128)]
    assert order == sorted(set(order))
    for g in range(groups):
        first = g*length
        assert (order[first-1] if g else 0) < dates[128+2*g] < dates[129+2*g] < order[first]
    live = [0]*EPOCHS
    for t in range(128):
        for half in (0, 1):
            limit = deadline(t, half, dates, length)
            for f in range(11):
                start, end = job[2, t, half, f], job[1, t, half, f]
                assert start < limit <= order[t] < end, "lifetime"
                for e in range(start, end+1):
                    live[e] += 1
    print("Length, initial/final emission, peak and total live halves",
          length, order[0], order[-1], max(live), sum(live))
    if expected:
        assert max(live) == expected
        print("Peaks reached at", [i for i, x in enumerate(live) if x == expected])
    return slots, dates, job


def chronology(length):
    groups = 128//length
    slack = EPOCHS-2-128-2*groups
    assert slack in (4, 8, 10)
    gaps = {(2*k+1)*64//slack for k in range(slack)}
    plan = [255]
    for tile in range(128):
        if tile in gaps:
            plan.append(255)
        if tile % length == 0:
            seed = 128+2*(tile//length)
            plan.extend((seed, seed+1))
        plan.append(tile)
    plan.append(255)
    assert len(plan) == EPOCHS
    return plan


def reassign(table, slots, length, plan=None):
    if plan is None:
        plan = chronology(length)
    phases = {p: e for e, p in enumerate(plan) if p != 255}
    result = [[(p if b >= 8 else 255) << 24 for p in plan]+[row[-1]]
              for b, row in enumerate(table)]
    inv = sorted((deadline(t, h, phases, length), t, h) for t in range(128) for h in (0, 1))
    for f, available in enumerate(slots):
        # Cumulative minimum number of inverses required by each epoch.
        need = [0]*EPOCHS
        for limit, _, _ in inv:
            need[limit-1] += 1
        for e in range(1, EPOCHS):
            need[e] += need[e-1]
        for e in reversed(range(EPOCHS-1)):
            need[e] = max(need[e], need[e+1]-len(available[e+1]))
        ni = nf = 0
        for e, blocks in enumerate(available):
            for b in blocks:
                if ni < need[e] or nf >= 256 or phases[nf//2] >= e:
                    limit, tile, half = inv[ni]
                    assert e < limit
                    ni += 1
                    action = 2
                else:
                    tile, half = divmod(nf, 2)
                    nf += 1
                    action = 1
                result[b][e] |= (11*tile+f) << 13 | f << 4 | half << 3 | (table[b][e] & 4) | action
        assert ni == nf == 256
    return result


def geometry(length):
    groups = 128//length
    # Even and odd rows determine every parity address by translation.
    lost = wrong_half = 0
    for r in (0, 1):
        seen = set()
        state = [None]*32
        for g in range(groups):
            for lane in range(32):
                c = (lane+g) % 32
                first = 4096*r+(32*g+c)*length
                if g == 0 or c:
                    a, b = ((first-i) % (1 << 21) for i in (2, 1))
                    assert (a % length, b % length) == (length-2, length-1)
                    assert a//length == b//length
                    assert a//length % 32 == (c-1) % 32
                    assert a//(32*length) % groups == (g if c else groups-1)
                    slot = (a//length) % 32
                    physical_slot = (slot & 24) | ((slot & 1) << 2) | ((slot >> 1) & 3)
                    if not c:
                        assert physical_slot == 31
                    state[lane] = (b, -1 if not first else 1)
                assert state[lane] == ((first-1) % (1 << 21), -1 if not first else 1)
                state[lane] = first+length-1, 1
                for i in range(length):
                    logical = first+i
                    physical = (g*length+i)*16384+r*32+c
                    seen.add(physical)
                    parent = (r*groups+g)//2
                    owner = 32*(parent//groups)+16*((r*groups+g) & 1)+c//2
                    tile = parent % groups*length+length//2*(c & 1)+i//2
                    half = tile*16384+owner
                    for bit in (0, 1):
                        target = logical//2+bit*(1 << 20)
                        row, pos = divmod(target, 4096)
                        group, q = divmod(pos, 32*length)
                        assert half+bit*8192 == (group*length+q%length)*16384+32*row+q//length
                    if length == 128:
                        assert half == ((physical >> 1) & ~8192) | ((physical & 1) << 20)
                    wrong_half += (half != (tile % (length//2)+parent % groups*length)*16384+owner)
                    lost += (physical ^ logical) & 1
        assert len(seen) == 4096
    assert lost == wrong_half == 4096
    print("Length, recoveries, projections, wrong low-bit selectors, wrong parity addresses",
          length, 2**21+1024*(31*groups+1), 2**21+512*(31*groups+1), lost*256, wrong_half*256)


def compact(chain):
    # Match only the physical field, leaving direction and tile to reassign().
    options = [[] for _ in range(11)]
    template = [[0]*142+[row[-1]] for row in chain]
    for b, row in enumerate(chain):
        for selector in (0, 4):
            field = (row[-1] >> selector) & 15
            if field != 15:
                options[field].append((b, selector))
    def assign(f, visited):
        for b, selector in options[f]:
            if b in visited:
                continue
            visited.add(b)
            if b not in taken or assign(taken[b][0], visited):
                taken[b] = f, selector
                return True
        return False
    slots = [[[] for _ in range(142)] for _ in range(11)]
    offset = 0
    for e, n in enumerate([30, 30, 36]+[40]*137+[34, 22]):
        taken = {}
        for j in range(n):
            assert assign((offset+j) % 11, set()), (e, j)
        offset += n
        for b, (f, selector) in sorted(taken.items()):
            template[b][e] = selector
            slots[f][e].append(b)
    assert offset == 5632
    plan = [255, 128, 129]+list(range(128))+[255]
    for e in range(20, 120, 11):
        plan.insert(e, 255)
    return reassign(template, slots, 128, plan)


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    old, chain = dispatch()
    _, dates, when = audit(old, 0)
    print("Original last two complete at", *(max(when[2,t,h,f] for h in (0,1)
                                                 for f in range(11)) for t in (126,127)))
    slots, dates, when = audit(chain, 128, 162)
    for length in (128, 64, 32):
        proposal = chain if length == 128 else reassign(chain, slots, length)
        if length != 128:
            actual, _, _ = audit(proposal, length)
            assert actual == slots
        geometry(length)
        print("Padded resident digest", digest(proposal))
    for kind, plan in (("fixed", [w >> 24 for w in chain[8][:-1]]), ("even", None)):
        proposal = reassign(chain, slots, 128, plan)
        print("Reassigned full chain", kind, digest(proposal))
        actual, _, _ = audit(proposal, 128)
        assert actual == slots
        columns = [(x, y) for original, changed in zip(chain, proposal, strict=True)
                   for x, y in zip(original[:-1], changed[:-1], strict=True)]
        print("Moved columns, changed directions",
              sum(bool((x ^ y) & 0xffffff) for x, y in columns),
              sum(bool((x ^ y) & 3) for x, y in columns))
    for t in (126, 127):
        bad = [row.copy() for row in chain]
        src = when[2, t, 0, 0]
        dst = dates[128+t-126]
        row = next(row for row in bad if (row[src] & 0xffe00b) == (11*t << 13) | 2)
        other = next(row for row in bad if (row[dst] >> 4) & 15 == 0 and row[dst] & 3)
        mask = 0xffe00b
        diff = (row[src] ^ other[dst]) & mask
        row[src] ^= diff
        other[dst] ^= diff
        try:
            audit(bad, 128)
        except AssertionError as err:
            assert str(err) == "lifetime"
        else:
            raise AssertionError("missed late seed")
    print("Rejected both late bootstrap jobs")
    trial = compact(chain)
    print("Flexible slot digest", digest(trial))
    audit(trial, 128, 154)
    changed = [(x, y) for original, altered in zip(chain, trial, strict=True)
               for x, y in zip(original[:-1], altered[:-1], strict=True)]
    print("Flexible lower words, actions, selectors changed",
          *(sum(bool((x ^ y) & mask) for x, y in changed) for mask in (0xffffff, 3, 4)))


if __name__ == "__main__":
    main()
