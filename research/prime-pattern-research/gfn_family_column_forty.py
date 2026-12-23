"""Audit one field per block, compressed narrow transposes and 130-epoch costs."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import re

from gfn_discovery_shift_order import half_field, rejected
from gfn_discovery_split import EPOCHS, word
from gfn_discovery_split_lanes import check_side
from gfn_family_column_slots import SLOTS, START, STRIDE, TWIN_OFFSET, bank_check, stage


def owners(block):
    """Field, half, lower inverse role, optional narrow quarter."""
    if block < 8:
        return block % 4, 0, block < 4, 2+block//4
    if block < 12:
        return block-8, 1, False, None
    return 1+block//4, block & 1, (block & 2) == 0, None


def jobs(e, b):
    field, half, inverse, quarter = owners(b)
    if inverse:
        action = "I" if e < 127 else "idleI"
    elif e == 0:
        action = "I"
    else:
        action = "F" if e >= 2 else "idleI"
    tile = e if inverse else (e-2 if e else 127)
    start = 4*(11*tile+field) + 2*half
    wide = () if action == "idleI" else (start, start+1)
    if quarter is not None:
        upper = ("N", 4*(11*e+field)+quarter) if e < 127 else ("idleN", None)
    elif 1 <= e <= 128:
        upper = ("C", e-1)
    else:
        upper = ("idleC", None)
    return action, wide, upper


def legacy(e):
    """Decode actual earlier split jobs independently from the block ownership."""
    packets = Counter()
    for b in range(40):
        w = word(b, e)
        index = half_field(w)
        if index is not None:
            side = "I" if (w & 3) == 2 else "F"
            for j in range(2):
                packets[side, 2*index+j] += 1
        upper = w >> 24
        if upper != 255:
            if b < 8:
                packets["I", 44*upper+36+b] += 1
            else:
                packets["C", 32*upper+b-8] += 1
    return packets


def epoch(e, row):
    events = Counter()
    for b, (action, wide, (role, packet)) in enumerate(row):
        field = owners(b)[0]
        for target in wide:
            assert target//4 % 11 == field, "wrong field"
            events[action, target] += 1
        if role == "N":
            assert b < 8 and packet//4 % 11 == field, "wrong field"
            events["I", packet] += 1
        if role == "C":
            assert b >= 8 and packet+1 == e, "carry order"
            events["C", 32*packet+b-8] += 1
    assert events == legacy(e), "packet ownership"
    return events


def dispatch():
    rows = [[jobs(e, b) for b in range(40)] for e in range(EPOCHS)]
    times = {}
    counts = Counter()
    for e, row in enumerate(rows):
        for key, count in epoch(e, row).items():
            assert count == 1 and key not in times
            times[key] = e
        for action, wide, (role, packet) in row:
            counts.update((action, role))
    assert len(times) == 2*44*128+32*128
    assert counts == {"I": 2308, "N": 1016, "F": 2816, "C": 4096,
                      "idleI": 76, "idleN": 24, "idleC": 64}
    assert Counter(owners(b)[0] for b in range(40)) == {f: 3 if f < 4 else 4 for f in range(11)}
    assert all(all(wide for _, wide, _ in row) for row in rows[2:127])
    live = [0]*EPOCHS
    for packet in range(44*128):
        start, stop = times["I",packet], times["F",packet]
        tile = packet//44
        for group in range(32):
            assert start < times["C",32*tile+group] < stop
        for e in range(start, stop+1):
            live[e] += 1
    for r in range(512):
        for f in range(11):
            assert times["I",44*127+4*f+3] < times["C",r//16] < times["C",32*127+((r-1)%512)//16]
    assert max(live) == 176 and sum(live) == 22484
    for b in range(8):
        broken = rows[2].copy()
        action, wide, (_, packet) = broken[b]
        for mask, reason in ((1,"packet ownership"), (4,"wrong field")):
            broken[b] = action, wide, ("N", packet ^ mask)
            rejected(lambda: epoch(2, broken), reason)
        broken[b] = action, wide, ("idleN", None)
        rejected(lambda: epoch(2, broken), "packet ownership")
    for b in range(8,40):
        broken = rows[2].copy()
        action, wide, _ = broken[b]
        broken[b] = action, wide, ("C", 0)
        rejected(lambda: epoch(2, broken), "carry order")
    print("Events, usage, peak and cumulative live halves", len(times), counts, max(live)//2, sum(live)//2)
    return rows


def compress(slot):
    return (slot & 2047) | ((slot & 4096) >> 1)


def shared():
    # At stride 256 the physical column lane interchanges bits 4 and 8.
    lanes = [p ^ ((p & 8)*53) for p in range(256)]
    assert sorted(lanes) == [i for i in range(512) if i % 16 < 8]
    assert all(lanes[p^16] == lane^16 for p, lane in enumerate(lanes))
    assert all(lanes[p^8] != lane^16 for p, lane in enumerate(lanes))
    root_start = 4*(8192+4096)
    assert root_start+STRIDE == 53520 and START-32768 <= 16384
    copied = stage(root_start)
    checks = 0
    for inverse in (False, True):
        for narrow in (False, True):
            physical = lanes if narrow else list(range(512))
            reference = None
            for stride in (16, 256):
                wide, conflicts, _ = check_side(physical, stride, inverse)
                assert not conflicts
                addresses = {}
                for old, raw in wide.items():
                    if narrow:
                        assert (raw & 8) == 0 and ((old >> 3) ^ (old >> 7) ^ (old >> 11)) & 1 == 0
                    slot = 8192+compress(old) if narrow else old
                    assert slot not in addresses
                    addresses[slot] = raw
                assert set(addresses) == (set(range(8192,12288)) if narrow else set(range(8192)))
                if narrow:
                    assert len({s & 4095 for s in wide}) == 2048
                if reference is not None:
                    assert reference == addresses
                reference = addresses
                for w in range(0, len(physical), 32):
                    warp = physical[w:w+32]
                    if stride == 256:
                        warp = [(i & 239) | ((i & 16)<<4) | ((i & 256)>>4) for i in warp]
                    root_reads(warp, stride, inverse, copied)
                    for digit in range(16):
                        request = []
                        for lane in warp:
                            row, col = divmod(lane, stride)
                            mask = (row%2)*8 if inverse else (row%4)*4
                            if stride == 256:
                                mask = 0
                            raw = (16*row+mask)*stride+col
                            src = raw ^ (raw>>4) ^ ((lane>>4)&16)
                            delta = digit*stride
                            delta ^= delta>>4
                            if narrow:
                                src = 8192 + (src & 2047) + ((lane & 256)<<3)
                                delta &= 2047
                            address = src ^ delta
                            assert addresses[address] == raw ^ (digit*stride)
                            request.append(address)
                        assert len({v%32 for v in request}) == 32
                        checks += 1
    assert checks == 1536
    typed = sum(len({(16*i+shift)//32 for i in range(35)}) for shift in (0, 8)) + 119
    assert typed == 155
    print("Conflict-free data groups, sector requests before and after", checks,
          sum(map(len,SLOTS))*typed, 40*typed)


def root_reads(lanes, stride, inverse, copied):
    n = 512//stride
    rows = [i//stride for i in lanes]
    prior = (n-2)//15
    mirror = [n-1-r for r in rows]
    bank_check([copied[8*(2+2*prior+n*inverse+r)] for r in rows], 8)
    for plane, indices in ((inverse,rows), (2+inverse,rows), (2+inverse,mirror),
                           (4+inverse,rows), (4+inverse,mirror), (6,rows), (6,mirror)):
        bank_check([copied[TWIN_OFFSET+16*(7*prior+n*plane+r)] for r in indices], 16)


def line_touches(rows):
    """Count line requests per warp and instruction before any reuse or merging."""
    counts = Counter(role for row in rows for action, _, (upper, _) in row
                     for role in (action, upper) if role in ("I", "F", "N"))
    total = Counter()
    for role, jobs in counts.items():
        narrow = role == "N"
        lanes = [p ^ ((p & 8)*53) for p in range(256)] if narrow else list(range(512))
        for col in ((16,24) if narrow else (0,16)):
            for outer in (True,False):
                words = set()
                for start in range(0,len(lanes),32):
                    warp = []
                    for u in lanes[start:start+32]:
                        lane = (u&239) | ((u&16)<<4) | ((u&256)>>4) if outer else u
                        warp.append(col + lane%16 + 32*(lane//16))
                    words.update(warp)
                    # All digit displacements are multiples of 128 bytes.
                    for size in (32,128):
                        touches = len({4*x//size for x in warp})
                        assert touches == (4 if narrow or size == 32 else 2)
                        if col == (16 if narrow else 0):
                            total[size] += jobs*16*touches
                width = 8 if narrow else 16
                assert words == {32*r+col+j for r in range(32) for j in range(width)}
    assert total == {32:11534336, 128:6287360}
    print("Column touches by line size", total)


MIDDLE = (1327, 2825, 61)
ENDS = (82636468, (1338+1249)*45056+57599860, (31+39)*45056+924775)
REFERENCE = ((233341003838, 494997912210, 13646252715),
             (247917308996, 522479004332, 14231817079))


def whole(cost, i):
    return 1583*cost + 1584*45056*MIDDLE[i] + ENDS[i]


def block_cost(row, prices, peak):
    blocks = []
    for action, _, (role, packet) in row:
        if role == "N":
            upper = 8*(prices["N"]+prices["idleN"])
        elif role == "C" and packet == 0:
            upper = prices["seed"]+15*prices["skip"]
        else:
            upper = 16*prices[role]
        blocks.append(16*prices[action]+upper)
    return 40*max(blocks) if peak else sum(blocks)


def costs(folder, trial):
    """Freeze S costs on actual roles and vary only their frequencies and block grouping."""
    from gfn_family_column_pairs_audit import EXPECTED, identify, paths, verify
    from gfn_family_wide_native import tally

    profiles, _, code, timing = verify(folder)
    assert all(profiles[k]["digest"] == v for k,v in EXPECTED.items())
    symbol, = [name for name in code if identify(name) == "S1"]
    lines, times = code[symbol], timing[symbol]
    routes, start = paths(lines)
    assert start == 115
    last = routes["F"][-1]
    table = re.findall(r"\{([\d, ]+)\}", (folder/"gfn_family_column.inc").read_text())
    current = []
    for row in zip(*(map(int, s.split(",")) for s in table), strict=True):
        if len(current) == 142:
            break
        current.append([(("idleI","F","I")[x & 3], (), ("C",x>>24) if x>>24 < 128
                         else ("idleC",None)) for x in row])
    assert len(current) == 142 and all(len(row) == 40 for row in current)
    setup = [*range(7), *range(42,51)]
    bank = list(range(7,18))*10 + list(range(18,22))*10 + list(range(22,25))*9
    bank += list(range(25,33))*8 + list(range(33,42))*2
    grid = [*range(53,62), *range(65,69), 109,110,114]*32 + list(range(69,103))
    for i, name in enumerate(("visits", "spacing", "waits")):
        def charge(path):
            return tally(path, times)[i]
        prices = {k:charge(path) for k,path in routes.items()}
        prices.update(N=prices["I"], idleN=prices["idleC"])
        def price(rows, peak):
            slots = 40 if rows is trial else 80
            banks = slots if peak or rows is trial else 78
            epochs = len(rows)
            cost = 1280*charge(setup)+banks*charge(bank)
            cost += (slots-banks)*10*charge(list(range(7,18)))
            cost += (epochs-1)*40*charge(grid)
            cost += 1280*(epochs*charge([51,52])+(epochs-1)*charge(list(range(last+1,last+9)))
                          +charge(list(range(last+1,last+4))))
            cost += sum(block_cost(row, prices, peak) for row in rows)
            return whole(cost, i)
        for peak in (False, True):
            old = price(current, peak)
            new = price(trial, peak)
            assert old == REFERENCE[peak][i], (i, old, REFERENCE[peak][i])
            if i == 0:
                assert new < old
            print(name, "peak" if peak else "aggregate", old, new, "saving %",
                  round(100*(old-new)/old,6), "per warp-epoch", (old-new)/(1583*40*32*130))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("control", type=Path)
    args = cli.parse_args()
    cells = dispatch()
    shared()
    line_touches(cells)
    costs(args.control, cells)
