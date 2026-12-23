"""Scaled and unscaled 40-block placements using the archived 512-lane path prices."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path

# Paths from gfn_skip_scale_sass.audit. Prices include dispatch and bootstrap separately.
# Order is middle, total ring, (carry, forward S/T, held, regular inverse),
# (forward/held/inverse dispatch), bootstrap warp, shared prefix, ordinary exit.
WINGS = {
    (1, False): (65421312, 101466432, (644, 623, 623, 640, 656), (15, 13, 10), 427, 5, 163641204),
    (3, False): (65421312, 101663136, (647, 623, 623, 640, 656), (15, 13, 10), 430, 5, 163839372),
    (1, True): (65421312, 109437248, (657, 702, 702, 719, 735), (15, 13, 10), 427, 5, 163641204),
    (3, True): (65421312, 109568416, (659, 702, 702, 719, 735), (15, 13, 10), 430, 5, 163839372),
}
SCALED = {}
for multiplier in (1, 3):
    SCALED[multiplier, False] = (66891776, 97000864, (536, 688, 662, 650, 665), (13, 11, 8), 219, 5, 158038725)
    SCALED[multiplier, True] = (66891776, 101436832, (548, 769, 743, 650, 665), (13, 11, 8), 219, 5, 158038725)


def native(root):
    import gfn_skip_scale_sass as sass

    sass.check_files(root)
    for point in ("one", "four"):
        for arm, reference in (("wings", WINGS), ("scaled", SCALED)):
            with redirect_stdout(None):
                profiles, exits = sass.audit(root/f"{arm}_{point}", arm == "scaled")
            for (a, helper), (middle, parts) in profiles.items():
                assert reference[a, helper] == (middle, *parts, exits[a])
    print("Archived full-block prices confirmed at both radices")


def lanes(narrow, skew):
    """Trace both sides of both shared transposes and both external address paths."""
    count = 256 if narrow else 512
    virtual = [((u & 119) | ((u & 8) << 4) | ((u & 128) << 1)) if narrow else u for u in range(count)]
    assert sorted(virtual) == [i for i in range(512) if not narrow or not i & 8]
    assert all(virtual[u ^ 16] == lane ^ 16 for u, lane in enumerate(virtual))

    def slot(word):
        return word ^ (word >> 4) ^ ((word >> 8) & (24 if skew else 16))

    bad = 0
    for forward in (False, True):
        for stride in (256, 16):
            words = {}
            for start in range(0, count, 32):
                for reg in range(16):
                    sectors = set()
                    banks = set()
                    for lane in virtual[start:start+32]:
                        logical = lane
                        mask = flip = 0
                        if stride == 256:
                            logical = (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4)
                            flip = (2 if forward else 5)*(logical//256)
                        else:
                            j = lane//16
                            mask = 4*((j & 3) ^ ((j >> 3) & 2)) if forward else 8*(j & 1)
                        row = logical//16 + 32*(reg ^ flip)
                        # Both global pitches, 4096 and 32, are sector-aligned.
                        sectors.add((row, (lane % 16)//8))
                        raw = (16*(logical//stride)+mask)*stride + logical % stride
                        addr = slot(raw) ^ slot(reg*stride)
                        assert 0 <= addr < 8192 and addr not in words
                        assert addr == slot(raw ^ (reg*stride))
                        words[addr] = (lane, reg)
                        banks.add(addr % 32)
                    assert len(sectors) == 4
                    bad += len(banks) != 32
            if stride == 256:
                outer = words
            else:
                for addr, (lane, reg) in outer.items():
                    h = (lane >> 4) & 1
                    t = (lane >> 4 & 14) | (lane >> 8)
                    inner = 16*(16*h+reg) + lane % 16
                    offset = 8*h ^ 4*(reg % 4) if forward else 8*(reg % 2)
                    assert words[addr] == (inner, t ^ offset)
    return bad


def schedule():
    """One full piece below, one carry or one narrow forward above."""
    tasks = []
    for block in range(40):
        if block < 22:
            tasks.append(("inverse", block//2, 16*(block % 2), 16))
        elif block < 32:
            tasks.append(("forward", 6+(block-22)//2, 16*(block % 2), 16))
        else:
            tasks.append(("forward", (block-32)//2, 16*(block % 2), 16))
            tasks.append(("forward", 4+(block-32)//4, 8*(block % 4), 8))
    addresses = {}
    for epoch in range(130):
        seen = set()
        for kind, field, start, size in tasks:
            if kind == "inverse" and epoch >= 127 or kind == "forward" and epoch == 1:
                continue
            tile = epoch if kind == "inverse" else (127 if epoch == 0 else epoch-2)
            phase = "inverse" if epoch == 0 else kind
            for col in range(start, start+size):
                address = (phase, tile, field, col)
                assert address not in addresses
                addresses[address] = epoch
                if tile != 127 or phase != "inverse":
                    slot = (tile % 3, field, col)
                    assert slot not in seen
                    seen.add(slot)
        if 1 <= epoch <= 128:
            assert not any(slot == (epoch-1) % 3 for slot, _, _ in seen)
    for tile in range(128):
        for field in range(11):
            for col in range(32):
                assert addresses["inverse", tile, field, col] == (tile if tile < 127 else 0)
                assert addresses["forward", tile, field, col] == tile+2
    assert len(addresses) == 2*128*11*32
    print("Full and narrow column assignments", len(addresses))


def packed(profile, legacy=False, scheduler=False):
    """SM peak charging all 32 warps the existing common controls at every epoch."""
    middle, _, (carry, large, small, held, inverse), (fx, hx, ix), boot, init, _ = profile
    if scheduler:
        # One scheduler processes the first warp. Charge its whole bootstrap
        # to all four when using the maximum scheduler rather than the SM sum.
        boot *= 4
    phases = [(1, inverse+ix, held+hx, held+hx, 0),
              (1, inverse+ix, fx, fx, 16*(carry+init)+boot),
              (125, inverse+ix, large+fx, small+fx, 16*carry),
              (2, fx, large+fx, small+fx, 16*carry),
              (1, fx, large+fx, small+fx, 0)]
    peaks = []
    for phase, (repeat, inv, s, t, c) in enumerate(phases):
        if legacy:
            # Older split: 20 I+C, 12 S+C, 4 T+I/2, 4 T+T/2.
            peak = max(16*max(inv, s)+c, 16*t+8*max(inv, t))
        else:
            # New split: 22 I+C, 10 T+C, 8 S+S/2.
            peak = max(16*max(inv, t)+c, 24*s)
        peaks.extend([peak+32*(3+int(phase == 0))]*repeat)
    assert len(peaks) == 130
    return middle+40*sum(peaks)


def optimum(profile, scaled):
    """Sharp steady per-scheduler lower bound for arbitrary 8-column packing."""
    middle, total, (c, s, t, _, i), (fx, _, ix), _, _, _ = profile
    i, s, t, c = i+ix+3, s+fx+3, t+fx+3, c+3
    # Each 8-column packet consumes two warp slots on each of four schedulers.
    # Round carry slots up independently within each SM. If no scheduler
    # holds its eight warps, at least four slots are idle on that SM.
    if scaled:
        target = 4*i+4*c
        assert c < i <= t < s
        # Below target all full SMs use at most one packet and others at most three.
        assert 24+16*3 < 88 and 8*i > target
        # Multiplicity, inverse, S forward, T forward, carry warps per scheduler.
        plan = [(22, 2, 0, 0, 4), (8, 0, 3, 0, 1), (2, 0, 0, 3, 1),
                (6, 0, 0, 2, 3), (2, 0, 0, 1, 6)]
    else:
        target = 2*t+6*c
        assert t == s < c < i
        # Below target every full SM needs at least two forward packets.
        assert 24*2 > 44
        plan = [(14, 3, 0, 0, 1), (1, 2, 0, 0, 3), (1, 0, 2, 0, 3),
                (11, 0, 2, 0, 4), (7, 0, 0, 2, 4), (6, 0, 0, 1, 6)]
    assert sum(row[0] for row in plan) == 40
    assert [sum(row[0]*row[j] for row in plan) for j in range(1,5)] == [44, 24, 20, 128]
    assert all(2*(a+b+d)+e <= 8 for _, a, b, d, e in plan)
    assert max(2*(i*a+s*b+t*d)+c*e for _, a, b, d, e in plan) == target
    steady = 8*(44*i+24*s+20*t)+512*c
    # Give the control perfect balance in every nonsteady epoch.
    return target, middle+total+125*(160*target-steady)


def interval(arm, bits, *, helper=False, legacy=False, optimistic=False, scheduler=False):
    total = arm[bits[-1], False][-1]
    for a in (1, 3):
        profile = arm[a, helper]
        cost = optimum(profile, arm is SCALED)[1] if optimistic else packed(profile, legacy, scheduler)
        total += bits[:-1].count(a)*cost
    return total


def comparison():
    assert lanes(False, False) == lanes(False, True) == lanes(True, True) == 0
    assert lanes(True, False) == 256
    schedule()
    for name, arm in (("wings", WINGS), ("scaled", SCALED)):
        for a in (1, 3):
            current = arm[a, False]
            print(name, a, "steady floor, packed internal, helper internal, archived split geometry",
                  optimum(current, arm is SCALED)[0], packed(current), packed(arm[a, True]), packed(current, True))
    print("Interval, wings, scaled, scheduler scaled, scheduler wings floor, gain %, vs floor %, vs former split %, helpers %, adverse %, extra uniform sites")
    for name, bits in (("one", [1]*800+[3]*784), ("four", [3]*796+[1]*788), ("plain", [1]*1537)):
        before = interval(WINGS,bits)
        after = interval(SCALED,bits)
        scheduler = interval(SCALED,bits,scheduler=True)
        floor = interval(WINGS,bits,optimistic=True)
        legacy = interval(SCALED,bits,legacy=True)
        old_alt = interval(WINGS,bits,helper=True)
        new_alt = interval(SCALED,bits,helper=True)
        assert after < scheduler < floor <= before
        margin = (floor-scheduler)/((len(bits)-1)*130*40*32)
        print(name, before, after, scheduler, floor,
              *(round(100*(x-y)/x, 7) for x,y in
                ((before, after), (floor, scheduler), (legacy, after), (old_alt, new_alt), (before, new_alt))),
              round(margin, 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable schedule checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--compiled", type=Path)
    args = cli.parse_args()
    if args.compiled:
        native(args.compiled)
    comparison()
