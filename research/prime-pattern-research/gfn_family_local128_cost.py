"""Request and storage bounds for the local 128-row replay. No timing model."""

from gfn_discovery_middle_sectors import roots
from gfn_discovery_resident_cost import data_costs
from gfn_family_local128_check import ARENA, BLOCKS, EDGE, FIELDS, N, ROWS, side

MIB = 1 << 20
WARPS = N * FIELDS // (16 * 32)
STEPS = 1584


def root_slot(field, node):
    """Two 8-byte banks of eight roots per line, one bank for the last field."""
    first = field // 2 * 2
    width = min(2, FIELDS-first)
    if node < 16:
        line, component = divmod(node, 8)
    else:
        span = 1 << (node.bit_length()-1)
        children = span // 16
        prefix, child = divmod(node-span, children)
        half, row = divmod(prefix, 8)
        line = 2*children + 2*child + half
        component = row ^ (7*half)
    return ROWS*first + 8*(line*width + field%2) + component


def check_roots():
    assert sorted(root_slot(f, i) for f in range(FIELDS) for i in range(ROWS)) == list(range(FIELDS*ROWS))
    # A 64-bit warp request issues in 16-lane groups. Repeated reads broadcast.
    groups = 0
    for width in (2, 8):
        for start in range(0, 8*width*FIELDS, 16):
            for inverse in (False, True):
                if width == 2 and not inverse:
                    continue
                for depth in range(7):
                    span = 1 << depth
                    for reg in range(span if depth < 4 else span//8):
                        slots = set()
                        for thread in range(start, start+16):
                            f, lane = divmod(thread, 8*width)
                            p = reg
                            if depth >= 4:
                                half, child = divmod(reg, span//16)
                                p = (8*half+lane//width)*(span//16)+child
                            natural = not depth or (p&1 if inverse else not p&2)
                            node = span+p if natural else 2*span-1-p
                            slots.add(root_slot(f, node))
                        assert len({s%16 for s in slots}) == len(slots)
                        groups += 1
    size = FIELDS*ROWS*8
    shared = 4*(ARENA+EDGE) + size
    assert shared == 59904
    print("Exterior shared bytes, 64-bit root groups checked", shared, groups)
    return BLOCKS*size


def check_conversion():
    """A block covers four rows spaced by 32 and 32 consecutive columns."""
    slots = set()
    for warp in range(4):
        inputs, outputs, packed = set(), set(), set()
        for lane in range(32):
            inputs.add(32*warp+(lane ^ (8*warp)))
            g, within = divmod(lane, 8)
            col = 8*warp + within
            outputs.add(32*g+(col ^ (8*g)))
            packed.add(side(32*g*16384+col))
        assert len({a%32 for a in inputs}) == len({a%32 for a in outputs}) == 32
        assert not slots.intersection(outputs)
        slots.update(outputs)
        assert packed == set(range(1024*warp, 1024*warp+32))
    assert slots == set(range(128))
    return 2*N*(2+1+1)


def requests(base, indices, reuse):
    forward, backward = (
        list(zip(*(roots(base, i, inv) for i in indices), strict=True))
        for inv in (False, True)
    )
    # The last two sites are the common direct and mirrored twin loads.
    assert forward[-2:] == backward[-2:]
    sites = forward + (backward[:-2] if reuse else backward)
    return sum(len({addr//32 for addr in site}) for site in sites)


def middle(reuse, local):
    counts = set()
    stride = 4 if local else 1
    for start in range(0, 512, stride):
        outer = requests(512, range(start, start+stride), reuse)
        for i in range(16*start, 16*(start+stride), 2):
            inner = requests(8192, [i, i+1], reuse)
            counts.add((outer, inner))
    assert len(counts) == 1
    outer, inner = counts.pop()
    # Three deep planes, header, unit. Assume a single and a packed twin
    # for d7 and d8 in each direction, aligned and uniform across a warp.
    sectors = outer + inner + 3*4 + 2 + 4*local
    expected = {(True, True): 60, (True, False): 66, (False, True): 42, (False, False): 46}
    assert sectors == expected[local, reuse]
    return WARPS*32*sectors


def report():
    assert WARPS == 45056
    base, _, _ = data_costs()
    boundary = sum(base.values()) - base["roots"] + 12090*32
    assert boundary == 538.21875*MIB + 12090*32
    local = int(187.875*MIB) + check_roots()
    conversion = check_conversion()
    image = 2*FIELDS*N*4
    control = image + middle(True, False)
    print("Boundary MiB B and local, conversion per interval", boundary/MIB, local/MIB, conversion/MIB)
    print("Prior W local load and store MiB", WARPS*32*16/MIB)
    for reuse in (False, True):
        new = image + middle(reuse, True)
        savings = (boundary-local)*(STEPS-1) + (control-new)*STEPS - conversion
        subtotal = boundary*(STEPS-1) + control*STEPS
        print("Reuse, internal step MiB B and local, interval saving % of modeled requests",
              reuse, (boundary+control)/MIB, (local+new)/MIB, 100*savings/subtotal)
        for spill in (0, 16, 236):
            margin = savings/(STEPS*MIB) - WARPS*32*spill/MIB
            print("Local bytes per middle thread, MiB margin per step", spill, margin)
        print("Break-even local bytes per middle thread", savings/(STEPS*32*WARPS))
    for name, total, per_warp in (("visits", 230414886974, 1286), ("spacing", 489359784594, 2746)):
        other = total - STEPS*WARPS*per_warp
        print("With 10% less nonmiddle work, extra", name, "allowed per warp", other/(10*STEPS*WARPS))
    for count in (513722973707856, 520787047795344):
        years = count*5.269105334318e-5 / (365.25*86400)
        print("Conditional T4 years per 1% mixed time saving before cost changes", years)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    report()
