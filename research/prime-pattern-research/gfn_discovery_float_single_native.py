"""Validate the two integer / one binary32 T4 block and price its overlap requirement."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

from gfn_discovery_direct_paths import target, visit
from gfn_discovery_float_front_floor import BOOT16, VECTORS, certificate, common, control
from gfn_discovery_float_group import grouped
from gfn_discovery_float_native import boundary, listing, packed_epochs, prices, resources, work
from gfn_discovery_float_single import manifest, ownership, sources
from gfn_skip_counts import opcode


def audit(folder):
    data = sources()
    assert manifest(data) == "bb138494043c9faa99c836f7b849599a58697c8cc69448cc6658aa220599e236"
    assert all((folder/name).read_text() == source for name, source in data.items())
    image = (folder/"square.cubin").read_bytes()
    assert sha256(image).hexdigest() == "25447bcde52673343079e20ba6e8a6554061b7c1ad4af314c49bf6b3c813af57"
    kernels, _ = listing(folder, 4)
    vectors = {}
    for name, code in kernels.items():
        regs, stack, shared = resources(folder, name)
        assert regs == 80 and stack == 0
        if "balanced" not in name:
            assert shared == 17408
            if "6middle" in name:
                assert tuple(work(code[:code.index("EXIT")+1])) == VECTORS["M"]
            continue
        assert shared == 0 and 768*regs <= 65536 and 16384+2*17408 == 51200
        size = "small" if "Lb1" in name else "large"
        assert code[2].startswith("ISETP.GE.AND P0, PT,") and "0x100" in code[2]
        assert code[3].startswith("@!P0 BRA ") and code.count("EXIT") == 2
        split = target(code[3])
        paths = []
        for role, start, stop in (("integer", 4, split-1), ("FP", split, code.index("EXIT", split))):
            assert code[stop] == "EXIT"
            body = code[:4]+[code[i] for i in visit(code, start, stop, [])]+[code[stop]]
            ops = Counter(map(opcode, body))
            assert ops["BRA.CONV"] == ops["BAR.SYNC"] == 2
            assert not any(s.startswith(("LDL", "STL")) for s in ops)
            barriers = [line for line in body if opcode(line) == "BAR.SYNC"]
            if role == "FP":
                assert barriers == ["BAR.SYNC 0x1, 0x100"]*2
                assert ops["STS.64"] == ops["LDS.U.64"] == 8
                assert ops["LDG.E.S8.SYS"] == ops["LDG.E.U16.SYS"] == 16
                assert ops["STG.E.U8.SYS"] == ops["STG.E.U16.SYS"] == 16
            else:
                assert all(b.startswith("BAR.SYNC R") and b.endswith(", 0x100") for b in barriers)
                assert ops["STS.128"] == ops["LDS.U.128"] == 8 and ops["STG.E.SYS"] == 16
            paths.append(tuple(map(int, work(body))))
            print(size, role, "visits, FP, integer, wide", *paths[-1])
        vectors[size] = tuple(2*x+y for x, y in zip(*paths, strict=True))
    assert vectors.keys() == {"small", "large"}
    return vectors


def pressure(vector, t, overlap):
    visits, fp, integer, wide = vector
    charged = integer+t*wide
    return max(Q(visits, 2), fp+charged-overlap*min(fp, charged))


def boundary_shapes(epochs):
    """Each active epoch has 32 identical carries. Only assignment to columns varies."""
    shapes = Counter()
    for columns, carries in epochs:
        roles = Counter(carries)
        del roles["idleC"]
        assert len(roles) <= 1 and sum(roles.values()) in (0, 32)
        shapes[tuple(sorted(columns)), next(iter(roles), "idleC")] += 1
    return shapes


def crossing(gap):
    """Interpolate on a narrow interval, then check equality exactly."""
    lo, hi = Q(0), Q(1)
    assert gap(lo) > 0
    if gap(hi) >= 0:
        return None
    for _ in range(16):
        mid = (lo+hi)/2
        if gap(mid) > 0:
            lo = mid
        else:
            hi = mid
    root = lo + (hi-lo)*gap(lo)/(gap(lo)-gap(hi))
    assert lo <= root <= hi and gap(root) == 0
    return root


def price(vectors, t, epochs):
    import numpy as np

    shapes = boundary_shapes(epochs)
    role = dict(VECTORS, B=tuple(Q(x, 16) for x in BOOT16))
    table = prices({k: np.array(v, dtype=float) for k, v in role.items()}, 1+t)
    base, middle = control(Q(t))
    total = base+middle
    floor = certificate(Q(t))

    def front(a):
        cost = common(len(epochs))
        slots = {(col, carry): pressure(tuple(x+y for x,y in zip(role[col],role[carry])), t, a)
                 for col in ("I","F","SI","SF","LI","LF","idleI") for carry in ("C","B","idleC")}
        for (columns, carry), count in shapes.items():
            # Cover all idle costs and choose 32 cheapest active slots.
            idle = max(slots[x, "idleC"] for x in columns)
            active = sorted(slots[x, carry] for x in columns)[31]
            cost += count*max(idle, active)
        return cost

    def stage(a):
        # Each of two 1,024-block launches costs 26 whole blocks in 16-warp units.
        return 13*sum(pressure(v, t, a) for v in vectors.values())

    print("Wide weight, K boundary, K middle, packed floor", 1+t, base, middle, floor)
    for a in (Q(1), Q(98,100), Q(9,10), Q(43033407,100000000)):
        cost, rows = front(a), stage(a)
        other = boundary(epochs, table, float(a)) + float(common(len(epochs)))
        assert abs(other-float(cost)) < 1e-7 and cost >= floor
        print("Overlap, front, stage, middle saving %, step saving %", float(a),
              float(cost), float(rows), round(float(100*(1-rows/middle)), 6),
              round(float(100*(1-(cost+rows)/total)), 6))
    for label, allowance in (("grouped", front), ("optimistic", lambda _: floor)):
        root = crossing(lambda a: allowance(a)+stage(a)-total)
        print(label, "overlap needed to tie", root, float(root) if root is not None else "unreachable")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source and native checks")
    args = ArgumentParser(description=__doc__)
    args.add_argument("folder", type=Path)
    ownership()
    vectors = audit(args.parse_args().folder)
    schedule = packed_epochs(grouped)
    for t in (0, 1):
        price(vectors, t, schedule)
