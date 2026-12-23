"""Matched retimed full-loop PTX and host arithmetic for the scaled seven-word carry."""

from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_aligned_octet_dispatch as dispatch
import gfn_aligned_octet_seam as seam
import gfn_aligned_octet_tile_price as pricing
import gfn_discovery_direct_price as campaign
from gfn_aligned_octet_ring import (EXTRA, KERNEL, ROOT, RUNTIME, SHUFFLE, STUB, UNIT, WARP,
                                   FiveField, prepare)
from gfn_discovery_direct_gain import FIXED, HIGH, LOW, Plan, R, center
from gfn_discovery_direct_short import ShortPlan
from gfn_dither_device import initializer, row
from gfn_five_sources import _replace


# The original denominator selection and survivor enumeration can be replayed
# with the first two results of gfn_aligned_octet_kernel.survivor_examples().
CASES = {
    LOW: ((1138753537, 1127219201, 919601153, 951582721, 839385089), 1152978726456131584),
    HIGH: ((1158676481, 1051721729, 976224257, 1133510657, 842530817), 1152973057099300864),
}
RING = "gfn_discovery_direct_ring.cuh"
CARRY = "gfn_discovery_direct_carry.cuh"
PLAN = "gfn_discovery_direct_plan.h"


def parameters(p, group):
    """Permute all variable input columns and output rows to the grid order."""
    fields = group + FIXED
    order = [p.primes.index(q) for q in fields]
    assert sorted(order) == list(range(11)) and order[5:] == list(range(5, 11))
    scaled = isinstance(p, ShortPlan)
    inputs = [0]*11 if scaled else [p.inputs[i] for i in order]
    corrections = p.mask if scaled else (False,)*6
    folded = [f"{w*(2-q)%R}u" for w, q in zip(inputs, fields, strict=True)]
    radix = [center(p.radix, q) for q in FIXED]
    first = [row([r[i] for i in order[:5]], 4) for r in p.rows]
    outputs = [row(p.outputs[i], 8) for i in order[:5]]
    outputs += [row([h, prev, v], 2) for v, h, prev in p.outputs[5:]]
    lines = [initializer(x) for x in (fields, inputs, folded)]
    lines += [int(scaled), initializer(map(int, corrections)), initializer(radix), initializer(first)]
    lines += [row(p.hi, 6), row(p.lo, 6), p.recip, p.whole, p.frac, initializer(outputs)]
    return f"""template<>
DIRECT_STEP constexpr Plan parameters<{p.a}>() {{
    return {initializer(lines)};
}}
"""


def table():
    trace = seam.move(seam.work.make_plan(10, True)[0])
    assert all(seam.score(trace, a)[1] == 142 for a in (1, 3))
    rows = [[] for _ in range(40)]
    for inverse, carry, forward in trace:
        if not (inverse or carry or forward):
            continue
        tile = carry[0]//22 if carry else 255
        jobs = [(j, 1) for j in forward]+[(j, 2) for j in inverse]
        for b, words in enumerate(rows):
            word = (tile if b >= 8 else 255) << 24
            if b < len(jobs):
                j, action = jobs[b]
                word |= (j//2 << 13) | (j%22//2 << 4) | (j%2 << 3) | action
                assert (word & 0x00ffe008)*2 == (j//2)*16384+(j%2)*16
                assert (word >> 4) & 15 == j%22//2 and word & 3 == action
            words.append(word)
    for b, words in enumerate(rows):
        active = [w >> 24 for w in words if w >> 24 != 255]
        assert len(words) == 142 and active == (list(range(128)) if b >= 8 else [])
    return initializer(initializer(words) for words in rows)


def header(trial):
    code = (ROOT/dispatch.HEADER).read_text()
    code = _replace(code, "epochs = 146", "epochs = 142")
    if trial:
        code = _replace(code, "sizeof(CarryStorage)==25856", "sizeof(CarryStorage)==12736")
        code = _replace(code, "    S saved[5] = {};\n", "")
        code = _replace(code, """initialize<A>(work,draws,a.carry,first);
                    seed_registers(a.carry,edge_slope,saved);""",
                        "initialize<A>(work,draws,a.carry,first,edge_slope);")
        code = _replace(code, "first,t,edge_slope,saved);", "first,t,edge_slope);")
    return code


def compile_paths(folder, trial):
    (folder/dispatch.HEADER).write_text(header(trial))
    source = f'#include <{RING}>\n#include <{dispatch.HEADER}>\n' if trial else dispatch.helpers(True)
    (folder/KERNEL).write_text(source)
    unit = UNIT.replace("unsigned*,unsigned*,", "unsigned*,")
    profiles = {}
    for name, body, ops in dispatch.module(folder, unit, True):
        if not name.startswith("_ZN4ring8pipelineILi"):
            continue
        a = int(name.split("ILi")[1][0])
        assert body.count("barrier.sync 1, 512;") == 2
        assert body.count("barrier.sync 2, 512;") == 1
        assert ops["bar.sync"] == ops["ld.const.b32"] == 1
        assert ops["st.global.b32"] == 43 and ops["shfl.sync.bfly.b32"] == 16
        assert ops["bar.warp.sync"] == (1 if trial else 2)
        assert ops["shfl.sync.idx.b32"] == (7 if trial else 6)
        assert ops["ld.shared.v4.b32"] == (1 if trial else 3)
        assert ops["st.shared.v4.b32"] == (2 if trial else 6)
        if trial:
            assert ops["ld.shared.v2.b32"] == 1 and ops["st.shared.v2.b32"] == 2
        print("Trial, multiplier, PTX", trial, a, sum(ops.values()))
        profiles[a] = dispatch.loop_profiles(body, "tile")
        if not trial:
            assert profiles[a] == pricing.paths(a)
    assert profiles.keys() == {1, 3}
    return profiles


def setup(folder, s):
    group, denominator = CASES[s]
    assert prod(group) == s
    prepare(folder, [FiveField(group, denominator, a) for a in (1, 3)], True)
    layout = folder/dispatch.wide.LAYOUT
    layout.write_text(dispatch.wide.wide_layout(layout.read_text(), True))
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE)
    (folder/"cooperative_groups.h").write_text(STUB)
    (folder/dispatch.TABLE).write_text(table())
    return layout.read_text()


def configure(folder, s, layout, arm):
    if arm == "direct":
        plans = [Plan(s, a, raw=True) for a in (1, 3)]
    else:
        assert arm in ("three", "raw", "shift")
        plans = [ShortPlan(s, a, raw=arm != "three") for a in (1, 3)]
        correction = "oriented::center(sum,q)"
        if arm == "shift":
            correction = "S(U(sum)-U(((sum>>29)+1)>>1)*U(q))"
        layout = _replace(layout, "Last ? oriented::reduce(sum,q)", "Last ? "+correction)
    (folder/dispatch.wide.LAYOUT).write_text(layout)
    (folder/PLAN).write_text("".join(parameters(p, CASES[s][0]) for p in plans))
    return plans


def study():
    profiles = {}
    for s in CASES:
        print("Grid endpoint", s)
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            layout = setup(folder, s)
            compile_paths(folder, False)
            for arm in ("direct", "three", "raw", "shift"):
                print("Arm", arm)
                configure(folder, s, layout, arm)
                trial = compile_paths(folder, True)
                assert profiles.setdefault(arm, trial) == trial
    for arm, trial in profiles.items():
        print("Price panel", arm)
        campaign.study(trial)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    study()
