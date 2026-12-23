"""Build and check the tile-major octet pipeline and its per-block dispatch."""

from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory
from unittest.mock import patch

import gfn_aligned_octet_wide as wide
import gfn_dither_columns_ptx as ptx
from gfn_aligned_octet_lru import TASKS, schedule
from gfn_aligned_octet_placement import BARRIER_US, PER_STEP_US, WORK
from gfn_aligned_octet_ring import (EXTRA, FiveField, KERNEL, ROOT, RUNTIME, SHUFFLE, STUB,
                                    UNIT, WARP, pack, prepare, ring, survivor_examples)
from gfn_five_sources import _replace
from gfn_ring_sustained_t4 import configuration


HEADER = "gfn_aligned_octet_dispatch.cuh"
TABLE = "gfn_aligned_octet_dispatch.inc"
REPORTS = r"""
struct ColumnSetup {
    unsigned *src, *dst;
    const ring::Bank* roots;
    unsigned action;
};
struct CarrySetup {
    unsigned* address;
    int row, tile;
};
"""

PROBES = REPORTS+r"""
extern "C" __global__ void new_column(ColumnSetup* out, unsigned* work,
                                       const ring::Bank* roots, unsigned epoch) {
    const auto word = ring::dispatch_words[blockIdx.x][epoch];
    const auto job = ring::decode(word,work,roots);
    *out = {job.address,job.address,job.bank,job.action};
}

extern "C" __global__ void new_carry(CarrySetup* out, unsigned* work, unsigned epoch) {
    const auto word = ring::dispatch_words[blockIdx.x][epoch];
    const int t = ring::carry_tile(word);
    *out = {work+t*ring::fields*ring::plane,ring::first_row(blockIdx.x),t};
}
"""
STEADY = REPORTS+r"""
extern "C" __global__ void old_inverse(ColumnSetup* out, unsigned* wide, unsigned* narrow,
                                        const ring::Bank* roots, unsigned epoch) {
    *out = {wide+epoch*ring::width,narrow+(epoch%3)*ring::fields*ring::plane,roots,2};
}

extern "C" __global__ void old_forward(ColumnSetup* out, unsigned* wide, unsigned* narrow,
                                        const ring::Bank* roots, unsigned epoch) {
    const unsigned t = epoch-2;
    *out = {narrow+(t%3)*ring::fields*ring::plane,wide+t*ring::width,roots,1};
}

extern "C" __global__ void old_carry(CarrySetup* out, unsigned* narrow, int row, unsigned epoch) {
    const unsigned t = epoch-1;
    *out = {narrow+(t%3)*ring::fields*ring::plane,row,int(t)};
}
"""


def table():
    """Build the static table from the independently clipped task trace."""
    waves, critical, slots = schedule(8, 2)
    assert len(waves) == 146 and critical == 235868
    rows = [[] for _ in range(40)]
    for (inv, reads, _), (_, _, fwd) in waves:
        tile = reads[-1]-TASKS-slots if reads else 255
        assert tile == 255 or 0 <= tile < 128
        jobs = [(j, 1) for j in fwd] + [(j, 2) for j in inv]
        for block, row in enumerate(rows):
            value = (tile if block >= 8 else 255) << 24
            if block < len(jobs):
                j, action = jobs[block]
                value |= (j//2 << 13) | (j%22//2 << 4) | (j%2 << 3) | action
            row.append(value)
    assert all(len(row) == 146 for row in rows)
    # The six unused words at the end of each aligned row default to zero.
    return "{\n"+",\n".join("{"+",".join(map(str, row))+"}" for row in rows)+"\n}\n"


def helpers(device):
    code, seed = wide.carry_helpers(True)
    seed = seed.replace("a.carry.", "state.")
    method = """
inline void seed_registers(const CarryStorage& state, S& edge_slope, S (&saved)[5]) {
    """+seed+"""
}
"""
    code = _replace(code, "} // namespace ring", method+"} // namespace ring")
    code = _replace(code, "constexpr int slots = 3;\n", "")
    code = _replace(code, "constexpr int scratch_words = slots*fields*plane;\n", "")
    if device:
        code = code.replace("\ninline ", "\n__device__ __forceinline__ ")
        code = _replace(code, "__syncthreads();", 'asm volatile("barrier.sync 2, 512;" ::: "memory");')
        code = pack(ring(1), 1).split("namespace ring {")[0]+code
    return code+f'\n#include <{HEADER}>\n'


def host(folder):
    """Run both arithmetic paths with the compiled decoder supplying their addresses."""
    code = wide.host_source(folder, True)
    (folder/"wide_carry.h").write_text(helpers(False))
    _, original_seed = wide.carry_helpers(True)
    code = _replace(code, original_seed, "seed_registers(a.carry,edge_slope,saved);")
    code = _replace(code, "            if (role>=blocks) {", """            const int id = role%blocks;
            const U word = dispatch_words[id][e];
            if (role>=blocks) {""")
    code = _replace(code, "                if (group>=0 && wave.tile>=0) {", """                const int tile = carry_tile(word);
                assert(tile == (group>=0 && wave.tile>=0 ? wave.tile : 255));
                if (tile<tiles) {
                    assert(first_row(id)==group*warps);
                    assert(first_row(id^1)!=group*warps);
                    assert(carry_tile(word^(1u<<24))!=wave.tile);""")
    code = _replace(code, "upper[group],group,wave.tile);", "upper[group],first_row(id)/warps,tile);")
    code = _replace(code, "            if (role>=f+int(wave.inverse.size())) continue;", """
            const auto job = decode(word,work.data(),table.data());
            if (role>=f+int(wave.inverse.size())) {
                assert(!job.action && decode(word|1u,work.data(),table.data()).action);
                continue;
            }""")
    code = _replace(code, "            const Ports task{addr,addr,inverse,false};", """
            auto agrees = [&](const Column& p) {
                return p.address==addr && p.bank==table.data()+field && p.action==(inverse?2u:1u);
            };
            assert(agrees(job));
            for (U mask : {8u,16u,3u,1u<<13,job.action})
                assert(!agrees(decode(word^mask,work.data(),table.data())));
            const Ports task{job.address,job.address,job.action==2,false};""")
    assert code.count("(task,table.data()+field,shared);") == 2
    code = code.replace("(task,table.data()+field,shared);", "(task,job.bank,shared);")
    binary = folder/"dispatch"
    run([*wide.floor.quartet.COMPILER, "-I", folder, "-I", ROOT, "-x", "c++", "-", "-o", binary],
        cwd=folder, input=code, text=True, check=True, timeout=45)
    run([binary], check=True, timeout=60)


def module(folder, unit, tiled):
    """Keep the exact compiler flags of the existing PTX checker and inspect declarations too."""
    def observe(*args, **kwargs):
        result = run(*args, **kwargs)
        constants = [line.split(" = ")[0] for line in result.stdout.splitlines()
                     if re.search(r"(?:^|\s)\.const\s", line)]
        if tiled:
            declaration, = constants
            assert ".align 32 .b8" in declaration and "dispatch_words" in declaration
            assert declaration.endswith("[24320]")
            print("Constant", declaration)
        else:
            assert not constants
        return result

    with patch.object(ptx, "run", observe):
        return list(ptx.kernel_bodies(folder, unit))


def static(folder, tiled, profiles):
    layout = folder/wide.LAYOUT
    if tiled:
        layout.write_text(wide.wide_layout(layout.read_text(), True))
    code = helpers(True) if tiled else pack(ring(1), 1)
    (folder/KERNEL).write_text(code)
    unit = UNIT.replace("unsigned*,unsigned*,", "unsigned*,") + PROBES if tiled else UNIT + STEADY
    setups = {}
    for name, body, ops in module(folder, unit, tiled):
        if name.startswith(("new_", "old_")):
            assert not ops["bra"]
            count = sum(n for op, n in ops.items() if not op.startswith(("ld.param", "st.global", "ret")))
            setups[name] = count
            print(name, count)
        if not name.startswith("_ZN4ring8pipelineILi"):
            continue
        a = int(name.split("ILi")[1][0])
        barriers = tuple(body.count(f"barrier.sync {k}, 512;") for k in (1, 2))
        print("Tile-major, A, virtual ops, named barriers, warp barriers, constant loads",
              tiled, a, sum(ops.values()), barriers, ops["bar.warp.sync"], ops["ld.const.b32"])
        assert ops["shfl.sync.idx.b32"] == 6 and ops["bar.warp.sync"] == 2
        if tiled:
            assert barriers == (2, 1) and ops["bar.sync"] == ops["ld.const.b32"] == 1
            assert ops["shfl.sync.bfly.b32"] == 16 and ops["st.global.b32"] == 43
            assert ops["ld.global.b32"] == 56 and ops["ld.global.v2.b32"] == 62
            assert ops["ld.shared.v4.b32"] == 3 and ops["st.shared.v4.b32"] == 6
            assert not any(".cs." in op for op in ops)
        variant = "tile" if tiled else "aligned"
        profiles[variant, a] = loop_profiles(body, variant)
    return setups


def baseline(folder, profiles):
    """Compile the original sustained cooperative V payload at both shifts."""
    for point in ("four", "one"):
        trial = configuration(point)
        for name, text in trial.payload().items():
            if name.endswith((".h", ".cuh")):
                (folder/name).write_text(text)
        flags = [flag for flag in trial.build("g++-13", False) if flag.startswith("-D")]
        checked = []
        for name, body, ops in ptx.kernel_bodies(folder, UNIT, *flags):
            if not name.startswith("_ZN4ring8pipelineILi"):
                continue
            a = int(name.split("ILi")[1][0])
            assert sum(ops.values()) == 4325
            values = loop_profiles(body, "baseline")
            assert profiles.setdefault(("baseline", a), values) == values
            checked.append(a)
        assert sorted(checked) == [1, 3]


def loop_profiles(body, variant):
    """Enumerate paths from the PTX epoch header through a complete back edge."""
    labels, code, headers = {}, [], []
    for raw in body.splitlines():
        line = raw.strip()
        if line.startswith("$"):
            labels[line.split(":")[0]] = len(code)
            if "Inner Loop Header" in line:
                headers.append(len(code))
        elif re.match(r"(?:@!?%p\d+\s+)?[a-z][\w.]+\b", line):
            code.append(line)
    start, = headers
    prefix = next(i+1 for i, s in enumerate(code) if "bra" in s)
    assert code[prefix-1].startswith("bra.uni") and labels[code[prefix-1].split()[-1][:-1]] == start
    assert code[-1] == "ret;" and code[start+3].startswith("bar.sync")
    # Epoch zero omits one grid stub. Every lane executes a single ret after its final epoch.
    roles = {"entry": prefix}
    todo = [(start, [])]
    idle, inverses, carrying = [], [], []
    while todo:
        pos, path = todo.pop()
        while not path or pos != start:
            line = code[pos]
            if line == "ret;":
                break
            path.append(pos)
            assert len(path) < len(code)
            pos += 1
            if "bra" in line:
                target = labels[line.split()[-1][:-1]]
                if line.startswith("@"):
                    todo.append((target, path.copy()))
                else:
                    pos = target
        else:
            # Use the grid-stub branch even for held and initial paths, then cancel the ret.
            if start+3 not in path:
                continue
            ops = [code[i].split()[0] for i in path]
            barriers = [j for j, op in enumerate(ops) if op in ("barrier.sync", "bar.sync")]
            stores = ops.count("st.global.b32")
            if stores == 16:
                assert len(barriers) == 2 and ops.count("shfl.sync.bfly.b32") == 8
                if ops.index("shfl.sync.bfly.b32") < barriers[1]:
                    roles["F"] = len(path)
                else:
                    inverses.append((path[barriers[1]], len(path)))
            elif stores == 11:
                carrying.append((len(barriers), path))
            else:
                assert not stores and len(barriers) == 1
                idle.append(len(path))

    # Regular carry is the unique path omitting the extra bootstrap barrier.
    boundary = min(n for n, _ in carrying)
    roles["C"], = [len(path) for n, path in carrying if n == boundary]
    seeds = [path for n, path in carrying if n == boundary+1]
    # Warp zero executes the bootstrap work. Bound its issued sites by union
    # over odd, even and wrap arms. The other 15 warps skip the lane-pair work.
    skip = min(map(len, seeds))
    first = len(set().union(*seeds))
    roles["B"] = (15*skip+first)/16
    if variant == "tile":
        (_, roles["I"]), = inverses
        roles["idleC"], roles["idleI"] = sorted(idle)
    else:
        # The ordinary inverse takes the first branch (epoch below 127,
        # block below 22). The second branch inverts the held tile.
        (_, roles["I"]), (_, roles["H"]) = sorted(inverses)
        roles["idle0"], roles["idleC"], roles["idleI"] = sorted(idle)
    print(variant, "paths", roles, "bootstrap idle/warp-zero", skip, first)
    return roles


def arrangements():
    """Resolve off-diagonal pair counts from singles and diagonal pairs."""
    for singles in (0, 2, 4):
        for i in range(singles+1):
            for f in range(singles-i+1):
                c = singles-i-f
                for ii in range((22-i)//2+1):
                    for ff in range((22-f)//2+1):
                        for cc in range((32-c)//2+1):
                            a, b, d = 22-i-2*ii, 22-f-2*ff, 32-c-2*cc
                            total = (a+b+d)//2
                            if max(a, b, d) <= total:
                                yield (ii, ff, cc, total-d, total-b, total-a, i, f, c)


def fixed_paths(p, pairs):
    i, f, c = p["I"], p["F"], p["C"]
    a = p["idleI"]

    def epoch(x, y, z):
        loads = (2*x, 2*y, 2*z, x+y, x+z, y+z, x, y, z)
        return max(v for v, n in zip(loads, pairs, strict=True) if n)

    return (2*p["entry"] + epoch(i, p["H"], p["idle0"]) + epoch(i, a, p["B"])
            + 125*epoch(i, f, c) + 2*epoch(a, f, c) + epoch(a, f, p["idleC"]))


def tile_paths(p):
    # At the first carry in each run the forward count is zero or two.
    # Other carries have >8 forwards, two gaps have only inverses, and
    # sixteen non-carry epochs have both types or forwards only.
    assert p["F"] > p["I"] > p["idleI"] and p["I"]+p["C"] > p["F"]+p["idleC"]
    return (2*p["entry"]+2*(p["I"]+p["idleC"])+16*(p["F"]+p["idleC"])
            +16*p["I"]+112*p["F"]+127*p["C"]+p["B"])


def costs(profiles):
    fixed = (4, 0, 0, 0, 10, 22, 4, 0, 0)
    choices = list(arrangements())
    assert fixed in choices and len(choices) == 20952
    print("Legal pair-count vectors", len(choices))
    for a in (1, 3):
        trial = tile_paths(profiles["tile", a])
        print("Multiplier, trial H", a, trial)
        for variant in ("baseline", "aligned"):
            p = profiles[variant, a]
            values = [(fixed_paths(p, choice), choice) for choice in choices]
            assert fixed_paths(p, fixed) == min(values)[0]
            assert max(v for v, pairs in values if sum(pairs[-3:]) == 4) == max(values)[0]
            if variant == "baseline":
                for mode in ("FF", "IF", "other"):
                    group = [v for v, z in values if ("FF" if z[1] else "IF" if z[3] else "other") == mode]
                    print(mode, len(group), min(group), max(group))
                    fee = 16*BARRIER_US + PER_STEP_US*.02382*32/31 + 3.2768*17.70487
                    for h in (min(group), max(group)):
                        assert (PER_STEP_US*(h-trial)*20480/WORK > fee) == (mode == "FF")
            for label, (control, pairs) in (("selected", (fixed_paths(p, fixed), fixed)),
                                            ("min", min(values)), ("max", max(values))):
                gain = PER_STEP_US*(control-trial)*20480/WORK-16*BARRIER_US
                net = gain-PER_STEP_US*.02382*32/31
                margins = [net-3.2768*17.70487*v for v in (1, .25)]
                print(variant, label, pairs, "H", control, "gain and margins",
                      *(round(x, 6) for x in (gain, *margins)))


def check(folder):
    group, denominator = next(survivor_examples())
    plans = [FiveField(group, denominator, a) for a in (1, 3)]
    assert 1000*(1 << (21+2*(31+120))) < 495*plans[0].q
    prepare(folder, plans, True)
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE)
    (folder/"cooperative_groups.h").write_text(STUB)
    (folder/TABLE).write_text(table())
    profiles = {}
    old = static(folder, False, profiles)
    new = static(folder, True, profiles)
    assert old.keys() == {"old_inverse", "old_forward", "old_carry"}
    assert new.keys() == {"new_column", "new_carry"}
    debit = sum(new.values())*146*PER_STEP_US*40*512/WORK
    print("Full setup debit, remaining us", debit, 158.406-debit)
    host(folder)
    baseline(folder, profiles)
    costs(profiles)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
