"""Exhaustive address checks, virtual device compilation and a full host split-ring replay."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
import gfn_ring_duplex as replay
import gfn_ring_split_t4 as split
from gfn_ring_stream_preflight import HOST
from gfn_warp_replay import source_manifest


def placement(carry_cost):
    """Minimize peak scheduler work over all 40-SM assignments of eight-column packets."""
    # A carry warp can take any spare slot. For a given set of column
    # packets the least-loaded scheduler takes the next carry warp.
    costs = {(i, f, c): 2*i*1022+2*f*1039+c*carry_cost
             for i in range(5) for f in range(5-i) for c in range(9-2*(i+f))}

    def capacity(target):
        choices = {}
        for (i, f, c), weight in costs.items():
            if weight <= target:
                choices[i, f] = 4*c
        # Each occupied state retains the largest possible carry capacity.
        states = {(0, 0): 0}
        for step in range(40):
            next_states = {}
            for (used_i, used_f), available in states.items():
                for (i, f), rows in choices.items():
                    x, y = used_i+i, used_f+f
                    if x<=44 and y<=44 and x+y+4*(39-step)>=88:
                        next_states[x,y] = max(next_states.get((x,y), -1), available+rows)
            states = next_states
        return states.get((44, 44), -1)

    # Verify candidate thresholds and immediate predecessors. Both explicit
    # placements below count only capacity, before register and storage costs.
    if carry_cost==770:
        plan = [(22,2,0,16), (12,0,3,4), (2,0,2,12), (4,0,1,22)]
    elif carry_cost==660:
        plan = [(8,0,3,0), (20,1,1,16), (12,2,0,16)]
    else:
        raise ValueError("unknown carry cost")
    assert sum(n for n, *_ in plan)==40
    assert [sum(n*counts[j] for n,*counts in plan) for j in range(3)]==[44,44,512]
    peak = max(costs[i,f,(c+3)//4] for _,i,f,c in plan)
    below, at = capacity(peak-1), capacity(peak)
    assert below < 512 <= at
    headroom = 125*(4*(1039+carry_cost)-peak)*40*128/8033501696
    print("Carry, minimum peak, capacities below/at, whole-step headroom %",
          carry_cost, peak, below, at, round(100*headroom, 7))
    assert headroom < .01


def check_lanes(narrow, skew=True):
    """Check physical bank and sector counts against logical, unskewed word addresses."""
    count = 256 if narrow else 512
    lanes = [((u&119) | ((u&8)<<4) | ((u&128)<<1)) if narrow else u for u in range(count)]
    assert sorted(lanes) == [i for i in range(512) if not narrow or not (i&8)]
    assert all(lanes[i^16] == lane^16 for i, lane in enumerate(lanes))

    def raw(stride, lane, digit):
        group, col = divmod(lane, stride)
        return (group*16+digit)*stride+col

    def address(word):
        return word^(word>>4)^((word>>8)&(24 if skew else 16))

    for inverse in (False, True):
        reference = {}
        for stride in (256, 16):
            current = {}
            for first in range(0, count, 32):
                warp = lanes[first:first+32]
                outer = [((u&239) | ((u&16)<<4) | ((u&256)>>4)) for u in warp]
                if stride == 256:
                    warp = outer
                for pitch in (32, 4096):
                    data = [pitch*(u//16)+u%16 for u in warp]
                    assert len({p//8 for p in data}) == 4
                for digit in range(16):
                    banks = set()
                    for u in warp:
                        group = u//stride
                        mask = 8*(group%2) if inverse else 4*(group%4)
                        if stride == 256:
                            mask = 0
                        logical = raw(stride, u, digit^mask)
                        index = address(raw(stride, u, mask))^address(raw(stride, 0, digit))
                        assert 0 <= index < 8192 and index == address(logical)
                        assert index not in current
                        current[index] = logical
                        banks.add(index%32)
                    assert len(banks) == 32, "shared bank conflict"
            assert len(current) == 16*count
            if stride == 256:
                reference = current
            else:
                assert current == reference
    return count//32*16*4


HOST_SCHEDULE = r"""
    int inverse_count[tiles][fields][width]{}, forward_count[tiles][fields][width]{};
    for (int e=0; e<tiles+2; ++e) {
        std::shuffle(order.begin(),order.end(),random);
        for (int id : order) {
            for (bool narrow : {false,true}) {
                if (narrow && id<carry_blocks) continue;
                const auto task = ports(work.data(),scratch.data(),id,narrow,e);
                if (!task.src) continue;
                const int field = task.field;
                const U* wide = task.inverse ? task.src : task.dst;
                const int offset = int(wide-work.data())-field*length;
                assert(0<=field && field<fields && 0<=offset && offset<pitch);
                const int t = offset/width, col = offset%width, span = narrow ? 8 : 16;
                assert(col%span==0 && (field==10)==narrow);
                assert(task.held==(t==tiles-1 && task.inverse));
                assert(e==(task.held ? 0 : (task.inverse ? t : t+2)));
                const U* local = task.inverse ? task.dst : task.src;
                const U* correct = scratch.data()+((t%slots)*fields+field)*plane+col;
                assert(local==(task.held ? wide : correct));
                for (int j=col; j<col+span; ++j) {
                    auto& used = task.inverse ? inverse_count[t][field][j] : forward_count[t][field][j];
                    assert(++used==1);
                }
                S shared[8192];
                dispatch<true>(task,table.data()+field,shared);
                dispatch<false>(task,table.data()+field,shared);
            }
            if (id>=carry_blocks || e<1 || e>tiles) continue;
            auto& group = state[id];
            const int t = e-1;
            U* current = scratch.data()+(t%slots)*fields*plane;
            if (!t)
                for (int lane=threads; lane<2*threads; ++lane)
                    initialize<A>(work.data(),draws.data(),group,id*warps,lane);
            for (int pass=0; pass<3; ++pass)
                for (int lane=2*threads-1; lane>=threads; --lane)
                    advance<A>(work.data(),current,draws.data(),group,id*warps,t,lane,pass);
        }
    }
    for (int t=0; t<tiles; ++t)
        for (int f=0; f<fields; ++f)
            for (int j=0; j<width; ++j)
                assert(inverse_count[t][f][j]==1 && forward_count[t][f][j]==1);
"""


def host_source(original):
    """Invoke the generated ports, lane map, transpose and carry on the full images."""
    floor = replay.floor
    code = floor.vector.host_source(floor.octet.host_source()).split("#ifdef DITHER_COMBINED")[0]
    code = _replace(code, "    columns<true>(data,w);", "    // Keep the middle image.")
    code += '\n#include <gfn_dither_carry.cuh>\n'+split.kernel(original, host=True)
    test = (replay.ROOT/"gfn_ring_duplex_test.h").read_text()
    start = test.index("    for (int e=0; e<tiles+2; ++e)")
    end = test.index("\n}\n", start)
    test = test[:start]+HOST_SCHEDULE+test[end:]
    test = _replace(test, "    col::ColumnWords sent[threads];", """    col::ColumnWords sent[threads];
    const bool narrow = task.field==fields-1;
    const int active = narrow ? threads/2 : threads;""")
    test = _replace(test, "lane=0; lane<threads;", "lane=0; lane<active;")
    test = _replace(test, "lane=threads-1; lane>=0;", "lane=active-1; lane>=0;")
    assert test.count("scratch,lane,sent,") == 2
    test = test.replace("scratch,lane,sent,", "scratch,virtual_lane(lane,narrow),sent,")
    return code+test


def check(folder):
    trial = split.Trial
    files = trial.payload()
    hashes, pin = source_manifest(trial)
    assert set(hashes) == set(files) == set(trial.files)
    print("Sources and manifest", len(files), pin)
    for name, source in files.items():
        (folder/name).write_text(source)
    floor = replay.floor
    (folder/"cuda_runtime.h").write_text(floor.RUNTIME+floor.WARP+floor.EXTRA+HOST)
    (folder/"cooperative_groups.h").write_text(replay.STUB)
    run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I", folder, "-x", "cuda",
         "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "-fsyntax-only",
         folder/"gfn_ring_probe.cu"], check=True, timeout=30)
    unit = replay.UNIT+replay.UNIT.replace(split.KERNEL, split.rows.ROWS).replace("ring::", "split::")
    seen = set()
    for name, body, ops in replay.kernel_bodies(folder, unit):
        if "pipeline" not in name:
            continue
        named = tuple(body.count(f"barrier.sync {i}, {n};") for i,n in ((1,512),(2,512),(3,256)))
        print(name[:26], sum(ops.values()), "block, warp, named", ops["bar.sync"], ops["bar.warp.sync"], named)
        assert ops["bar.warp.sync"] == 1
        if "5split" in name:
            assert ops["bar.sync"] == 1 and named[1]==3 and named[0]==named[2]>0
        else:
            assert ops["bar.sync"] == 7 and sum(named)==0
        seen.add(name)
    assert len(seen)==4
    binary = folder/"check"
    run([*floor.quartet.COMPILER, "-I", folder, "-I", replay.ROOT, "-x", "c++", "-", "-o", binary],
        cwd=folder, input=host_source(files[split.KERNEL]), text=True, check=True, timeout=45)
    run([binary], check=True, timeout=90)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable validation")
    placement(770)
    placement(660)
    assert check_lanes(False)+check_lanes(True)==1536
    try:
        check_lanes(True, skew=False)
    except AssertionError as error:
        assert str(error)=="shared bank conflict"
    else:
        raise AssertionError("missed damaged narrow mapping")
    print("Verified 1536 warp requests and rejected old narrow skew")
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
