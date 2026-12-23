"""Offline sm_75 PTX probe for K and the two-stream packed carry.

Only for compilation. The real dispatch must globally order both seam
reads before overwriting the corresponding input. Here each carry block
executes the 128 active tiles, omitting dispatch, grid and idle costs.
"""

from collections import Counter
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_discovery_float_chain import seven_term_carry
from gfn_discovery_float_carry import FIXED, Plan, VARIABLE
from gfn_discovery_parity_kernel import PRIMES, carry, kernel, kernel_bodies, parameters, ring


CASES = {484: (0, 1, 10, 16, 21), 538: (2, 3, 5, 15, 35)}

CONTROL = r"""
template<int A>
__global__ void probe(U* work, const uint16_t* draws, const uint8_t* parity, uint8_t* next) {
    __shared__ ring::CarryStorage state;
    const int first = 16*blockIdx.x;
    S edge;
    ring::initialize<A>(work,draws,state,first,edge,parity);
    #pragma unroll 1
    for (int t=0; t<128; ++t)
        ring::advance<A>(work,draws,state,first,t,edge,parity,next);
}
"""

PACKED = r"""
#include "gfn_discovery_float_pack.h"
using float_pack::Split;
constexpr int pitch = 4096, span = float_pack::span, plane = 2*span;
constexpr int n = 512*pitch;

struct Address {
    int full, small;

    __device__ Address(int row, int half, int col)
        : full((half/2)*8*plane + row*32 + (half&1)*16 + col),
          small(half*4*span + float_pack::position<false>(row,col)) {}

    template<int A>
    __device__ __forceinline__ direct::First load(const U* work, Split split) const {
        U data[12];
        #pragma unroll
        for (int j=0; j<8; ++j) data[j] = work[full+j*plane];
        #pragma unroll
        for (int j=0; j<4; ++j) data[8+j] = U(split.load(small+j*span));
        return direct::recover<A>(data,1);
    }

    template<int A>
    __device__ __forceinline__ void store(U* work, Split split, direct::Projection& y, S h) const {
        U data[12];
        direct::emit<A>(y,h,data,1);
        #pragma unroll
        for (int j=0; j<8; ++j) work[full+j*plane] = data[j];
        #pragma unroll
        for (int j=0; j<4; ++j) split.store(small+j*span,S(data[8+j]));
    }
};

// Six words use the original pair of shared transfers, now in two
// 17-slot rows per warp. The seventh uses the same shuffle as the slope.
struct alignas(16) Four { S a,b,c,d; };
struct alignas(8) Two { S e,f; };
struct State {
    Four first[17*32];
    Two last[17*32], seed[32];

    __device__ __forceinline__ void put(int i, const S* x) {
        first[i] = {x[0],x[1],x[2],x[3]};
        last[i] = {x[4],x[5]};
    }
};
static_assert(sizeof(State)==13312);

template<int A>
__global__ void probe(U* work, const uint16_t* draws, Split split) {
    __shared__ State state;
    const int lane = threadIdx.x;
    const int first = 32*(blockIdx.x&15);
    const int arc = (blockIdx.x>>4)*128;
    if (lane<64) {
        const int pair = lane/2;
        const int r = (pair&7) + ((pair&8)<<1) + ((pair&16)>>1);
        const int start = (first+r)*pitch + arc*16;
        const int index = (start+n-2+(lane&1))&(n-1);
        const Address at(index/pitch,(index/16)&255,index&15);
        auto x = at.load<A>(work,split);
        S previous[7];
        #pragma unroll
        for (int j=0; j<7; ++j)
            previous[j] = __shfl_sync(0xffffffffu,x.sent[j],(lane^1)&31);
        if (lane&1) {
            S h = direct::project<A>(x,previous,draws[index]).h;
            if (!start) {
                #pragma unroll
                for (int j=0; j<7; ++j) x.sent[j] = S(0u-U(x.sent[j]));
                h = S(0u-U(h));
            }
            state.put(17*r,x.sent);
            state.seed[r] = {x.sent[6],h};
        }
    }
    asm volatile("barrier.sync 2, 512;" ::: "memory");
    const int r = (lane>>5) + (lane&16);
    const int row = first+r, col = lane&15;
    const int sender = (lane&16) | ((col+15)&15);
    Two edge = state.seed[r];
    #pragma unroll 1
    for (int t=0; t<128; ++t) {
        const int half = arc+t;
        const Address at(row,half,col);
        const int index = row*pitch+half*16+col;
        const auto x = at.load<A>(work,split);
        const int flip = t&1;
        const int base = 17*r+(col^(15*flip));
        state.put(base+1-flip,x.sent);
        __syncwarp(0xffffffffu);
        const Four a = state.first[base+flip];
        const Two b = state.last[base+flip];
        const S z = __shfl_sync(0xffffffffu,col==15 ? edge.e : x.sent[6],sender);
        const S previous[7] = {a.a,a.b,a.c,a.d,b.e,b.f,z};
        auto y = direct::project<A>(x,previous,draws[index]);
        const S h = __shfl_sync(0xffffffffu,col==15 ? edge.f : y.h,sender);
        edge = {x.sent[6],y.h};
        at.store<A>(work,split,y,h);
    }
}
"""


def probe_source(folder, d, packed):
    p = Plan([VARIABLE[i] for i in CASES[d]], list(FIXED if packed else PRIMES[:6]), d, Counter())
    (folder/kernel.PLAN).write_text("".join(parameters(p, a) for a in (1, 3)))
    (folder/kernel.CARRY).write_text(seven_term_carry() if packed else carry())
    source = f"#include <{kernel.CARRY}>\nusing direct::S; using direct::U;\n"
    if packed:
        source += PACKED
        args = "Split"
    else:
        (folder/"gfn_pair_transform.cuh").write_text(
            "namespace pair_transform { struct Bank; constexpr int size=1<<21, fields=11; }")
        source += ring()+CONTROL
        args = "const uint8_t*, uint8_t*"
    for a in (1, 3):
        source += f"template __global__ void probe<{a}>(U*,const uint16_t*,{args});\n"
    return source


def compile_probe(folder, d, packed):
    (folder/"cuda_runtime.h").write_text(kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE)
    (folder/"cooperative_groups.h").write_text(kernel.STUB)
    for name, body, ops in kernel_bodies(folder, probe_source(folder, d, packed)):
        a = int(name.split("ILi")[1][0])
        yield a, body, ops


def exchange_check():
    """Track exact predecessor tags through both independent half-warp streams."""
    pitch, n = 4096, 1 << 21
    seeds = set()
    for block in range(32):
        first, arc = 32*(block&15), 2048*(block>>4)
        for lane in range(1, 64, 2):
            pair = lane//2
            r = (pair&7)+16*((pair>>3)&1)+8*(pair>>4)
            start = (first+r)*pitch+arc
            left = (start+n-2+((lane^1)&1))&(n-1)
            right = (start+n-2+(lane&1))&(n-1)
            assert (left, right) == ((start-2)%n, (start-1)%n)
            seeds.add(start)
    assert seeds == set(range(0, n, 2048))

    # The shared state and shuffles are identical in all 32 blocks.
    # Give each stream a different tag range. The dense host replay
    # checks the arithmetic sign at the wrap separately.
    state = [None]*(32*17)
    edge = [None]*512
    for r in range(32):
        state[17*r] = r*pitch-1
    for lane in range(512):
        edge[lane] = state[17*((lane>>5)+(lane&16))]
    for t in range(128):
        sent, expected = [], []
        flip = t&1
        for lane in range(512):
            r, col = (lane>>5)+(lane&16), lane&15
            base = r*17+(col^(15*flip))
            tag = r*pitch+t*16+col
            state[base+1-flip] = tag
            sent.append(edge[lane] if col==15 else tag)
            edge[lane] = tag
            expected.append((base+flip, tag-1))
        for lane, (slot, tag) in enumerate(expected):
            sender = (lane&16) | ((lane-1)&15)
            assert state[slot] == tag == sent[(lane&~31)+sender]


def parse(body, ops):
    """Keep just the PTX instruction stream and the Clang basic-block offsets."""
    code, labels = [], {}
    for line in body.splitlines():
        text = line.partition("//")[0].strip()
        label = re.fullmatch(r"\$L__BB\d+_(\d+):", text)
        if label:
            labels[int(label[1])] = len(code)
        elif text and not text.startswith("."):
            assert text.endswith(";")
            code.append(text[:-1])
    assert len(code) == sum(ops.values())
    return code, labels


def branch(line):
    match = re.search(r"\bbra(?:\.uni)?\s+\$L__BB\d+_(\d+)$", line)
    if match:
        return int(match[1])
    assert "bra" not in line and not line.startswith("@")
    return None


def pressure(code, labels):
    """Conservative virtual liveness at the union of control-flow successors."""
    flow = []
    for pc, line in enumerate(code):
        dest = branch(line)
        targets = [] if dest is None else [labels[dest]]
        if line != "ret" and (dest is None or line.startswith("@")):
            targets.append(pc+1)
        registers = re.findall(r"%(?:rd|rs|r|p)\d+", line)
        outputs = 0
        if dest is None and not line.startswith(("ret", "st.", "bar.", "barrier.")):
            outputs = line.partition("}")[0].count("%") if "{" in line else 1
            assert 1 <= outputs <= 4 and len(registers) >= outputs
        flow.append((targets, set(registers[:outputs]), set(registers[outputs:])))
    live = [set() for _ in code]
    changed = True
    while changed:
        changed = False
        for pc in reversed(range(len(code))):
            targets, written, read = flow[pc]
            after = set().union(*(live[j] for j in targets))
            before = read | (after-written)
            if live[pc] != before:
                live[pc] = before
                changed = True
    assert not live[0]
    # A 16-bit operand occupies one virtual word. Ignore predicates.
    return max(sum(1+reg.startswith("%rd") for reg in row if not reg.startswith("%p"))
               for row in live)


def prices(body, ops, packed):
    """Charge a visit even if only one warp lane executes a PTX site."""
    code, pos = parse(body, ops)
    jumps = [target for target in map(branch, code) if target is not None]
    assert ops["bar.warp.sync"] == ops["barrier.sync"] == ops["ret"] == 1
    assert ops["ld.global.b32"] == (16 if packed else 22)
    assert ops["st.global.b32"] == (8 if packed else 11)
    assert ops["ld.global.b8"] == (0 if packed else 4)
    assert ops["ld.global.s8"] == (8 if packed else 0)
    assert ops["ld.global.b16"] == (10 if packed else 2)
    assert ops["st.global.b16"] == (4 if packed else 0)
    assert ops["st.global.b8"] == (4 if packed else 1)
    if packed:
        assert jumps == [2, 1, 6, 5, 6, 8, 7]
        assert list(pos) == [2, 5, 1, 6, 7, 8]
        sign, publish, loop, exit_block = 5, 6, 7, 8
        # Last iteration exits before the unconditional loop-back instruction.
        extra_back_edge = 1
    else:
        assert jumps == [2, 1, 4, 8, 7, 8, 9, 12, 11, 11]
        assert list(pos) == [2, 4, 7, 1, 8, 11, 9, 12]
        sign, publish, loop, exit_block = 7, 8, 11, 12
        # The parity fork visits both sides in every warp, including bootstrap.
        assert code[pos[9]-1].startswith("@") and branch(code[pos[9]-1]) == 12
        extra_back_edge = 0

    seeds = 64 if packed else 32
    assert any(x.startswith("setp.lt.u32") and x.endswith(f", {seeds}") for x in code[:pos[2]])
    assert branch(code[pos[2]-2]) == 2 and branch(code[pos[2]-1]) == 1
    assert code[pos[publish]].startswith("barrier.sync")
    negate = [i for i, line in enumerate(code) if branch(line)==sign]
    sign_cost = pos[sign]-negate[0]-1
    assert sign_cost == (8 if packed else 7)
    assert all(line.startswith("neg.s32") for line in code[negate[0]+1:pos[sign]])
    assert code[pos[exit_block]:] == ["ret"]
    assert any(x.startswith("setp.eq.b32") and x.endswith(", 128") for x in code[pos[loop]:])
    # Non-seed warps jump straight to block 1. The seed warps visit
    # the odd-lane projection and take the sign path only once globally.
    setup = pos[loop]-pos[publish]+1  # includes the final ret
    idle = pos[2]+pos[publish]-pos[1]+setup
    active = pos[1]-1+setup-sign_cost
    sample = code[pos[loop]:pos[exit_block]]
    op = Counter(line.split()[1 if line.startswith("@") else 0] for line in sample)
    assert op["shfl.sync.idx.b32"] == (2 if packed else 1)
    assert op["ld.shared.v2.b32"] == op["st.shared.v2.b32"] == 1
    assert op["ld.shared.v4.b32"] == op["st.shared.v4.b32"] == 1
    overhead = (512-seeds)*idle+seeds*active+sign_cost-512*extra_back_edge
    return len(sample), overhead, pressure(code, pos), op


def compare(folder, d):
    results = {}
    for packed in (False, True):
        for a, body, ops in compile_probe(folder, d, packed):
            loop, overhead, live, counts = prices(body, ops, packed)
            total = loop*65536+overhead
            results[packed, a] = total
            print(d, a, "packed" if packed else "K", "loop, overhead, total, live words",
                  loop, overhead, total, live)
            print("Loop signed wide products, global sites, shuffles",
                  counts["mul.wide.s32"], sum(n for k, n in counts.items() if ".global." in k),
                  counts["shfl.sync.idx.b32"])
    for a in (1, 3):
        base = results[False, a]
        delta = results[True, a]-base
        print(d, a, "extra virtual warp visits, percent", delta, round(100*delta/base, 6))
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable PTX and warp checks")
    exchange_check()
    with TemporaryDirectory() as tmp:
        for d in CASES:
            compare(Path(tmp), d)
