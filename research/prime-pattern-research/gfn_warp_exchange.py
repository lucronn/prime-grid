"""Generate and check a lower-synchronization signed GFN square for a T4."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
import gfn_rounded as rounded
from gfn_pair_connected import COMPILER, CONNECTED, EXTRA, RUNTIME, TRANSFORM, kernels


# Both paths use the same helpers. In the host emulator each lane can read
# its partner's original registers directly instead of invoking a shuffle.
WINGS = """
PAIR_INLINE int column_lane(int lane) {
    return (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4);
}

template<bool Inverse>
PAIR_INLINE void wings(const S* x, S* result, int lane
#if !defined(__CUDACC__) && !defined(__CUDA__)
                      , const S* partner
#endif
) {
    const bool upper = lane & 16;
    #pragma unroll
    for (int k=0; k<8; ++k) {
        const int a = Inverse ? 2*k : k;
        const int b = Inverse ? 2*k+1 : 8+(k^2);
        const int lo = Inverse ? k : 2*k;
        const int hi = Inverse ? 8+(k^4) : 2*k+1;
#if defined(__CUDACC__) || defined(__CUDA__)
        // Select values in registers. Selecting adjacent array positions
        // directly can turn into a dynamic load from a local stack frame.
        S send;
        asm("prmt.b32 %0, %1, %2, %3;" : "=r"(send) :
            "r"(x[a]), "r"(x[b]), "r"(upper ? 0x3210 : 0x7654));
        const S incoming = __shfl_xor_sync(0xffffffffu,send,16);
#else
        const S incoming = upper ? partner[b] : partner[a];
#endif
        result[lo] = upper ? incoming : x[a];
        result[hi] = upper ? x[b] : incoming;
    }
}
"""

HOST_WINGS = """
template<bool Inverse>
void exchange_columns(std::array<Lane,512>& x) {
    const auto original = x;
    for (int lane=0; lane<512; ++lane) {
        const int logical = detail::column_lane(lane);
        const int partner = detail::column_lane(lane^16);
        detail::wings<Inverse>(original[logical].data(),x[logical].data(),lane,original[partner].data());
    }
}
"""

WARP = """
__device__ __forceinline__ void __syncwarp(unsigned mask) {
    __nvvm_bar_warp_sync(mask);
}
"""


def layout(shuffle=True):
    source = rounded.layout()
    source = _replace(source, """    __syncthreads();
    #pragma unroll
    for (int i=0; i<16; ++i) scratch""", """    // In a reused tile each lane overwrites only its own preceding reads.
    #pragma unroll
    for (int i=0; i<16; ++i) scratch""")
    source = _replace(source, """    __syncthreads();
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = scratch""", """    if constexpr (From==1 || To==1) __syncwarp(0xffffffffu);
    else __syncthreads();
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = scratch""")
    if not shuffle:
        return source

    source = _replace(source, "template<int Stride>\nPAIR_INLINE int slot", WINGS+"""
template<int Stride>
PAIR_INLINE int slot""")
    start = source.index("template<bool Inverse>\n__global__ void __launch_bounds__(512,2) columns")
    end = source.index("__global__ void __launch_bounds__(256,3) middle", start)
    return source[:start]+COLUMNS+source[end:]


COLUMNS = """
template<int Stride>
PAIR_INLINE int column_slot(int logical, int mask) {
    // Both strides have bit 12 set exactly when logical lane bit 8 is set.
    return slot<Stride>(logical,mask)^((logical>>4)&16);
}

template<bool Inverse>
__global__ void __launch_bounds__(512,2) columns(U* dst, const U* src, const Bank* roots) {
    __shared__ S scratch[8192];
    const int lane = threadIdx.x;
    const int outer = column_lane(lane);
    const int field = blockIdx.y;
    const int base = field*size+blockIdx.x*16+lane%16;
    const int outside = base+(outer/16)*4096;
    const int inside = base+(lane/16)*4096;
    const Bank* table = roots+field;
    const S q = table->first[0].value;
    const int first = 2+outer/256;
    const int second = 32+lane/16;
    S x[16], y[16];
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = S(src[(Inverse ? inside : outside)+i*32*4096]);
    if constexpr (!Inverse) {
        run<false,1,1>(x,q,table,1);
        wings<false>(x,y,lane);
        run<false,4,2>(y,q,table,first);
        const int store = column_slot<256>(outer,0);
        const int load = column_slot<16>(lane,forward_mask(second));
        #pragma unroll
        for (int i=0; i<16; ++i) scratch[store^slot<256>(0,i)] = y[i];
        __syncthreads();
        #pragma unroll
        for (int i=0; i<16; ++i) x[i] = scratch[load^slot<16>(0,i)];
        run<false,4,32>(x,q,table,second);
    } else {
        run<true,4,32>(x,q,table,second);
        const int store = column_slot<16>(lane,inverse_mask(second));
        const int load = column_slot<256>(outer,0);
        #pragma unroll
        for (int i=0; i<16; ++i) scratch[store^slot<16>(0,i)] = x[i];
        __syncthreads();
        #pragma unroll
        for (int i=0; i<16; ++i) y[i] = scratch[load^slot<256>(0,i)];
        run<true,4,2>(y,q,table,first);
        wings<true>(y,x,lane);
        run<true,1,1>(x,q,table,1);
    }
    #pragma unroll
    for (int i=0; i<16; ++i) dst[(Inverse ? outside : inside)+i*32*4096] = U(x[i]);
}

"""


def host_source():
    source = rounded.host_source()
    source = _replace(source, "template<bool Inverse>\nvoid columns", HOST_WINGS+"""
template<bool Inverse>
void columns""")
    source = _replace(source, "transpose<512,256,true>(x);", "exchange_columns<false>(x);")
    source = _replace(source, "transpose<256,512,false>(x);", "exchange_columns<true>(x);")
    # The emulator indexes columns by logical lane. Check physical banks
    # separately, since consecutive logical lanes may be in different warps.
    source = _replace(source, "    verify_transpose<512,256,512>();\n", "")
    return _replace(source, "    verify_transpose<256,16,512>();\n", "")


def addresses():
    """Check every physical write/read pair and its happens-before relation."""
    def permute(lane):
        return (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4)

    def address(stride, lane, index):
        group, offset = divmod(lane, stride)
        return (16*group+index)*stride+offset

    def mapping(stride, lanes, direction, exchanged):
        result = []
        for lane in range(lanes):
            logical = permute(lane) if exchanged and lanes == 512 and stride == 256 else lane
            group = logical//stride
            mask = {"forward": (group % 4)*4, "inverse": (group % 2)*8, "none": 0}[direction]
            result.append([address(stride, logical, i ^ mask) for i in range(16)])
        return result

    for lane in range(512):
        assert permute(permute(lane)) == lane and permute(lane ^ 16) == permute(lane) ^ 256
    errors = 0
    for inverse in (False, True):
        for lane in range(512):
            logical = permute(lane)
            upper = lane & 16
            for k in range(8):
                first, second = (2*k, 2*k+1) if inverse else (k, 8+(k ^ 2))
                low, high = (k, 8+(k ^ 4)) if inverse else (2*k, 2*k+1)
                kept = second if upper else first
                for dest, other in ((low, bool(upper)), (high, not upper)):
                    sender = permute(lane ^ (16 if other else 0))
                    if inverse:
                        old = address(256, sender, kept ^ (8*(sender//256)))
                        expected = address(512, logical, dest)
                    else:
                        old = address(512, sender, kept)
                        expected = address(256, logical, dest ^ (4*(logical//256)))
                    assert old == expected
                    if other:
                        wrong = first if upper else second
                        if inverse:
                            damaged = address(256, sender, wrong ^ (8*(sender//256)))
                        else:
                            damaged = address(512, sender, wrong)
                        errors += damaged != expected
    assert errors == 8192

    for shuffle in (False, True):
        def banks(raw):
            return raw ^ (raw >> 4) ^ (((raw >> 8) & 16) if shuffle else 0)

        bad_banks = block = warp = reuse = 0
        middle = (256, 16, 1, 16, 256)
        columns = (256, 16) if shuffle else (512, 256, 16)
        for sequence in (middle, columns, columns[::-1]):
            lanes = 256 if 1 in sequence else 512
            previous = None
            for left, right in zip(sequence, sequence[1:]):
                store = mapping(left, lanes, "inverse" if left < right else "none", shuffle)
                load = mapping(right, lanes, "forward" if left > right else "none", shuffle)
                writers = {pos: lane for lane, row in enumerate(store) for pos in row}
                assert sorted(writers) == list(range(16*lanes))
                assert sorted(banks(pos) for pos in writers) == list(range(16*lanes))
                assert sorted(pos for row in load for pos in row) == list(range(16*lanes))
                if previous:
                    assert all(set(store[i]) == set(previous[i]) for i in range(lanes))
                    reuse += 16*lanes
                previous = load
                cross_warp = cross_lane = 0
                for lane, row in enumerate(load):
                    for pos in row:
                        cross_warp += writers[pos]//32 != lane//32
                        cross_lane += writers[pos] != lane
                assert cross_lane > 0 and bool(cross_warp) == (min(left, right) != 1)
                if lanes == 256:
                    assert cross_lane == 3840
                    assert cross_warp == (0 if min(left, right) == 1 else 3584)
                block += bool(cross_warp)
                warp += not cross_warp
                for side in (store, load):
                    for start in range(0, lanes, 32):
                        for column in zip(*side[start:start+32], strict=True):
                            assert len({banks(i) % 32 for i in column}) == 32
                            bad_banks += len({(i ^ (i >> 4)) % 32 for i in column}) != 32
        assert (block, warp) == ((4, 2) if shuffle else (6, 2))
        assert bad_banks == (512 if shuffle else 0)
        print("Shuffle, CTA, warp, private words, old bank conflicts",
              shuffle, block, warp, reuse, bad_banks)


def compare(folder, candidate=layout):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    totals = []
    for label, text in (("baseline", rounded.layout()), ("waits", layout(False)), ("shuffle", candidate())):
        (folder/rounded.LAYOUT).write_text(text)
        total = 0
        for name, ops in kernels(folder, "#include <gfn_pair_transform.cuh>\n"):
            middle = "middle" in name
            counts = (ops["bar.sync"], ops["bar.warp.sync"], ops["shfl.sync.bfly.b32"])
            if label == "baseline":
                assert counts == (8 if middle else 4, 0, 0)
            elif middle:
                assert counts == (2, 2, 0)
            else:
                assert counts == ((1, 0, 8) if label == "shuffle" else (2, 0, 0))
            shared = sum(n for op, n in ops.items() if ".shared." in op)
            if middle:
                assert shared == 128
            elif label == "shuffle":
                assert shared == 32
                if candidate is layout:
                    assert ops["prmt.b32"] == 8
            else:
                assert shared == 64
            print(label, name.split("detail")[1].split("EE")[0], sum(ops.values()), counts, shared)
            total += sum(ops.values())*11*(1 << 17)
        totals.append(total+770*8257*256)
    assert totals[0] == 9_393_111_552
    print("Combined virtual operations", totals, "change %", [100*(n/totals[0]-1) for n in totals[1:]])
    return totals


def check(folder, candidate=layout, emulator=host_source):
    totals = compare(folder, candidate)
    shuffle = totals[2]*200 <= totals[0]*201
    assert shuffle or totals[1] <= totals[0]
    print("Selected shuffle", shuffle)
    if candidate is not layout and not shuffle:
        raise ValueError("revised column kernel missed the work limit")
    (folder/rounded.LAYOUT).write_text(candidate() if shuffle else layout(False))
    host = folder/TRANSFORM.name
    host.write_text(emulator() if shuffle else rounded.host_source())
    compiler = [*COMPILER, "-I", folder, "-I", rounded.ROOT]
    run([*compiler, host, "-o", folder/"square"], check=True, timeout=40)
    run([folder/"square"], check=True, timeout=60)
    obj = folder/"layout.o"
    run([*compiler, "-DDITHER_COMBINED", "-c", host, "-o", obj], check=True, timeout=40)
    connected = folder/CONNECTED.name
    connected.write_text(CONNECTED.read_text())
    for shift, d in ((4, 55_826_137_939), (1, 425_666_959_249)):
        rounded.stage_grid(folder, d, shift)
        flags = [f"-DPACKED_D={d}ULL", f"-DGFN_BASE_SHIFT={shift}"]
        run([*compiler, *flags, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             connected, obj, "-lgmpxx", "-lgmp", "-o", folder/"connected"],
            check=True, timeout=40)
        run([folder/"connected"], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--static", action="store_true")
    args = parser.parse_args()
    addresses()
    with TemporaryDirectory() as tmp:
        if args.static:
            compare(Path(tmp))
        else:
            check(Path(tmp))
