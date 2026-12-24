"""Check the paired middle data widths with the existing sm_75 virtual compiler."""

from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from textwrap import indent

from gfn_discovery_middle_reuse import variant
from gfn_discovery_mont_pair import FUNNEL
from gfn_discovery_parity_kernel import kernel, rounded, sources
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace


def pack(header):
    # Permute the same shallow planes on insertion and lookup. Index arithmetic
    # for masks, signs, generated powers and the three deep planes stays logical.
    header = _replace(header, "            bank->first[2+2*prior+i] = f[0];", """
            const int bit = b==512 ? 5 : b==8192 ? 9 : 0;
            const int dst = i ^ (((i ^ (i>>bit)) & 1) * (1+(1<<bit)));
            bank->first[2+2*prior+dst] = f[0];""")
    header = _replace(header, "bank->first[2+2*prior+b+i]", "bank->first[2+2*prior+b+dst]")
    header = _replace(header, "bank->twins+7*prior+i", "bank->twins+7*prior+dst")
    return _replace(header, "        const int i = start-Base;", """
        constexpr int bit = Base==512 ? 5 : Base==8192 ? 9 : 0;
        const int src = start-Base;
        const int i = src ^ (((src ^ (src>>bit)) & 1) * (1+(1<<bit)));""")


def paired(header):
    header = _replace(header, "(lane & 215) | ((lane & 8)<<2) | ((lane & 32)>>2)",
                      "(lane & 195) | ((lane & 12)<<2) | ((lane & 48)>>2)")
    first = header.index("__global__ void __launch_bounds__(256,3) middle(")
    last = header.index("\n}", first)+2
    old = header[first:last]
    arithmetic = old[old.index("    run<false,4,512>"):old.rindex("    #pragma unroll")]
    assert arithmetic.count("reorder<") == 4 and arithmetic.count("run<") == 5
    body = """
// Launch 128 physical row quartets per field with 512 threads.
__global__ void __launch_bounds__(512,1) middle(U* data, const Bank* __restrict__ roots) {
    __shared__ TileWord arena[2180];
    const int b = threadIdx.x&1;
    const int lane = threadIdx.x/2;
    const int physical = 4*blockIdx.x + 2*b;
    const int col = outer_lane(lane);
    TileWord* scratch = arena+1092*b;
    const Bank* table = roots+blockIdx.y;
    const S q = table->first[0].value;
    const int base = row_start(physical);
    const int pos = size*blockIdx.y + 32*((col/4)*64+physical/8)
                  + 16*((physical/4)&1) + 4*(col&3) + (physical&3);
    S rows[2][16];
    #pragma unroll
    for (int i=0; i<16; ++i) {
        const U* ptr = data+pos+131072*(i^forward_mask(base));
        unsigned long long pair;
        __builtin_memcpy(&pair,__builtin_assume_aligned(ptr,8),8);
        rows[0][i] = S(U(pair));
        rows[1][i] = S(U(pair>>32));
    }
    #pragma unroll
    for (int pass=0; pass<2; ++pass) {
        const int row = base+16*pass;
        const int sub = row*16+lane/16;
        const int start = row*256+lane;
        S* x = rows[pass];
""" + indent(arithmetic, "    ") + """
    }
    #pragma unroll
    for (int i=0; i<16; ++i) {
        U* ptr = data+pos+131072*(i^inverse_mask(base));
        const unsigned long long pair = U(rows[0][i]) | (uint64_t(U(rows[1][i]))<<32);
        __builtin_memcpy(__builtin_assume_aligned(ptr,8),&pair,8);
    }
}"""
    # This is a standalone kernel build. Remove the obsolete square launcher.
    result = header[:first]+body+header[last:]
    start = result.index("inline void square(const U* input")
    return result[:start]+result[result.index("#endif\n} // namespace pair_transform", start):]


def check():
    data = variant(sources(), "shared_both")
    original = data[rounded.LAYOUT]
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        runtime = kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE+FUNNEL
        (folder/"cuda_runtime.h").write_text(runtime)
        (folder/"cooperative_groups.h").write_text(kernel.STUB)
        for label, header in (("B", original), ("paired", paired(original)),
                              ("permuted", paired(pack(original)))):
            (folder/rounded.LAYOUT).write_text(header)
            source = '#include <gfn_pair_transform.cuh>\n'
            middle, = [(body, ops) for name, body, ops in kernel_bodies(folder, source)
                       if "middle" in name]
            body, ops = middle
            assert "call.uni" not in body and ".local " not in body
            widths = {op: n for op, n in ops.items() if op.startswith(("ld.global", "st.global"))}
            print(label, sha256(header.encode()).hexdigest(), ops.total(), ops["bar.sync"], widths)
            assert ops["bar.sync"] == (2 if label == "B" else 4)
            bits = 32 if label == "B" else 64
            assert widths[f"ld.global.b{bits}"] == widths[f"st.global.b{bits}"] == 16
        baseline = original.replace("namespace pair_transform", "namespace old_transform")
        (folder/"original.cuh").write_text(baseline)
        binary = folder/"check"
        run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
             Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=45)
        run([binary], check=True, timeout=55)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable compiler checks")
    check()
