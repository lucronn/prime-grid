"""Form column offsets in word units before adding the global memory base."""

from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
from gfn_skip_scale_edge_columns import section
from gfn_skip_signal import front


def install(data, *, compact=True, wide=False):
    """Flatten slot and field indices, optionally incorporating the per-lane indices."""
    if wide and not compact:
        raise ValueError("wide offsets use the lane-side argument list")
    result = data.copy()
    ring = _replace(data[front.RING], "U* narrow = scratch+field*plane+half;",
                    "const U narrow = field*plane+half;")
    if wide:
        ring = _replace(ring, "U* wide = work+field*length+half;", "const U wide = field*length+half;")
    for tile, slot in (("t", "tile_slot(t)"), ("-1", "slots")):
        base = f"narrow+{slot}*fields*plane"
        expected = 1 if tile == "-1" else 2
        assert ring.count(base) == expected
        if compact:
            ring = ring.replace(base, "scratch")
            args = f"bank,a.column,forward+piece,{tile});"
            assert ring.count(args) == expected
            if wide:
                wide_base = "wide+t*width" if tile == "t" else "wide+(tiles-1)*width"
                assert ring.count(wide_base) == expected
                ring = ring.replace(wide_base, "work")
                base += ","+wide_base
            ring = ring.replace(args, f"bank,{base},a.column,forward+piece,{tile});")
        else:
            ring = ring.replace(base, f"scratch+({base})")
    result[front.RING] = ring
    if compact:
        source = data[front.LAYOUT]
        start = source.index("PAIR_INLINE void ring_columns(")
        end = source.index("__global__ void __launch_bounds__(256,3) middle", start)
        offsets = "U narrow, U wide" if wide else "U narrow"
        body = _replace(source[start:end], "const Bank* table, S* scratch",
                        f"const Bank* table, {offsets}, S* scratch")
        body = _replace(body, "const int outside = lane%16+", "const U outside = narrow+lane%16+")
        if wide:
            body = _replace(body, "const int inside = lane%16+", "const U inside = wide+lane%16+")
        result[front.LAYOUT] = source[:start]+body+source[end:]
    return result


def host_hook(hook, *, wide=False):
    """Pass the new origins through the simulated column task to each lane."""
    offsets = "U narrow, U wide" if wide else "U narrow"
    args = "narrow,wide" if wide else "narrow"
    hook = _replace(hook, "const Bank* table, S* scratch", f"const Bank* table, {offsets}, S* scratch")
    return _replace(hook, "(dst,src,table,scratch,send.data())", f"(dst,src,table,{args},scratch,send.data())")


def trace(data):
    """Compile the emitted dispatch, lane indices and lvalues with arithmetic replaced by checks."""
    ring = data[front.RING]
    layout = data[front.LAYOUT]
    constants = section(ring, "constexpr int threads", "static_assert(blocks")
    constants = constants.replace("__device__ __forceinline__ ", "")
    dispatch = section(ring, "        const bool invert =", "        const int group = id-")
    dispatch = dispatch[:dispatch.rindex("    } else {")]
    dispatch = dispatch.replace("pair_transform::detail::ring_columns", "check")
    dispatch = dispatch.replace("a.column,forward+piece", "piece")
    dispatch = "\n".join(line for line in dispatch.splitlines() if not any(
        op in line for op in ("__syncthreads", "publish(", "await_group<", "#pragma")))
    assert dispatch.count("check<") == 3
    column = section(layout, "PAIR_INLINE void ring_columns(", "__global__ void __launch_bounds__(256,3) middle")
    arguments = section(column, "U* dst,", "S* scratch, U* flag")
    addressing = section(column, "constexpr int input_pitch", "const int second")
    addressing = addressing.replace("threadIdx.x", "tid")
    addressing += section(column, "const U* in0", "    x.r0 = S(")
    addressing += section(column, "U* out0", "    out0[")
    inputs = re.findall(r"x\.r(\d+) = S\((in\d+\[.*\])\);", column)
    outputs = re.findall(r"(out\d+\[.*\]) = U\(x\.r(\d+)\);", column)
    assert [int(j) for j, _ in inputs] == [int(j) for _, j in outputs] == list(range(16))
    source = ",".join("&"+expr for _, expr in inputs)
    dest = ",".join("&"+expr for expr, _ in outputs)
    lane = section(layout, "int column_lane(int lane)", "struct ColumnWords")
    return f"""
namespace variant {{
{constants}
{lane}
static int checked, narrow_errors, wide_errors;
template<bool Inverse, bool Held>
void check({arguments}int piece, int tile) {{
    const int t = tile == -1 ? 127 : tile;
    const int slot = t == 127 ? 3 : (2*t)%3;
    assert(table == roots+piece/2);
    for (int tid=0; tid<512; ++tid) {{
        {addressing}
        const U* input[] = {{{source}}};
        const U* output[] = {{{dest}}};
        for (int j=0; j<16; ++j) {{
            const int col = 16*(piece%2)+tid%16;
            const int h = (tid/16)%2;
            const int group = 16*h + 2*((tid/32)%8) + tid/256;
            const int row = group + 32*(j^((Inverse ? 5 : 2)*h));
            const int mapped = row ^ (160*(((row>>4)^(row>>6))&1));
            const int wanted = ((11*slot+piece/2)*512+mapped)*32+col;
            const int expanded = (piece/2*512+32*j+tid/16)*4096+32*t+col;
            wide_errors += (Inverse ? input[j] : output[j]) != work+expanded;
            narrow_errors += (Inverse ? output[j] : input[j]) != scratch+wanted;
            ++checked;
        }}
    }}
}}
void test(int wrong_narrow, int wrong_wide) {{
    for (int id=0; id<44; ++id) {{
        {dispatch}
    }}
    assert(checked == 46137344 && narrow_errors == wrong_narrow && wide_errors == wrong_wide);
    std::printf("Pairs %d, narrow errors %d, wide errors %d\\n",checked,narrow_errors,wide_errors);
}}
}}
"""


def validate(data):
    simple, combined, both = install(data, compact=False), install(data), install(data, wide=True)
    bad_half = _replace(combined[front.RING], "narrow = field*plane+half;", "narrow = field*plane;")
    bad_slot = _replace(combined[front.RING], "narrow+slots*fields*plane", "narrow+2*fields*plane")
    bad_tile = _replace(both[front.RING], "wide+(tiles-1)*width", "wide+(tiles-2)*width")
    cases = [(data, 0, 0), (simple, 0, 0), (combined, 0, 0), (both, 0, 0),
             ({**combined, front.RING: bad_half}, 23_068_672, 0),
             ({**combined, front.RING: bad_slot}, 180_224, 0),
             ({**both, front.RING: bad_tile}, 0, 180_224)]
    code = ["""
#include <cassert>
#include <cstdio>
namespace pair_transform { constexpr int fields=11; }
using U = unsigned;
using Bank = int;
static Bank roots[11];
static U scratch[720896], work[23068672];
"""]
    calls = []
    for i, (candidate, narrow_errors, wide_errors) in enumerate(cases):
        code.append(trace(candidate).replace("namespace variant", f"namespace variant{i}"))
        calls.append(f"variant{i}::test({narrow_errors},{wide_errors});")
    code.append("int main() {\n"+"\n".join(calls)+"\n}")
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"addresses"
        run(["clang++", "-std=c++20", "-O2", "-fsanitize=undefined", "-fno-sanitize-recover=undefined",
             "-x", "c++", "-", "-o", exe], input="\n".join(code), text=True, check=True)
        run([exe], check=True)


if __name__ == "__main__":
    import gfn_skip_bank as bank

    if not __debug__:
        raise RuntimeError("enable emitted address checks")
    one = bank.sources("packed", "one")
    four = bank.sources("packed", "four")
    for options in ({"compact": False}, {}, {"wide": True}):
        assert trace(install(one, **options)) == trace(install(four, **options))
    validate(one)
