"""Compare additive column and middle addresses to the original signed cooperative ring."""

from pathlib import Path
import sys

import gfn_ring_rows_t4 as rows
import gfn_t4


RESOURCES = """
void standalone(const char* name, const void* kernel, int threads, int kib, int minimum) {
    cudaFuncAttributes attr{};
    check(cudaFuncGetAttributes(&attr,kernel));
    int blocks = 0;
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&blocks,kernel,threads,0));
    std::printf("STANDALONE %s %d %d %zu %zu %d %d\\n",name,attr.binaryVersion,
                attr.numRegs,attr.sharedSizeBytes,attr.localSizeBytes,attr.maxThreadsPerBlock,blocks);
    require(attr.binaryVersion==75 && attr.numRegs>0 && attr.maxThreadsPerBlock==threads &&
            attr.sharedSizeBytes==size_t(1024*kib) && attr.localSizeBytes==0 && blocks>=minimum,
            "standalone transform occupancy failure");
}

void check_transforms() {
    namespace control = pair_transform::detail;
    namespace revised = pair_transform::warp_detail;
    standalone("forward",reinterpret_cast<const void*>(control::columns<false>),512,32,2);
    standalone("inverse",reinterpret_cast<const void*>(control::columns<true>),512,32,2);
    standalone("middle",reinterpret_cast<const void*>(control::middle),256,16,3);
    standalone("forward",reinterpret_cast<const void*>(revised::columns<false>),512,32,2);
    standalone("inverse",reinterpret_cast<const void*>(revised::columns<true>),512,32,2);
    standalone("middle",reinterpret_cast<const void*>(revised::middle),256,17,3);
}
"""


def connected(source):
    from gfn_five_sources import _replace

    source = _replace(source, "    namespace kernels = pair_transform::detail;",
                      """    namespace kernels = pair_transform::detail;
    namespace additive = pair_transform::warp_detail;""")
    source = _replace(source, "        U* input = image[arm];",
                      """        U* input = image[arm];
        const bool changed = selected.one == revised.one;""")
    # The last forward is inside the ordinary multi-step check only.
    for launch in ("columns<false><<<grid,512>>>(work,input,roots);",
                   "middle<<<dim3(512,fields),256>>>(work,roots);",
                   "columns<true><<<grid,512>>>(work,work,roots);"):
        call = "kernels::"+launch
        pos = source.index(call)
        indent = source[source.rindex("\n", 0, pos)+1:pos]
        if indent.strip():
            raise ValueError("unexpected transform invocation")
        source = source[:pos]+f"if (changed) additive::{launch}\n{indent}else "+source[pos:]
    return source


class Trial(rows.Trial):
    name = "gfn-ring-address-four"
    driver = Path(__file__).name
    files = (*rows.Trial.files, driver)
    identity = {"calibration": name}
    window = 375
    success = "PASS RING ADDRESS"

    @classmethod
    def payload(cls):
        from gfn_five_sources import _replace
        from gfn_ring_alternative import layout
        from gfn_warp_t4 import combined_layout

        data = rows.Trial.payload()
        data[cls.driver] = (gfn_t4.DIR/cls.driver).read_text()
        # Reuse the three-way harness. Both carry paths start at the original
        # ring; only the column function namespace differs inside the pipeline.
        original = data["gfn_ring_kernel.cuh"]
        data[rows.ROWS] = original.replace("namespace ring", "namespace row").replace(
            "pair_transform::detail::ring_columns", "pair_transform::warp_detail::ring_columns")
        transform = "gfn_pair_transform.cuh"
        data[transform] = combined_layout(data[transform], layout(data[transform]))
        data["gfn_ring_chain.cuh"] = connected(data["gfn_ring_chain.cuh"])
        unit = "gfn_ring_probe.cu"
        source = _replace(data[unit], "__global__ void empty_grid", RESOURCES+"\n__global__ void empty_grid")
        source = _replace(source, "    measure_sync();", "    check_transforms();\n    measure_sync();")
        source = _replace(source, "    chain();", """    chain();
    std::puts("PREHEAT COMPLETE");
    chain();""")
        data[unit] = _replace(source, rows.Trial.success, cls.success)
        return data


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["--run"]:
        from gfn_inverse_t4 import run_free

        run_free(Trial)
    else:
        gfn_t4.require(not any("--run".startswith(arg) for arg in args if arg.startswith("--")),
                       "use --run alone for a supervised free trial")
        gfn_t4.main(Trial, __doc__)
