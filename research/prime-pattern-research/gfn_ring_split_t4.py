"""Compare split-column and original cooperative GFN boundaries on a supervised T4."""

from pathlib import Path
import sys

import gfn_ring_rows_t4 as rows
import gfn_t4


HEADER = "gfn_ring_split.cuh"
KERNEL = "gfn_ring_kernel.cuh"
LAYOUT = "gfn_pair_transform.cuh"
ROUNDS = rows.ROUNDS
WARMUP = 12


def columns(source):
    """Keep the ordinary columns and insert a phase function for the split version."""
    from gfn_five_sources import _replace
    from gfn_ring_duplex import split_columns

    marker = "__global__ void __launch_bounds__(256,3) middle"
    start = source.index("template<bool Inverse, bool Held>\nPAIR_INLINE void ring_columns")
    original = source[start:source.index(marker, start)]
    text = _replace(split_columns(source), marker, original+marker)
    start = text.index("template<bool Before, bool Inverse, bool Held>")
    stop = text.index("#if defined(__CUDACC__) || defined(__CUDA__)\ntemplate<int From, int To>", start)
    # Bit 11 of the logical word address comes from the register for
    # stride 256, and from the lane for stride 16. Fold it into bank bit 3.
    helpers = """template<int Stride>
PAIR_INLINE int split_slot(int lane, int index) {
    const int bit = Stride==256 ? (index&8) : ((lane>>4)&8);
    return column_slot<Stride>(lane,index)^bit;
}

"""
    phase = text[start:stop]
    assert phase.count("column_slot<") == 4 and phase.count("^slot<") == 64
    phase = phase.replace("column_slot<", "split_slot<").replace("^slot<", "^split_slot<")
    return text[:start]+helpers+phase+text[stop:]


def kernel(source, host=False):
    """Retain the 512-lane carry and use its own counted barrier in the upper half."""
    from gfn_five_sources import _replace
    from gfn_ring_duplex import host_helpers

    text = source[:source.index("template<int A>\n__global__")]
    text = _replace(text, "2*column_blocks+rows/warps", "40")
    text = _replace(text, "blocks == 76", "blocks == 40")
    assert text.count("const int lane = threadIdx.x;") == 2
    text = text.replace("const int lane = threadIdx.x;", "const int lane = threadIdx.x%threads;")
    text += (gfn_t4.DIR/HEADER).read_text()
    if host:
        return host_helpers(text).replace("gfn_ring_duplex.cuh", HEADER)
    assert text.count("__syncthreads();") == 3
    text = text.replace("__syncthreads();", 'asm volatile("barrier.sync 2, 512;" ::: "memory");')
    return text.replace("namespace ring", "namespace split")


RESOURCES = r"""
bool is_split(const void* kernel) {
    return kernel==reinterpret_cast<const void*>(split::pipeline<1>) ||
           kernel==reinterpret_cast<const void*>(split::pipeline<3>);
}

void launch_boundary(const void* kernel, void** args) {
    if (is_split(kernel)) {
        check(cudaLaunchCooperativeKernel(kernel,split::blocks,split::block_threads,
                                          args,split::shared_bytes,nullptr));
    } else {
        check(cudaLaunchCooperativeKernel(kernel,ring::blocks,ring::threads,args,0,nullptr));
    }
}

template<int A>
void resource(const void* kernel) {
    const bool revised = is_split(kernel);
    const int threads = revised ? split::block_threads : ring::threads;
    const int dynamic = revised ? split::shared_bytes : 0;
    const int blocks = revised ? split::blocks : ring::blocks;
    if (revised) check(cudaFuncSetAttribute(kernel,cudaFuncAttributeMaxDynamicSharedMemorySize,dynamic));
    cudaFuncAttributes attr{};
    check(cudaFuncGetAttributes(&attr,kernel));
    int active = 0;
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,kernel,threads,dynamic));
    const bool fits = active*sms>=blocks;
    std::printf("RESOURCE %d %d %d %zu %zu %d %d %d\n",A,attr.binaryVersion,attr.numRegs,
                attr.sharedSizeBytes,attr.localSizeBytes,attr.maxThreadsPerBlock,active,int(fits));
    require(fits && active==(revised ? 1 : 2) && attr.maxThreadsPerBlock==threads &&
            attr.binaryVersion==75 && attr.numRegs>0 && attr.numRegs<=64 &&
            attr.sharedSizeBytes==(revised ? 0u : 32768u) && attr.localSizeBytes==0 &&
            attr.maxDynamicSharedSizeBytes>=dynamic,"cooperative resource gate");
}

"""


def harness(source):
    from gfn_five_sources import _replace

    source = source.replace("row::", "split::")
    return _replace(source, "check(cudaLaunchCooperativeKernel(kernel,ring::blocks,ring::threads,args,0,nullptr));",
                    "launch_boundary(kernel,args);")


class Trial(rows.Trial):
    name = "gfn-ring-split-four"
    driver = Path(__file__).name
    files = (*rows.Trial.files, driver)
    identity = {"calibration": name}
    success = "PASS RING SPLIT"
    window = 210

    @classmethod
    def payload(cls):
        from gfn_five_sources import _replace

        data = rows.Trial.payload()
        data[cls.driver] = (gfn_t4.DIR/cls.driver).read_text()
        data[LAYOUT] = columns(data[LAYOUT])
        data[rows.ROWS] = kernel(data[KERNEL])
        unit = "gfn_ring_probe.cu"
        text = data[unit].replace("row::", "split::")
        text = _replace(text, "ring::threads == split::threads && ring::blocks == split::blocks",
                        "split::block_threads == 1024 && split::blocks == 40")
        start = text.index("template<int A>\nvoid resource(")
        stop = text.index("__global__ void empty_grid(", start)
        text = text[:start]+RESOURCES+text[stop:]
        text = _replace(text, """check(cudaLaunchCooperativeKernel(kernel,
                                      ring::blocks,ring::threads,args,0,nullptr));""",
                        "launch_boundary(kernel,args);")
        data[unit] = _replace(text, rows.Trial.success, cls.success)
        data["gfn_ring_chain.cuh"] = harness(data["gfn_ring_chain.cuh"])
        data[gfn_t4.DRIVER] = _replace(data[gfn_t4.DRIVER], "task.stderr[-16000:]", "task.stderr[-64000:]")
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
