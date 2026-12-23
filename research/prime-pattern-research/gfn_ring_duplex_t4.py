"""Compare two and three scratch slots on one supervised free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_ring_sustained_t4 as prior
import gfn_t4


DRIVER = Path(__file__).name
ROUNDS, WARMUP = prior.ROUNDS, prior.WARMUP
KERNEL = "gfn_duplex_kernel.cuh"
SEGMENT = "gfn_duplex_segment.cuh"

RESOURCES = r"""
void duplex_resources() {
    static_assert(duplex::blocks == 38 && duplex::block_threads == 1024);
    static_assert(duplex::scratch_words*3 == ring::scratch_words*2);
    int ordinal = 0;
    cudaDeviceProp device{};
    check(cudaGetDevice(&ordinal));
    check(cudaGetDeviceProperties(&device,ordinal));
    constexpr int threads = duplex::block_threads;
    constexpr int bytes_needed = duplex::shared_bytes;
    require(device.cooperativeLaunch && device.multiProcessorCount==40 &&
            device.sharedMemPerBlockOptin>=bytes_needed,"duplex device limits");
    const auto verify = [&](int id, auto kernel) {
        check(cudaFuncSetAttribute(kernel,cudaFuncAttributeMaxDynamicSharedMemorySize,bytes_needed));
        cudaFuncAttributes attr{};
        check(cudaFuncGetAttributes(&attr,kernel));
        int active = 0;
        check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,kernel,threads,bytes_needed));
        std::printf("KERNEL %d %d %zu %zu %d\n",id,attr.numRegs,attr.localSizeBytes,
                    attr.sharedSizeBytes+bytes_needed,active);
        require(attr.binaryVersion==75 && attr.maxThreadsPerBlock>=threads &&
                attr.numRegs>0 && attr.numRegs<=64 && attr.sharedSizeBytes==0 &&
                attr.maxDynamicSharedSizeBytes>=bytes_needed && attr.localSizeBytes==0,
                "duplex kernel resource limit");
        require(active==1 && active*device.multiProcessorCount>=duplex::blocks,
                "duplex grid cannot reside concurrently");
    };
    verify(12,duplex::pipeline<1>);
    verify(13,duplex::pipeline<3>);
}
"""


def add_phase(layout):
    """Keep the original monolithic columns alongside the split variant."""
    from gfn_ring_duplex import split_columns

    start = layout.index("namespace oct_detail {")
    end = layout.index("} // namespace oct_detail", start)
    transformed = split_columns(layout[start:end])
    phase = transformed.index("template<bool Before, bool Inverse, bool Held>")
    stop = transformed.index("#if defined(__CUDACC__) || defined(__CUDA__)\ntemplate<int From, int To>", phase)
    insert = layout.index("template<bool Inverse, bool Held>\nPAIR_INLINE void ring_columns", start)
    return layout[:insert]+transformed[phase:stop]+layout[insert:]


def segment(original):
    """Reuse the ordinary entry, middle, exit and argument construction."""
    from gfn_five_sources import _replace

    body = original[original.index("double ring_slice("):]
    body = body.replace("ring::", "duplex::").replace("ring_slice(", "duplex_slice(")
    return RESOURCES+"\n"+_replace(body, "duplex::threads,args,0,nullptr",
                                   "duplex::block_threads,args,duplex::shared_bytes,nullptr")


def configuration(point):
    original = prior.configuration(point)

    class Trial(original):
        name = "gfn-ring-duplex-"+point
        driver = DRIVER
        files = (*original.files, DRIVER, KERNEL, SEGMENT)
        identity = dict(original.identity, calibration=name)
        success = "PASS DUPLEX"

        @staticmethod
        def payload():
            import gfn_projection_slices as slices
            from gfn_five_sources import _replace
            from gfn_ring_duplex import kernel, LAYOUT

            data = original.payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            data[LAYOUT] = add_phase(data[LAYOUT])
            source = kernel(data[prior.KERNEL]).replace("namespace ring", "namespace duplex")
            data[KERNEL] = _replace(source, "pair_transform::detail::column_phase",
                                    "pair_transform::oct_detail::column_phase")
            data[SEGMENT] = segment(data[prior.SEGMENT])
            unit = "gfn_pair_trial.cu"
            for baseline, revised in ((prior.KERNEL, KERNEL), (prior.SEGMENT, SEGMENT)):
                include = f'#include "{baseline}"'
                data[unit] = _replace(data[unit], include, include+f'\n#include "{revised}"')
            data[unit] = _replace(data[unit], original.success, Trial.success)
            data[slices.VARIANTS] = _replace(data[slices.VARIANTS], "    ring_resources();",
                                              "    ring_resources();\n    duplex_resources();")
            data[slices.TRIAL] = _replace(slices.setup(data[slices.TRIAL]), "short_ring_slice",
                                          "duplex_slice")
            cross = _replace(data[slices.CROSS], "ring_slice(current.vector",
                             "duplex_slice(current.vector")
            data[slices.CROSS] = _replace(cross, "measure(current.octet)",
                                          "ring_slice(current.octet,current.scratch,plan.multiplier+part*count,count)")
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--point", choices=("four", "one"), required=True)
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--run", action="store_true", help="one supervised free trial")
        mode.add_argument("--status", action="store_true", help="check the usage meter")
        mode.add_argument("--verify", nargs="?", const="", metavar="ATTEMPT")
        args = parser.parse_args()
        trial = configuration(args.point)
        if args.run:
            from gfn_inverse_t4 import run_free
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else []
            if args.verify is not None:
                sys.argv[1:] = ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
