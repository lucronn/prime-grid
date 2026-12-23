"""Sustained comparison of the split schedule, original ring and paired controls."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_ring_sustained_t4 as sustained
import gfn_t4


DRIVER = Path(__file__).name
SPLIT = "gfn_ring_campaign_split.cuh"


def segment(source):
    """Time the same initial, middle and final steps for each cooperative schedule."""
    from gfn_five_sources import _replace

    start = source.index("double ring_slice(")
    timer = source[start:]
    revised = _replace(timer, "double ring_slice(", "double split_slice(")
    revised = revised.replace("ring::pipeline", "split::pipeline")
    revised = _replace(revised, "ring::blocks,ring::threads,args,0,nullptr",
                       "split::blocks,split::block_threads,args,split::shared_bytes,nullptr")
    checks = r"""
// Dynamic shared memory must be enabled before asking for residency.
template<int A>
void split_resource() {
    static_assert(split::scratch_words == ring::scratch_words);
    static_assert(split::blocks == 40 && split::block_threads == 1024 && split::shared_bytes == 65536);
    const auto kernel = reinterpret_cast<const void*>(split::pipeline<A>);
    check(cudaFuncSetAttribute(kernel,cudaFuncAttributeMaxDynamicSharedMemorySize,split::shared_bytes));
    cudaFuncAttributes attr{};
    check(cudaFuncGetAttributes(&attr,kernel));
    int active = 0;
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,kernel,
                                                       split::block_threads,split::shared_bytes));
    require(attr.binaryVersion==75 && attr.maxThreadsPerBlock==split::block_threads &&
            attr.numRegs>0 && attr.numRegs<=64 && attr.sharedSizeBytes==0 &&
            attr.localSizeBytes==0 && attr.maxDynamicSharedSizeBytes>=split::shared_bytes &&
            active==1,"split grid resource limit");
    std::printf("SPLIT %d %d %d %zu %zu %d %d %d\n",A,attr.binaryVersion,attr.numRegs,
                attr.sharedSizeBytes,attr.localSizeBytes,attr.maxThreadsPerBlock,active,split::shared_bytes);
}
"""
    return source+"\n"+revised+checks


def configuration(point):
    baseline = sustained.configuration(point)

    class Trial(baseline):
        name = "gfn-ring-campaign-"+point
        driver = DRIVER
        files = (*baseline.files, DRIVER, SPLIT)
        identity = dict(baseline.identity, calibration=name)
        success = "PASS RING CAMPAIGN"

        @staticmethod
        def payload():
            from gfn_five_sources import _replace
            import gfn_ring_split_t4 as split

            data = baseline.payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            # Only the octet uses the split helpers. The separate paired
            # transform has templates with some of the same names.
            marker = "namespace oct_detail {"
            paired, octet = data[split.LAYOUT].split(marker)
            data[split.LAYOUT] = paired+marker+split.columns(octet)
            data[SPLIT] = _replace(split.kernel(data[sustained.KERNEL]),
                                   "pair_transform::detail::column_phase",
                                   "pair_transform::oct_detail::column_phase")
            data[sustained.SEGMENT] = segment(data[sustained.SEGMENT])
            unit = "gfn_pair_trial.cu"
            include = f'#include "{sustained.KERNEL}"'
            data[unit] = _replace(data[unit], include, include+f'\n#include "{SPLIT}"')
            data[unit] = _replace(data[unit], baseline.success, Trial.success)
            harness = sustained.prior.variants.HARNESS
            text = _replace(data[harness], "    ring_resources();",
                            "    ring_resources();\n    split_resource<1>();\n    split_resource<3>();")
            text = _replace(text, "    U* scratch = allocate<U>(ring::scratch_words);",
                            """    U* scratch = allocate<U>(ring::scratch_words);
    U* split_scratch = allocate<U>(split::scratch_words);""")
            data[harness] = _replace(text, "    soak(mixed,plain,b);", """    soak(mixed,plain,b);
    check(cudaFree(plain.split_scratch));
    check(cudaFree(mixed.split_scratch));""")

            # The six-field reference blocks and the timed restores must use
            # the same dispatch. Prefix steps still use the ordinary octet.
            reference = sustained.prior.variants.soak.scalar.warp.HARNESS
            text = _replace(data[reference], "ring_slice(vector,scratch,",
                            "split_slice(vector,split_scratch,")
            data[reference] = _replace(text, "measure_slice(octet)",
                                       "ring_slice(octet,scratch,plan.multiplier+start,count)")
            cross = sustained.prior.vector.CROSS
            text = _replace(data[cross], "ring_slice(current.vector,current.scratch,",
                            "split_slice(current.vector,current.split_scratch,")
            data[cross] = _replace(text, "measure(current.octet)",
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
        mode.add_argument("--run", action="store_true", help="one supervised free T4")
        mode.add_argument("--status", action="store_true", help="read Colab usage only")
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
