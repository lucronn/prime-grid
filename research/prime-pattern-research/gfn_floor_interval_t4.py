"""Compare the original cooperative ring to a weighted inverse with compact internal carries."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_ring_interval_t4 as interval
import gfn_t4


DRIVER = Path(__file__).name
CROSS = "gfn_floor_interval.cuh"
FLOOR_RING = "gfn_floor_ring.cuh"
FLOOR_CARRY = "gfn_floor_carry.cuh"
FLOOR_PLAN = "gfn_floor_plan.h"
INNER = ("gfn_inner_carry.cuh", "gfn_inner_plan.h")
SEGMENT = interval.campaign.sustained.SEGMENT
ROUNDS = interval.ROUNDS
WARMUP = interval.WARMUP


def layout(original, weighted):
    """Share the transform ABI and isolate the two root generators and joins."""
    from gfn_five_sources import _replace

    start = "namespace oct_detail {"
    end = "} // namespace oct_detail"
    body = weighted[weighted.index(start):weighted.index(end)+len(end)]
    return _replace(original, end, end+"\n\n"+body.replace("oct_detail", "floor_detail"))


def segment(source):
    """Generate both resource gates and timers from the original ring."""
    from gfn_five_sources import _replace

    original = source[:source.index("double split_slice(")]
    second = original.replace("ring::", "floor_ring::").replace("oct_detail", "floor_detail")
    second = _replace(second, "void ring_resources()", "void floor_resources()")
    second = _replace(second, "double ring_slice(", "double floor_slice(")
    second = _replace(second, "oct_carry::launch", "floor_carry::launch")
    second = _replace(second, "resource(10,", "resource(17,")
    second = _replace(second, "resource(11,", "resource(18,")
    return original+second


def variants(source):
    from gfn_five_sources import _replace

    source = _replace(source, "    U* split_scratch = allocate<U>(split::scratch_words);\n", "")
    source = _replace(source, """    split_resource<1>();
    split_resource<3>();""", """    namespace weighted = pair_transform::floor_detail;
    resource(12,weighted::columns<false>,512);
    resource(13,weighted::columns<true>,512);
    resource(14,weighted::middle,256);
    resource(15,floor_carry::carry<true,1>,256);
    resource(16,floor_carry::carry<true,3>,256);
    static_assert(ring::scratch_words == floor_ring::scratch_words);
    floor_resources();""")
    source = _replace(source, "    auto* oct_roots = allocate<Bank>(fields);", """    auto* oct_roots = allocate<Bank>(fields);
    auto* floor_roots = allocate<Bank>(fields);""")
    copy = "        check(cudaMemcpy(oct_roots,host.data(),fields*sizeof(Bank),cudaMemcpyHostToDevice));"
    source = _replace(source, copy, copy+"""
        for (int j=0; j<fields; ++j) weighted::make_roots(&host[j],oriented::primes[j]);
        check(cudaMemcpy(floor_roots,host.data(),fields*sizeof(Bank),cudaMemcpyHostToDevice));""")
    # Both engines use the ordinary octet through the GMP prefix and redraw.
    return _replace(source, """    soak(mixed,plain,b);
    check(cudaFree(plain.split_scratch));
    check(cudaFree(mixed.split_scratch));""", """    mixed.vector.roots = floor_roots;
    plain.vector.roots = floor_roots;
    soak(mixed,plain,b);
    check(cudaFree(floor_roots));""")


def configuration(point):
    baseline = interval.configuration(point)
    split = interval.campaign.SPLIT
    cross = "gfn_warp_cross.cuh"

    class Trial(baseline):
        name = "gfn-floor-interval-"+point
        driver = DRIVER
        files = tuple(f for f in baseline.files if f not in (split, cross)) + (
            DRIVER, CROSS, FLOOR_RING, FLOOR_CARRY, FLOOR_PLAN, *INNER)
        identity = dict(baseline.identity, calibration=name)
        success = "PASS FLOOR INTERVAL"

        @staticmethod
        def payload():
            from gfn_five_sources import _replace
            import gfn_floor_compact as compact

            weighted, _ = compact.generate(point)
            data = baseline.payload()
            del data[split], data[cross]
            for name in (DRIVER, CROSS):
                data[name] = (gfn_t4.DIR/name).read_text()
            for name in INNER:
                data[name] = weighted[name]
            transform = compact.weighted.split.LAYOUT
            data[transform] = layout(data[transform], weighted[transform])
            data[FLOOR_PLAN] = weighted[compact.PLAN]
            carry = weighted[compact.CARRY].replace("oct_carry", "floor_carry")
            data[FLOOR_CARRY] = _replace(carry, compact.PLAN, FLOOR_PLAN)
            kernel = weighted[compact.KERNEL].replace("namespace ring", "namespace floor_ring")
            data[FLOOR_RING] = kernel.replace("pair_transform::oct_detail", "pair_transform::floor_detail")
            data[SEGMENT] = segment(data[SEGMENT])
            unit = "gfn_pair_trial.cu"
            includes = f'#include "{FLOOR_CARRY}"\n#include "{FLOOR_RING}"'
            source = _replace(data[unit], f'#include "{split}"', includes)
            data[unit] = _replace(source, baseline.success, Trial.success)
            harness = "gfn_warp_variants.cuh"
            data[harness] = variants(data[harness])
            setup = "gfn_warp_trial.cuh"
            data[setup] = _replace(data[setup], "split_slice(vector,split_scratch,",
                                   "floor_slice(vector,scratch,")
            soak = "gfn_warp_soak.cuh"
            data[soak] = _replace(data[soak], cross, CROSS)
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--point", choices=("one", "four"), required=True)
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--run", action="store_true", help="one supervised free T4")
        mode.add_argument("--status", action="store_true", help="read Colab usage only")
        mode.add_argument("--verify", nargs="?", const="", metavar="ATTEMPT")
        args = parser.parse_args()
        trial = configuration(args.point)
        if args.run:
            from gfn_floor_interval_replay import MANIFESTS
            from gfn_inverse_t4 import run_free
            from gfn_warp_replay import source_manifest

            _, digest = source_manifest(trial)
            gfn_t4.require(digest in MANIFESTS[args.point], "unexpected floor interval source")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else []
            if args.verify is not None:
                sys.argv[1:] = ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
