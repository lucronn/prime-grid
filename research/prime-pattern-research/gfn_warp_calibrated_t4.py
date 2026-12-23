"""Compare the paired, four-term and eight-term GFN squares on a free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_t4
import gfn_warp_variants_t4 as variants


DRIVER = Path(__file__).name
CARRY = "gfn_oct_carry.cuh"
PLAN = "gfn_oct_plan.h"

# Only paired advances in the five calibration blocks. Keep the same
# slice timers and check both stationary images as well as the endpoint.
CALIBRATE = r"""
    const auto calibrate = [&](int index) {
        for (int j=0; j<2; ++j) {
            const int phase = j^DITHER_REVERSE;
            Phase& current = phase ? plain : mixed;
            const Block plan(phase,1);
            const auto initial = snapshot(phase,0);
            auto expected = initial;
            expected.paired = snapshot(phase,1).paired;
            copy_image(live_image(current),initial);
            check_image(live_image(current),initial,boundary.alarm,"control restore mismatch");
            const int count = plan.count/6;
            require(6*count==plan.count,"unequal control slices");
            double rates[6];
            for (int part=0; part<6; ++part) {
                rates[part] = elapsed([&] {
                    for (int i=part*count; i<(part+1)*count; ++i)
                        current.paired.step(plan.multiplier[i]);
                },count);
            }
            check_image(live_image(current),expected,boundary.alarm,"control endpoint mismatch");
            std::printf("CONTROL %d %d %d %d",index,phase,count,plan.triples);
            for (double rate : rates) std::printf(" %.7f",rate);
            std::printf("\n");
        }
    };
    calibrate(0);
    calibrate(1);
    for (int round=0; round<12; ++round) {
        if (round==4) calibrate(2);
        if (round==8) calibrate(3);
"""


def harness(source):
    """Use the previous quartet launch shape for the octet with its own root bank."""
    from gfn_five_sources import _replace

    quartet = source[source.index("struct Quartet"):source.index("struct Phase")]
    octet = quartet.replace("Quartet", "Octet").replace("warp_detail", "oct_detail")
    octet = _replace(octet, "quad_carry", "oct_carry")
    source = source[:source.index("struct Dense")]+octet+source[source.index("struct Quartet"):]
    source = source.replace("Dense", "Octet").replace("dense", "octet")
    source = _replace(source, "Bank* quad_roots) :", "Bank* quad_roots, pair_transform::Bank* oct_roots) :")
    source = _replace(source, "octet{{roots,", "octet{{oct_roots,")
    start = source.index("    resource(8,")
    end = source.index("    using Bank", start)
    source = source[:start]+"""    namespace oct = pair_transform::oct_detail;
    resource(8,quad_carry::carry<true,1>,256);
    resource(9,quad_carry::carry<true,3>,256);
    resource(10,oct::columns<false>,512);
    resource(11,oct::columns<true>,512);
    resource(12,oct::middle,256);
    resource(13,oct_carry::carry<true,1>,256);
    resource(14,oct_carry::carry<true,3>,256);

"""+source[end:]
    allocation = "    auto* quad_roots = allocate<Bank>(fields);"
    source = _replace(source, allocation, allocation+"\n    auto* oct_roots = allocate<Bank>(fields);")
    start = source.index("        for (int j=0; j<fields; ++j) revised::make_roots")
    end = source.index("    }\n    Phase mixed", start)
    extra = source[start:end].replace("revised::", "oct::").replace("quad_roots", "oct_roots")
    source = source[:end]+extra+source[end:]
    source = source.replace("(roots,quad_roots)", "(roots,quad_roots,oct_roots)")
    return _replace(source, "    check(cudaFree(quad_roots));",
                    "    check(cudaFree(oct_roots));\n    check(cudaFree(quad_roots));")


def configuration(point):
    original = variants.configuration(point)
    soak = variants.soak
    warp = soak.scalar.warp

    class Trial(original):
        name = "gfn-warp-calibrated-"+point
        driver = DRIVER
        files = tuple(f for f in original.files if f != variants.DENSE)+(DRIVER, CARRY, PLAN)
        identity = dict(original.identity, calibration=name)
        success = "PASS CALIBRATED"

        @staticmethod
        def payload():
            from gfn_five_sources import _replace
            import gfn_warp_octet as octet
            import gfn_warp_scalar as paired

            data = original.payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            data[variants.HARNESS] = harness(data[variants.HARNESS])
            data[warp.HARNESS] = _replace(data[warp.HARNESS], "measure_slice(dense)", "measure_slice(octet)")
            images = data[soak.SOAK].replace("dense", "octet")
            images = _replace(images, "    for (int round=0; round<12; ++round) {\n", CALIBRATE)
            data[soak.SOAK] = _replace(images, "    check(cudaFree(storage));",
                                       "    calibrate(4);\n    check(cudaFree(storage));")

            combined = warp.combined_layout(paired.layout(), octet.layout())
            start = combined.index("namespace warp_detail {")
            end = combined.index("} // namespace warp_detail")+len("} // namespace warp_detail")
            oct_kernels = combined[start:end].replace("warp_detail", "oct_detail")
            layout = "gfn_pair_transform.cuh"
            anchor = "} // namespace warp_detail"
            data[layout] = _replace(data[layout], anchor, anchor+"\n"+oct_kernels)
            del data[variants.DENSE]
            data[CARRY] = _replace(data[variants.QUAD].replace("quad_carry", "oct_carry"),
                                   variants.PLAN, PLAN)
            shift, d, _ = warp.grid.CASES[point]
            data[PLAN] = octet.quartet.plan(d, shift, omitted_scale=4)
            unit = "gfn_pair_trial.cu"
            code = _replace(data[unit], variants.DENSE, CARRY)
            data[unit] = _replace(code, original.success, Trial.success)
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        from gfn_inverse_t4 import run_free

        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--point", choices=variants.soak.scalar.warp.grid.CASES, required=True)
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--run", action="store_true", help="run one supervised free T4 trial")
        mode.add_argument("--status", action="store_true", help="read the Colab usage meter")
        mode.add_argument("--verify", nargs="?", const="", metavar="ATTEMPT")
        args = parser.parse_args()
        trial = configuration(args.point)
        if args.run:
            run_free(trial)
        else:
            sys.argv[1:] = []
            if args.status:
                sys.argv.append("--status")
            if args.verify is not None:
                sys.argv.extend(["--verify", args.verify])
            gfn_t4.main(trial, __doc__)
