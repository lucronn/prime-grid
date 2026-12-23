"""Compare floor and rounded vector octets on a later independently checked GFN block."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_t4
import gfn_warp_vector_t4 as vector
from gfn_warp_vector_t4 import variants


DRIVER = Path(__file__).name
SENSOR = "gfn_warp_sensor.cuh"


def combined():
    """The two octets use the same precomputed roots and recovery weights."""
    import gfn_warp_floor as floor
    import gfn_warp_scalar as paired
    from gfn_five_sources import _replace

    baseline = paired.layout()
    original = floor.vector.layout(floor.octet.layout())
    revised = floor.layout(forward=True, inverse=True)
    warp = variants.soak.scalar.warp
    data = warp.combined_layout(baseline, original).replace("warp_detail", "oct_detail")
    extra = warp.combined_layout(baseline, revised).replace("warp_detail", "floor_detail")
    start = extra.index("namespace floor_detail {")
    end = extra.index("} // namespace floor_detail")+len("} // namespace floor_detail")
    anchor = "} // namespace oct_detail"
    return _replace(data, anchor, anchor+"\n"+extra[start:end])


def harness(source):
    from gfn_five_sources import _replace

    start = source.index("struct Vector : Signed")
    end = source.index("struct Phase {", start)
    branch = _replace(source[start:end], "pair_transform::oct_detail", "pair_transform::floor_detail")
    branch = _replace(branch, "pair_transform::vec_detail::middle", "kernels::middle")
    source = source[:start]+branch+source[end:]
    return _replace(source, "    resource(10,pair_transform::vec_detail::middle,256);",
                    """    namespace revised = pair_transform::floor_detail;
    resource(10,revised::columns<false>,512);
    resource(11,revised::columns<true>,512);
    resource(12,revised::middle,256);""")


def snapshots(source):
    from gfn_five_sources import _replace

    source = _replace(source, "for (int block=0; block<2;", "for (int block=0; block<3;")
    if source.count("if (block==1)") != 2:
        raise ValueError("unexpected verified endpoints")
    source = source.replace("if (block==1)", "if (block==2)")
    source = _replace(source, "    for (int round=0; round<10;", """    GpuSensor sensor;
    for (int round=0; round<14;""")
    return _replace(source, "            four_way(current,Block(phase,1),",
                    """            sensor.sample(round,phase);
            four_way(current,Block(phase,2),""")


def configuration(point):
    original = vector.configuration(point)

    class Trial(original):
        name = "gfn-warp-floor-"+point
        driver = DRIVER
        files = (*original.files, DRIVER, SENSOR)
        identity = dict(original.identity, calibration=name)
        success = "PASS FLOOR"
        window = 555

        @staticmethod
        def payload():
            from gfn_five_sources import _replace

            data = original.payload()
            for name in (DRIVER, SENSOR):
                data[name] = (gfn_t4.DIR/name).read_text()
            data["gfn_pair_transform.cuh"] = combined()
            data[variants.HARNESS] = harness(data[variants.HARNESS])
            data[variants.soak.SOAK] = snapshots(data[variants.soak.SOAK])

            # New representatives may differ by multiples of q. Each octet
            # must reproduce its own checked endpoint. Q must still match P.
            cross = _replace(data[vector.CROSS], "current.vector.input,current.duplicate.input,current.octet.input",
                             "current.octet.input,current.duplicate.input,current.vector.input")
            data[vector.CROSS] = '#include "'+SENSOR+'"\n'+cross.replace("reversed", "duplicate")
            unit = "gfn_pair_trial.cu"
            data[unit] = "#include <dlfcn.h>\n"+_replace(data[unit], original.success, Trial.success)
            return data

        @staticmethod
        def build(compiler, local_gmp):
            return [*original.build(compiler, local_gmp), "-ldl"]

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
