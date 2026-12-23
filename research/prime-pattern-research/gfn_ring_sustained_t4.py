"""Compare ordinary floor, cooperative and two paired controls on a free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_t4
import gfn_warp_floor_t4 as prior


DRIVER = Path(__file__).name
KERNEL = "gfn_ring_kernel.cuh"
SEGMENT = "gfn_ring_segment.cuh"
ROUNDS = 20
WARMUP = ROUNDS-6


def layout():
    """Use one set of octet roots and transforms for both O and V."""
    import gfn_ring_t4 as probe
    import gfn_warp_floor as floor
    import gfn_warp_scalar as paired
    from gfn_warp_t4 import combined_layout

    octet = probe.columns(floor.layout(forward=True, inverse=True))
    return combined_layout(paired.layout(), octet).replace("warp_detail", "oct_detail")


def harness(source):
    from gfn_five_sources import _replace

    # Seed and prefix use ordinary steps. Only the multiple-step timers
    # dispatch to ring_slice. The signed input and output have the same ABI.
    start = source.index("struct Vector : Signed")
    end = source.index("struct Phase {", start)
    source = source[:start]+"using Vector = Octet;\n\n"+source[end:]
    source = _replace(source, "    Vector vector;",
                      "    Vector vector;\n    U* scratch = allocate<U>(ring::scratch_words);")
    start = source.index("    namespace revised = pair_transform::floor_detail;")
    end = source.index("    using Bank", start)
    source = source[:start]+"    ring_resources();\n\n"+source[end:]
    return _replace(source, "    soak(mixed,plain,b);", """    soak(mixed,plain,b);
    check(cudaFree(plain.scratch));
    check(cudaFree(mixed.scratch));""")


def snapshots(source):
    from gfn_five_sources import _replace

    source = _replace(source, "block<3;", "block<4;")
    gfn_t4.require(source.count("if (block==2)") == 2, "unexpected snapshot endpoints")
    source = source.replace("if (block==2)", "if (block==3)")
    source = _replace(source, "Block(phase,2)", "Block(phase,3)")
    return _replace(source, "round<14;", f"round<{ROUNDS};")


def configuration(point):
    original = prior.configuration(point)
    variants = prior.variants
    warp = variants.soak.scalar.warp

    class Trial(original):
        name = "gfn-ring-sustained-"+point
        driver = DRIVER
        files = (*original.files, DRIVER, KERNEL, SEGMENT)
        identity = dict(original.identity, calibration=name)
        success = "PASS RING SUSTAINED"
        window = 720

        @staticmethod
        def payload():
            import gfn_ring_t4 as probe
            from gfn_five_sources import _replace

            data = original.payload()
            for name in (DRIVER, KERNEL, SEGMENT):
                data[name] = (gfn_t4.DIR/name).read_text()
            data[KERNEL] = data[KERNEL].replace("dither_carry", "oct_carry").replace(
                "pair_transform::detail::ring_columns", "pair_transform::oct_detail::ring_columns")
            data["gfn_pair_transform.cuh"] = layout()
            data["gfn_oct_carry.cuh"] = probe.carry(data["gfn_oct_carry.cuh"])
            data[variants.HARNESS] = harness(data[variants.HARNESS])
            data[variants.soak.SOAK] = snapshots(data[variants.soak.SOAK])
            # Stop one plain step before the last checkpoint so the fourth
            # block has equal slices on both validation and snapshot paths.
            common = "gfn_pair_common.cuh"
            data[common] = _replace(data[common], "384+(index==3)", "384")
            data[warp.HARNESS] = _replace(
                data[warp.HARNESS], "measure_slice(vector)",
                "ring_slice(vector,scratch,plan.multiplier+start,count)")
            cross = prior.vector.CROSS
            data[cross] = _replace(data[cross], "measure(current.vector)",
                                   "ring_slice(current.vector,current.scratch,plan.multiplier+part*count,count)")
            # At every snapshot check O vs V as well as P vs Q.
            data[cross] = _replace(data[cross],
                                   "current.octet.input,current.duplicate.input,current.vector.input",
                                   "current.vector.input,current.duplicate.input,current.octet.input")
            unit = "gfn_pair_trial.cu"
            source = _replace(data[unit], "namespace pair_trial {",
                              f'#include "{KERNEL}"\n\nnamespace pair_trial {{')
            source = _replace(source, f'#include "{variants.HARNESS}"',
                              f'#include "{SEGMENT}"\n#include "{variants.HARNESS}"')
            data[unit] = _replace(source, original.success, Trial.success)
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
        mode.add_argument("--status", action="store_true", help="read the usage meter")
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
