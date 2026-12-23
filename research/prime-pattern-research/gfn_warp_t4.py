"""Compare two GFN controls and a warp exchange on one supervised free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_grid_t4 as grid
import gfn_t4

DRIVER = Path(__file__).name
HARNESS = "gfn_warp_trial.cuh"


def combined_layout(original, revised):
    """Share the exact rounded roots and isolate the two sets of CUDA kernels."""
    from gfn_five_sources import _replace

    start, end = "namespace detail {", "} // namespace detail"
    common, body = revised.split(start)
    detail, suffix = body.split(end)
    if not original.startswith(common+start) or not original.endswith(end+suffix):
        raise ValueError("warp transform changed the common bank layout or launches")
    if original == revised:
        raise ValueError("warp transform duplicates the control")
    return _replace(original, end, end+"\nnamespace warp_detail {"+detail+"} // namespace warp_detail")


def harness():
    from gfn_five_sources import _replace

    source = (gfn_t4.DIR/"gfn_inverse_trial.cuh").read_text()
    start = source.index("struct Scaled")
    end = source.index("struct Phase {")
    branch = source[start:end].replace("pair_transform::detail", "pair_transform::warp_detail")
    branch = _replace(branch, "columns<true,true>", "columns<true>")
    branch = _replace(branch, "scale_carry::", "pair_carry::")
    source = source[:start]+branch+source[end:]
    source = source.replace("Scaled", "Warp").replace("scaled", "warp")
    start = source.index("    resource(5,")
    end = source.index("    auto* roots", start)
    return source[:start]+"""    namespace revised = pair_transform::warp_detail;
    resource(5,revised::columns<false>,512);
    resource(6,revised::columns<true>,512);
    resource(7,revised::middle,256);
"""+source[end:]


def configuration(point):
    original = grid.configuration(point)

    class Trial(original):
        name = "gfn-warp-"+point
        driver = DRIVER
        files = (*original.files, DRIVER, HARNESS)
        identity = dict(original.identity, calibration=name)
        window = 330
        success = "PASS WARP"

        @staticmethod
        def payload():
            from gfn_five_sources import _replace
            import gfn_warp_exchange

            data = original.payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            data[HARNESS] = harness()
            layout = "gfn_pair_transform.cuh"
            data[layout] = combined_layout(data[layout], gfn_warp_exchange.layout())
            code = data["gfn_pair_trial.cu"]
            start = code.index("struct Phase {")
            end = code.index("} // namespace pair_trial", start)
            code = code[:start]+f'#include "{HARNESS}"\n'+code[end:]
            data["gfn_pair_trial.cu"] = _replace(code, "PASS TRANSITION", Trial.success)
            data[gfn_t4.DRIVER] = _replace(data[gfn_t4.DRIVER], "task.stderr[-16000:]",
                                           "task.stderr[-64000:]")
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        from gfn_inverse_t4 import run_free

        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--point", choices=grid.CASES, required=True)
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
