"""Time two GFN middle kernels inside otherwise identical verified intervals."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_ring_sustained_t4 as sustained
import gfn_t4


DRIVER = Path(__file__).name
LAYOUT = "gfn_pair_transform.cuh"


def combined(original):
    """The octet arms operate on the same signed representatives and root bank."""
    import gfn_warp_scalar as paired
    from gfn_direct_sass import fixed
    from gfn_five_sources import _replace
    from gfn_ring_alternative import middle_layout
    from gfn_warp_floor import layout
    from gfn_warp_t4 import combined_layout

    changed = fixed(middle_layout(layout(forward=True, inverse=True)), direct=False)
    extra = combined_layout(paired.layout(), changed)
    start = extra.index("namespace warp_detail {")
    end = extra.index("} // namespace warp_detail")+len("} // namespace warp_detail")
    body = extra[start:end].replace("warp_detail", "fixed_detail")
    marker = "} // namespace oct_detail"
    return _replace(original, marker, marker+"\n"+body)


def timers(source):
    from gfn_five_sources import _replace

    timer = source[source.index("double ring_slice("):]
    timer = _replace(timer, "double ring_slice(", "double fixed_slice(")
    timer = _replace(timer, "kernels::middle<<<", "pair_transform::fixed_detail::middle<<<")
    return source+"\n"+timer


def configuration(point):
    prior = sustained.configuration(point)

    class Trial(prior):
        name = "gfn-fixed-interval-"+point
        driver = DRIVER
        files = (*prior.files, DRIVER)
        identity = dict(prior.identity, calibration=name)
        success = "PASS FIXED INTERVAL"
        window = 780

        @staticmethod
        def payload():
            import gfn_ring_interval_t4 as interval
            from gfn_five_sources import _replace

            data = prior.payload()
            schedule = interval.configuration(point).payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            data[LAYOUT] = combined(data[LAYOUT])
            data[sustained.SEGMENT] = timers(data[sustained.SEGMENT])
            data["gfn_pair_trial.cu"] = _replace(data["gfn_pair_trial.cu"], prior.success, Trial.success)
            for name in ("gfn_pair_common.cuh", "gfn_warp_soak.cuh"):
                data[name] = schedule[name]
            cross = "gfn_warp_cross.cuh"
            data[cross] = _replace(schedule[cross], "arm ? split_slice", "arm ? fixed_slice")
            harness = sustained.prior.variants.HARNESS
            data[harness] = _replace(data[harness], "    ring_resources();",
                                     "    ring_resources();\n"
                                     "    resource(12,pair_transform::fixed_detail::middle,256);")
            # Validate both timers against the independent six-field setup before replay.
            reference = sustained.prior.variants.soak.scalar.warp.HARNESS
            text = _replace(data[reference], "ring_slice(vector,scratch,", "fixed_slice(vector,scratch,")
            data[reference] = _replace(text, "measure_slice(octet)",
                                       "ring_slice(octet,scratch,plan.multiplier+start,count)")
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        cli = ArgumentParser(description=__doc__, allow_abbrev=False)
        cli.add_argument("--point", choices=("one", "four"), required=True)
        mode = cli.add_mutually_exclusive_group(required=True)
        mode.add_argument("--run", action="store_true", help="one supervised free T4")
        mode.add_argument("--status", action="store_true")
        mode.add_argument("--verify", metavar="ATTEMPT")
        args = cli.parse_args()
        trial = configuration(args.point)
        if args.run:
            from gfn_fixed_interval_replay import MANIFESTS
            from gfn_inverse_t4 import run_free
            from gfn_warp_replay import source_manifest

            gfn_t4.require(source_manifest(trial)[1] in MANIFESTS[args.point], "unexpected fixed trial")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
