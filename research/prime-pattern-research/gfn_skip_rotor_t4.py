"""Compare the fixed-pitch four-slot layout with the original ring on a free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_skip_held_t4 as held
import gfn_t4


DRIVER = Path(__file__).name


def install_flat(data, point):
    """Replace only the scaled ring and size the shared trial buffer for both arms."""
    import gfn_skip_rotor as rotor
    from gfn_five_sources import _replace

    def integrated(body):
        for original, revised in (("pair_transform", "skip_transform"), ("oriented", "skip_oriented"),
                                  ("dither_carry", "skip_carry"), ("dither_plan", "skip_plan"),
                                  ("gfn_ring_kernel", "gfn_skip_ring"), ("namespace ring", "namespace skip_ring")):
            body = body.replace(original, revised)
        return body

    raw = rotor.held.sources("raw", point)
    flat = rotor.sources("flat", point)
    ring = rotor.held.front.RING
    assert raw.keys() == flat.keys() and {k for k in raw if raw[k] != flat[k]} == {ring}
    assert data["gfn_skip_ring.cuh"] == integrated(raw[ring])
    data["gfn_skip_ring.cuh"] = integrated(flat[ring])
    harness = "gfn_warp_variants.cuh"
    body = _replace(data[harness], "allocate<U>(ring::scratch_words)",
                    "allocate<U>(skip_ring::scratch_words)")
    data[harness] = _replace(body, "static_assert(ring::scratch_words == skip_ring::scratch_words);",
                             "static_assert(ring::scratch_words == 540672 && skip_ring::scratch_words == 720896);")


def configuration(point):
    prior = held.configuration(point)

    class Trial(prior):
        name = "gfn-skip-rotor-"+point
        driver = DRIVER
        files = (*prior.files, DRIVER)
        identity = dict(prior.identity, calibration=name)
        success = "PASS SKIP ROTOR"

        @staticmethod
        def payload():
            from gfn_five_sources import _replace

            data = prior.payload()
            install_flat(data, point)
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            unit = "gfn_pair_trial.cu"
            data[unit] = _replace(data[unit], prior.success, Trial.success)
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
        mode.add_argument("--run", action="store_true")
        mode.add_argument("--status", action="store_true")
        mode.add_argument("--verify", metavar="ATTEMPT")
        args = cli.parse_args()
        trial = configuration(args.point)
        if args.run:
            from gfn_inverse_t4 import run_free
            from gfn_skip_rotor_replay import MANIFESTS
            from gfn_warp_replay import source_manifest

            gfn_t4.require(source_manifest(trial)[1] in MANIFESTS[args.point], "unexpected rotor trial")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
