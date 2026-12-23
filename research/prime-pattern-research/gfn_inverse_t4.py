"""Compare original, signed and inverse-scaled GFN squares on a supervised free T4."""

from argparse import ArgumentParser
from pathlib import Path
import signal
import sys

import gfn_grid_t4 as grid
import gfn_t4


DRIVER = Path(__file__).name
HARNESS = "gfn_inverse_trial.cuh"
CARRY = "gfn_scale_carry.cuh"


def shared_layout(source):
    """Both signed arms use the same roots, forward and middle kernels."""
    from gfn_five_sources import _replace
    import gfn_inverse_scale as experiment

    if source != experiment.rounded.layout():
        raise ValueError("grid layout differs from the checked rounded transform")
    source = experiment.layout()
    source = _replace(source, "template<bool Inverse, int Levels, int Base>",
                      "template<bool Inverse, int Levels, int Base, bool Scaled=false>")
    source = _replace(source, "if constexpr (Base==1)", "if constexpr (Base==1 && Scaled)")
    source = _replace(source, "template<bool Inverse>\n__global__",
                      "template<bool Inverse, bool Scaled=false>\n__global__")
    return _replace(source, "run<true,1,1>", "run<true,1,1,Scaled>")


def configuration(point):
    original = grid.configuration(point)

    class Trial(original):
        name = "gfn-inverse-"+point
        driver = DRIVER
        files = (*original.files, DRIVER, HARNESS, CARRY)
        identity = dict(original.identity, calibration=name)
        window = 330
        success = "PASS INVERSE"

        @staticmethod
        def payload():
            from gfn_five_sources import _replace
            import gfn_inverse_scale as experiment

            data = original.payload()
            for name in (DRIVER, HARNESS):
                data[name] = (gfn_t4.DIR/name).read_text()
            data[CARRY] = experiment.carry_source(data["gfn_pair_carry.cuh"]).replace(
                "namespace pair_carry", "namespace scale_carry")
            layout = "gfn_pair_transform.cuh"
            data[layout] = shared_layout(data[layout])
            code = data["gfn_pair_trial.cu"]
            code = _replace(code, '#include "gfn_pair_carry.cuh"',
                            '#include "gfn_pair_carry.cuh"\n#include "gfn_scale_carry.cuh"')
            start = code.index("struct Phase {")
            end = code.index("} // namespace pair_trial", start)
            code = code[:start]+'#include "gfn_inverse_trial.cuh"\n'+code[end:]
            data["gfn_pair_trial.cu"] = _replace(code, "PASS TRANSITION", Trial.success)
            # Keep all eight kernel resource reports, including the first kernels built.
            data[gfn_t4.DRIVER] = _replace(data[gfn_t4.DRIVER], "task.stderr[-16000:]",
                                           "task.stderr[-64000:]")
            return data

    return Trial


def run_free(trial):
    from mersenne_guarded_replay import RACE
    from mersenne_native_t4 import transport

    class FreeTrial(transport.Colab):
        def create(self, active):
            gfn_t4.require(active["zero_balance"] and active["initial_meter"]["balance"] == 0,
                           "inverse comparison requires free Colab")
            return super().create(active)

    if not __debug__:
        raise RuntimeError("enable trial checks")
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    client = FreeTrial("eff-"+trial.name, "T4")
    gfn_t4.require(client.meter()["balance"] == 0, "inverse comparison requires free Colab")
    return gfn_t4.run_once(RACE/("cuda-"+trial.name), gfn_t4.supervisor(trial), client)


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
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
