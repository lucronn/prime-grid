"""Run a single d=484 confirmation with a fixed connected warmup."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_discovery_joint_t4 as joint
import gfn_t4


DRIVER = Path(__file__).name
HEAT = "gfn_discovery_preheat.cuh"
PARENT = joint.configuration(484)


class Trial(PARENT):
    name = "gfn-discovery-preheat-484"
    driver = DRIVER
    files = (*PARENT.files, DRIVER, HEAT)
    identity = dict(PARENT.identity, calibration=name, unscored_steps=19_008)
    success = "PASS CONNECTED PREHEAT"

    @staticmethod
    def payload():
        from gfn_discovery_joint_receipt import MANIFESTS
        from gfn_discovery_match_t4 import manifest
        from gfn_five_sources import _replace

        data = PARENT.payload()
        gfn_t4.require(manifest(data)==MANIFESTS[484], "replication parent source drift")
        data[DRIVER] = Path(__file__).read_text()
        data[HEAT] = (gfn_t4.DIR/HEAT).read_text()
        body = data[joint.parent.UNIT]
        body = _replace(body, "void experiment() {", f'#include "{HEAT}"\n\nvoid experiment() {{')
        body = _replace(body, "    publication::GpuSensor sensor;",
                        "    publication::GpuSensor sensor;\n"
                        "    Preheat connected;\n"
                        "    connected.run(challenger,sensor);")
        body = _replace(body, "    trial.reset();", "    connected.verify();\n    trial.reset();")
        data[joint.parent.UNIT] = _replace(body, PARENT.success, Trial.success)
        return data


def preflight(data):
    from subprocess import run
    from tempfile import TemporaryDirectory

    # Compile the complete new unit against the pinned parent prefix and kernels.
    joint.preflight(PARENT, data)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            if name.endswith(".py"):
                (folder/name).write_text(body)
        check = f"""
from gfn_discovery_preheat_t4 import Trial
assert Trial.identity == {Trial.identity!r}
assert Trial.files == {Trial.files!r}
assert Trial.window == 840 and Trial.driver == {DRIVER!r}
assert Trial.build('g++-13', True) == {Trial.build('g++-13', True)!r}
assert Trial.build('g++', False) == {Trial.build('g++', False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", check], cwd=folder, check=True, timeout=20)
    print("Isolated preheat worker and both GMP build plans passed")


def main():
    gfn_t4.require(__debug__, "enable trial checks")
    if "--remote" in sys.argv or sys.argv[1:]==["--status"]:
        return gfn_t4.main(Trial, __doc__)

    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--run", action="store_true")
    args = cli.parse_args()
    from gfn_discovery_match_t4 import manifest

    if args.verify:
        from gfn_discovery_preheat_receipt import verify
        return verify(args.verify)
    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", len(data), digest)
    if args.run:
        from gfn_inverse_t4 import run_free
        from gfn_discovery_preheat_receipt import MANIFEST, verify

        gfn_t4.require(digest==MANIFEST, "unregistered preheat trial")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])
    preflight(data)


if __name__ == "__main__":
    main()
