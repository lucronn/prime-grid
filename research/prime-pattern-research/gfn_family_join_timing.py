"""Check the bias-free linked prime-test build and request a single free T4 pilot."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_family_four_timing as prior
import gfn_t4


DRIVER = Path(__file__).name
MODE = "plus_both"
KERNELS = {
    "B.middle": "117179b54405b7360de512dcaff1c949f418aaaad6443c968ebad63a76799075",
    "B.exit1": "549179e311e1455195a0026bd91cb13105a490b0ad78d87608ff7e5054fb3bae",
    "B.exit3": "d1ef98fff5bd764628c6096aeeead89c65f27e89f93a9a57feb020eca9102e13",
    "B.pipeline1": "08b52bad3de1ac74d530f86ab020923704a564a9812a36cd7d852e9eda702455",
    "B.pipeline3": "84bb9fdd25b922a8b711878849cf20b1c6df6641873b620aad578dda5ffa085c",
}


class Trial(prior.Trial):
    name = "gfn-family-join-timing"
    identity = dict(prior.Trial.identity, calibration=name, decoder=MODE)
    driver = DRIVER
    files = (*prior.Trial.files, DRIVER)

    @staticmethod
    def payload():
        from gfn_discovery_direct_kernel import CARRY
        from gfn_family_join_bias import linked, rounded, variant
        from gfn_five_sources import _replace

        data = prior.payload()
        data[DRIVER] = Path(__file__).read_text()
        old = linked(prior.RADIX, False)
        new = variant(old, MODE)
        assert new.keys() == old.keys()
        assert {k for k in old if new[k] != old[k]} == {rounded.LAYOUT, CARRY}
        # Each expanded translation unit contains the complete body following
        # the last include. The control uses a separate header and namespace.
        for key in (rounded.LAYOUT, CARRY):
            prefix, old_body = old[key].rsplit("#include ", 1)
            prefix += "#include "+old_body.split("\n", 1)[0]+"\n"
            assert new[key].startswith(prefix)
            for unit in ("fourth.h", "proposal.cu"):
                data[unit] = _replace(data[unit], old[key][len(prefix):], new[key][len(prefix):])
        # Pin all 14 kernels in the worker as well as the offline verifier.
        data[prior.ELF] += "\nTEXT.update("+repr(KERNELS)+")\n"
        return data


def isolated(data, report=None):
    """Run the packaged verifier from fresh local sources, including the new text pins."""
    script = f"""
import sys, json
from gfn_family_join_timing import Trial
from gfn_family_four_timing_elf import TEXT, PREFIXES, validate
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert TEXT.keys() == PREFIXES.keys()
if {report is not None}:
    validate(json.load(sys.stdin))
"""
    with TemporaryDirectory() as tmp:
        for name, body in data.items():
            (Path(tmp)/name).write_text(body)
        run([sys.executable, "-B", "-E", "-S", "-c", script], input=json.dumps(report),
            text=True, cwd=tmp, check=True, timeout=20)


def build_only():
    """Run inside the staged Linux compiler folder with the toolkit on PATH."""
    from gfn_family_four_timing_elf import inspect_device

    data = {name: Path(name).read_text() for name in Trial.files}
    report = dict(Trial.identity)

    def execute(label, command):
        result = run(command, capture_output=True, text=True, timeout=180)
        if result.returncode:
            print(result.stderr[-1500:])
            result.check_returncode()
        report[label] = result.stdout
        report[label+"_stderr"] = result.stderr
        report[label+"_exit"] = result.returncode

    execute("version", ["nvcc", "--version"])
    execute("build", Trial.build("g++-13", False))
    inspect_device(report, execute)
    isolated(data, report)
    print("Integrated binary matches all 14 timed kernels and both dispatch slots")


def verify(data, attempt):
    from gfn_family_four_timing_score import assess
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {name: sha256(body.encode()).hexdigest() for name, body in data.items()}
    isolated(data, report)
    print("Verified", attempt, receipt["report_sha256"], "billed CU", ledger["metered"])
    return assess(report["trial"])


def main():
    if not __debug__:
        raise RuntimeError("Enable source and timing checks")
    if "--remote" in sys.argv or sys.argv[1:] == ["--status"]:
        return gfn_t4.main(Trial, __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--stage", type=Path)
    mode.add_argument("--build-only", action="store_true")
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--run", metavar="MANIFEST")
    args = cli.parse_args()
    if args.build_only:
        return build_only()
    from gfn_discovery_match_t4 import manifest
    from gfn_family_four_timing_score import self_test

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", digest)
    if args.verify:
        return verify(data, args.verify)
    isolated(data)
    prior.preflight(data)
    self_test()
    if args.stage:
        args.stage.mkdir()
        for name, body in data.items():
            (args.stage/name).write_text(body)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run == digest, "source changed since preflight")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        verify(data, report["attempt"])


if __name__ == "__main__":
    main()
