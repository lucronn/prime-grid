"""One supervised, free T4 comparison of scalar and tensor columns on d=484."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
import sys

import gfn_discovery_middle_reuse_sass as middle
import gfn_family_column_middle_t4 as parent
import gfn_t4


DRIVER = Path(__file__).name
ORDERS = ("SFM", "MFS", "SMF", "FMS", "MFS", "SFM", "FSM", "MSF")
SOURCE = "49b2ce0f130f919ad968ec90827c8549bb9e605386869b9b2641525d76ec1081"
IMAGE = "62f8b03ea60fb776abb310f002a716e6d1e59ad33e7a303ac4b6ad5e8fbe4926"
ADDED = ("gfn_byte_m_segment.cuh", "gfn_byte_f_segment.cuh", "gfn_discovery_byte_fan.cuh",
         "gfn_discovery_byte_panels.inc", "gfn_discovery_byte_resident.cuh")


def canonical_image(image, folder):
    """Only the eight hex digits of the directory-dependent symbol may change."""
    gfn_t4.require(image[5790:5798] == parent.tag(folder), "unexpected column build path")
    canonical = image[:5790] + b"00000000" + image[5798:]
    gfn_t4.require(sha256(canonical).hexdigest() == IMAGE, "linked column module drift")
    return canonical


def inspect(report, execute):
    """Bind all eight kernels, constant data and the three middle functions before launch."""
    gfn_t4.require("V13.0.88" in report["version"], "unexpected CUDA version")
    execute("elf", ["cuobjdump", "--extract-elf", "all", "check"])
    images = [p.read_bytes() for p in gfn_t4.DIR.glob("*.cubin")]
    image, = [b for b in images if b".text._ZN8resident8pipeline" in b]
    canonical = canonical_image(image, str(gfn_t4.DIR))
    report["columns"] = sha256(canonical).hexdigest()
    report["path_tag"] = image[5790:5798].decode("ascii")
    execute("sass", ["cuobjdump", "--dump-sass", "check"])
    report["middle"] = middle.summarize(report.pop("sass"))
    differences = middle.verify(report["middle"])
    gfn_t4.require(not differences, str(differences))


class Trial(parent.Trial):
    name = "gfn-discovery-byte"
    identity = dict(parent.Trial.identity, calibration=name, order=list(ORDERS),
                    reference_end=6364, method="byte-columns")
    driver = DRIVER
    files = tuple(name for name in parent.Trial.files
                  if name not in ("gfn_skipped_segment.cuh", "gfn_negate_segment.cuh")) + ADDED + (DRIVER,)
    window = 660
    success = "PASS BYTE COMPARISON"

    @staticmethod
    def payload():
        from gfn_discovery_byte_compare import sources, ORDERS as generated, SUCCESS
        from gfn_discovery_match_t4 import manifest
        from gfn_five_sources import _replace

        data = sources()
        assert generated == ORDERS and SUCCESS == Trial.success and manifest(data) == SOURCE
        for name in Trial.files:
            if name == "gfn_discovery_joint_case.py":
                data[name] = f"MULTIPLIER = {Trial.identity['multiplier']}\n"
            elif name.endswith(".py"):
                data[name] = (gfn_t4.DIR / name).read_text()
        anchor = '        execute("trial", ["./check"])'
        data[gfn_t4.DRIVER] = _replace(data[gfn_t4.DRIVER], anchor,
            "        from gfn_discovery_byte_t4 import inspect\n        inspect(report, execute)\n" + anchor)
        return data


def preflight(data, original):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_byte_receipt import self_test
    from gfn_discovery_middle_reference import check_header

    check_header(data[parent.first.parent.HEADER])
    self_test(original)
    with TemporaryDirectory() as tmp:
        for name, body in data.items():
            if name.endswith(".py"):
                (Path(tmp)/name).write_text(body)
        worker = f"""from gfn_discovery_byte_t4 import Trial, inspect
assert Trial.files == {Trial.files!r} and Trial.identity == {Trial.identity!r}
assert Trial.build('g++-13', True) == {Trial.build('g++-13', True)!r}
assert Trial.build('g++', False) == {Trial.build('g++', False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=tmp, check=True, timeout=12)


def verify(attempt, original):
    from gfn_discovery_byte_receipt import assess
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_reference import check_header
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    record, = ledger["history"]
    assert record["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    data = Trial.payload()
    check_header(data[parent.first.parent.HEADER])
    assert report["attempt"] == attempt
    assert report["source"] == {name:sha256(body.encode()).hexdigest() for name, body in data.items()}
    assert "V13.0.88" in report["version"] and report["elf_exit"] == report["sass_exit"] == 0
    parent.registers(report["build_stderr"])
    assert not middle.verify(report["middle"])
    path = "/content/eff-mfaktc-band-"+record["notebook"]+"/quartic-trial"
    assert report["columns"] == IMAGE and report["path_tag"] == parent.tag(path).decode("ascii")
    print("Attempt, receipt, manifest", attempt, record["report_sha256"], manifest(data))
    print("Build, trial, receipt, release seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], record["received"]-record["started"],
          record["released"]-record["started"], len(record["meter_checks"]),
          ledger["elapsed_estimate"], ledger["metered"])
    return assess(report, original, ORDERS)


def main():
    gfn_t4.require(__debug__, "enable verification")
    if "--remote" in sys.argv or sys.argv[1:] == ["--status"]:
        return gfn_t4.main(Trial, __doc__)
    from gfn_discovery_match_t4 import manifest
    from gfn_family_column_forty_connected import reference

    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = cli.parse_args()
    original = reference()
    attempt = args.verify
    if not attempt:
        data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
        digest = manifest(data)
        print("Manifest", digest)
        preflight(data, original)
        if not args.run:
            return
        from gfn_inverse_t4 import run_free
        gfn_t4.require(digest == args.run, "source changed since preflight")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        attempt = report["attempt"]
    for arm, result in verify(attempt, original).items():
        if result[0]:
            from gfn_discovery_byte_price import evaluate_runs
            print(arm, "qualifies for confirmation", evaluate_runs(result))
        else:
            print(arm, "failed timing comparison")


if __name__ == "__main__":
    main()
