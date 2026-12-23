"""Compare K, N and B on identical staged columns with a known d=484 composite."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from zlib import crc32

import gfn_discovery_middle_reuse_sass as native
import gfn_family_column_confirm as confirm
from gfn_family_column_confirm import first
import gfn_t4


DRIVER = Path(__file__).name
SASS = "gfn_discovery_middle_reuse_sass.py"
ORDERS = ("KBN", "NBK", "KNB", "BNK", "NBK", "KBN", "BKN", "NKB")
SOURCE = "39fbdb0ebc615831b60580706af337cd13f939ca82a9ce5e2a3f4a354e0bc80a"
IMAGE = "82a856cd876d7a4cc55b3ab94354735fe7430428ba303a455548abbe3bc4f1ba"


def tag(folder):
    return f"{crc32((folder+'/'+first.ENTRY).encode()):08x}".encode()


def inspect_middle(report, execute):
    """Check the entire linked column module and all three middle schedules before timing."""
    images = (p.read_bytes() for p in gfn_t4.DIR.glob("*.cubin"))
    image, = [data for data in images if b".text._ZN8resident8pipeline" in data]
    gfn_t4.require(report["module"] == sha256(image).hexdigest(), "column image mismatch")
    gfn_t4.require(image[3169:3177] == tag(str(gfn_t4.DIR)), "unexpected CUDA path")
    canonical = image[:3169] + b"00000000" + image[3177:]
    gfn_t4.require(sha256(canonical).hexdigest() == IMAGE, "column data or code drift")
    execute("sass", ["cuobjdump", "--dump-sass", "check"])
    report["middle"] = native.summarize(report.pop("sass"))
    differences = native.verify(report["middle"])
    gfn_t4.require(not differences, str(differences))


class Trial(confirm.Trial):
    name = "gfn-family-column-middle"
    identity = dict(confirm.Trial.identity, calibration=name, order=list(ORDERS),
                    scored_steps=28512, method="staged-middle", seed=20261223013)
    driver = DRIVER
    files = (*confirm.Trial.files, DRIVER, SASS, "gfn_reuse_transform.cuh",
             "gfn_negate_segment.cuh", "gfn_both_segment.cuh")
    success = "PASS STAGED MIDDLE"
    window = 570

    @classmethod
    def payload(cls):
        import gfn_family_column_middle as middle
        from gfn_discovery_match_t4 import manifest
        from gfn_five_sources import _replace

        data = middle.sources()
        assert manifest(data) == SOURCE and middle.SUCCESS == Trial.success
        assert ORDERS == middle.middle.ORDERS and middle.SEED == Trial.identity["seed"]
        with redirect_stdout(None):
            parent = confirm.Trial.payload()
        data.update({name: body for name, body in parent.items() if name.endswith(".py")})
        for name in (DRIVER, SASS):
            data[name] = (gfn_t4.DIR/name).read_text()
        hook = "        inspect_module(report,execute)"
        data[gfn_t4.DRIVER] = _replace(data[gfn_t4.DRIVER], hook, hook + """
        from gfn_family_column_middle_t4 import inspect_middle
        inspect_middle(report, execute)""")
        return data


def registers(build):
    """Keep the original checks for the unused global pipelines and all the middle kernels."""
    from gfn_discovery_middle_reuse_receipt import registers as middle
    from gfn_discovery_resident_receipt import registers as columns

    assert middle(build) == {arm: [64, 64] for arm in "KNB"}
    assert columns(build) == {"K": [64, 64], "R": [60, 60]}
    for arm, count in (("K", 80), ("N", 79), ("B", 80)):
        pattern = rf"Function properties for {native.SYMBOLS[arm]}\n[^\n]*\n[^\n]*Used (\d+) registers\b"
        assert re.findall(pattern, build) == [str(count)]
    return {arm: [60, 60] for arm in "KNB"}


def canonical(original):
    lines = original["trial"].splitlines()[-6:-1]
    assert [int(line.split()[1]) for line in lines] == list(confirm.ENDS)
    return [lines[0]]*2 + [line for line in lines[1:] for _ in range(4)]


def assess(trial, report, original):
    from gfn_discovery_middle_reuse_receipt import pooled
    from gfn_discovery_signed_middle_receipt import assess_rows, read
    from gfn_family_column_middle_recount import recount

    assert report["attempt"] != original["attempt"]
    lines = report["trial"].splitlines()
    assert lines[-19:] == [*canonical(original), trial.success], "wrong canonical state"
    clean = dict(report, trial="\n".join(lines[:-19]+[trial.success]))
    orders = tuple(trial.identity["order"])
    with localcontext() as context:
        context.prec = 60
        measurements = read(clean, orders=orders, success=trial.success, registers=registers,
                            reference_end=confirm.REFERENCE_END)
        times = assess_rows(*measurements, orders=orders)
        totals = pooled(*measurements[:2])
        exact = recount(report["trial"], orders, trial_seconds=report["trial_seconds"])

        def decimal(x):
            return Decimal(x.numerator)/x.denominator

        for arm in "NB":
            passed, ratio, peak, setup, fees = exact[arm]
            eligible, *costs = times[arm]
            inclusive = totals[arm][2] < totals["K"][2]
            assert passed == (eligible and inclusive)
            assert costs == [decimal(ratio), decimal(peak), decimal(setup), tuple(map(decimal, fees))]
            print(arm, "inclusive saving %", 100*(1-totals[arm][2]/totals["K"][2]))
    print("All 18 canonical digests and both independent clock recounts agree")
    return exact


def replay_column(path, digest):
    from gfn_family_column_review import CANONICAL, check_image
    from mersenne_guarded_replay import RACE

    original = (RACE/"cuda-gfn-family-column-offline"/"arbitrary.cubin").read_bytes()
    assert sha256(original).hexdigest() == "5321849dc8ee8ec40fb34b5176eba90e3cfe08c4caecbf06817f706c15f859f8"
    expected = original[:3169]+tag(path)+original[3177:]
    checked = check_image(expected, path, digest)
    assert sha256(checked).hexdigest() == CANONICAL == IMAGE


def preflight(trial, data, original):
    from subprocess import run
    from tempfile import TemporaryDirectory
    import gfn_family_column_middle as middle
    from gfn_family_column_middle_recount import self_test
    from gfn_discovery_middle_reuse_receipt import fixture, SUCCESS

    with TemporaryDirectory() as tmp:
        for name, body in data.items():
            if name.endswith(".py"):
                (Path(tmp)/name).write_text(body)
        worker = f"""from {Path(trial.driver).stem} import Trial
from gfn_family_column_middle_t4 import inspect_middle
from gfn_family_column_connected import inspect_module
assert Trial.files == {trial.files!r} and Trial.identity == {trial.identity!r}
assert Trial.driver == {trial.driver!r} and Trial.window == {trial.window}
assert Trial.build('g++-13', True) == {trial.build('g++-13', True)!r}
assert Trial.build('g++', False) == {trial.build('g++', False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=tmp, check=True, timeout=16)

    replay_column("/tmp/compact", "5321849dc8ee8ec40fb34b5176eba90e3cfe08c4caecbf06817f706c15f859f8")
    self_test()
    sample = fixture()
    log = original["build_stderr"]
    for arm, regs in (("N", 79), ("B", 80)):
        log += (f"\nFunction properties for {native.SYMBOLS[arm]}\n"
                "    0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                f"    Used {regs} registers, 17408 bytes smem\n")
    sample.update(attempt="synthetic", build_stderr=log)
    lines = []
    for line in sample["trial"].splitlines():
        if line.startswith(("REFERENCE 3197 ", "REFERENCE 4781 ")):
            continue
        if line.startswith("KERNEL "):
            line = line.replace(" 64 ", " 60 ")
        if re.match(r"VERIFIED [4567] ", line):
            line = line.replace("VERIFIED", "PAIRED")
        if line == SUCCESS:
            lines.extend(canonical(original))
            line = trial.success
        lines.append(line)
    sample["trial"] = "\n".join(lines)
    with redirect_stdout(None):
        exact = assess(trial, sample, original)
    assert all(result[0] for result in exact.values())
    print("Staged K/N/B native resources, chronology, clocks and charges passed on synthetic input")
    middle.audit(data)


def verify(trial, attempt, original):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_reference import check_header
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    record, = ledger["history"]
    assert record["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
        data = trial.payload()
        check_header(data[first.parent.HEADER])
    assert report["attempt"] == attempt
    assert report["source"] == {name:sha256(body.encode()).hexdigest() for name, body in data.items()}
    assert "V13.0.88" in report["version"] and report["elf_exit"] == report["sass_exit"] == 0
    assert report["kernels"] == first.EXPECTED and report["dispatch"] == original["dispatch"]
    assert report["sass_seconds"] > 0 and not native.verify(report["middle"])
    path = "/content/eff-mfaktc-band-"+record["notebook"]+"/quartic-trial"
    replay_column(path, report["module"])
    print("Attempt, receipt, manifest", attempt, record["report_sha256"], manifest(data))
    print("Build, trial, receipt, release seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], record["received"]-record["started"],
          record["released"]-record["started"], len(record["meter_checks"]),
          ledger["elapsed_estimate"], ledger["metered"])
    return assess(trial, report, original)


def main():
    gfn_t4.require(__debug__, "enable trial checks")
    if "--remote" in sys.argv or sys.argv[1:] == ["--status"]:
        return gfn_t4.main(Trial, __doc__)
    from gfn_discovery_match_t4 import manifest
    from gfn_family_column_forty_connected import reference
    from gfn_family_column_forty_price import evaluate_runs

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
        preflight(Trial, data, original)
        if not args.run:
            return
        from gfn_inverse_t4 import run_free
        gfn_t4.require(digest == args.run, "source changed since preflight")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        attempt = report["attempt"]
    for arm, sample in verify(Trial, attempt, original).items():
        print(arm, "worth separate confirmation", evaluate_runs(sample))


if __name__ == "__main__":
    main()
