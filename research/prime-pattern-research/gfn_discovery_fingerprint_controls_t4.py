"""Verify every planted rejection on the two frozen GFN screens, outside timing."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_t4
from gfn_discovery_fingerprint_t4 import HEADER, configuration, grid

BASE = configuration(0)
DRIVER = Path(__file__).name
PRIMARY_ATTEMPT = "84ec4bf36e7a41a3aaa3a6f4314124e0"
PRIMARY_REPORT = "0681aaefa41801bc10cbaf1f284fafefb3574c5ab9b5ba04091a7ca257b0ea4d"


class Trial(BASE):
    name = "gfn-discovery-fingerprint-controls"
    driver = DRIVER
    files = (*BASE.files, DRIVER)
    identity = {"calibration": name, "original": PRIMARY_ATTEMPT}
    success = "PASS FINGERPRINT CONTROLS"

    @staticmethod
    def payload():
        from gfn_discovery_fingerprint_host import PRIMARY
        from gfn_discovery_fingerprint_scaled import NEGATIVE, REJECTION
        from gfn_discovery_match_t4 import manifest
        from gfn_five_sources import _replace

        data = BASE.payload()
        gfn_t4.require(manifest(data) == PRIMARY, "primary screen changed")
        for filename, spaces in ((grid.UNIT, 24), (HEADER, 20)):
            indent = " "*spaces
            hit = "if (at<capacity) records[at] = {k,i,j};\n"+indent+"}"
            data[filename] = _replace(data[filename], hit, hit+" else if (plant && i==2) {\n"
                                      +indent+"    atomicAdd(&out->rejected,1ULL);\n"+indent+"}")
        source = _replace(data[grid.UNIT], "Print hits, checks, errors; };",
                          "Print hits, checks, errors, rejected;\n"+REJECTION+"};")
        source = _replace(source, "    Screen() {", "    Screen() {\n"+NEGATIVE)
        source = _replace(source, "result.hits==2 && result.checks>=3", "result.complete_plants()")
        source = _replace(source, "        if (bits!=41) {",
                          '        if (bits==41) require(result.rejected==0,"spurious rejection");\n'
                          '            else {')
        source = _replace(source, '%016llx %.9f\\n",', '%016llx %.9f %llu\\n",')
        source = _replace(source, "Print(r.keys),seconds);", "Print(r.keys),seconds,result.rejected);")
        source = _replace(source, """    screen.compare(81,W(3)<<57,large,0);
    for (const Window& window : windows)
        screen.compare(window.bits,window.start,large,window.first);
""", "")
        data[grid.UNIT] = _replace(source, BASE.success, Trial.success)
        data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
        return data


@cache
def original_rows():
    from mersenne_guarded_replay import RACE
    from gfn_discovery_fingerprint_receipt import CONTROL_BITS

    raw = (RACE/("cuda-"+BASE.name)/PRIMARY_ATTEMPT/"report.json").read_bytes()
    gfn_t4.require(sha256(raw).hexdigest() == PRIMARY_REPORT, "primary receipt changed")
    rows = [s.split() for s in json.loads(raw)["trial"].splitlines() if s.startswith("TRIAL ")]
    controls = rows[:2*len(CONTROL_BITS)]
    assert [(int(row[1]), int(row[4])) for row in controls] == [
        (bits, arm) for bits in CONTROL_BITS for arm in (0, 1)]
    return {(int(row[1]), int(row[4])): row[:-1] for row in controls}


def pair(lines, bits, start, length, arms):
    from gfn_discovery_fingerprint_receipt import group

    values = []
    for arm in arms:
        row = next(lines, "").split()
        if len(row) != 14 or row[:-2] != original_rows()[bits, arm]:
            raise ValueError(f"control mismatch at {bits} bits, arm {arm}")
        if row[-1] != str(int(bits != 41)):
            raise ValueError(f"wrong planted rejection count at {bits} bits, arm {arm}")
        values.append(" ".join(row[:-1]))
    return group(iter(values), bits, start, length, arms)


def preflight(data):
    from gfn_discovery_fingerprint_preflight import BOUNDARIES, layout
    from gfn_discovery_grid_preflight import BUILTINS, HOST, RUNTIME, SERIAL_GATE, serial
    from gfn_five_sources import _replace

    layout(data[grid.TABLE])
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        worker = f"""from {Path(DRIVER).stem} import Trial
assert Trial.files == {Trial.files!r} and Trial.identity == {Trial.identity!r}
assert Trial.build("g++-13", False) == {Trial.build("g++-13", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=10)
        (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+BUILTINS)
        run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I.", "-x", "cuda",
             "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "-include", "cuda_runtime.h",
             "-fsyntax-only", grid.UNIT], cwd=folder, check=True, timeout=30)
        gate = _replace(SERIAL_GATE, "if (arm) join<true>", "if (arm) fingerprint::screen")
        gate = _replace(gate, "else join<false>", "else join<true>")
        (folder/HEADER).write_text("#define FINGERPRINT_SERIAL\n"+data[HEADER])
        serial(folder, data, serial_gate=gate, parse_group=pair, setup=BOUNDARIES)
    print("Host replay matched all 28 primary controls and both rejection counters")


def verify(attempt):
    from gfn_discovery_fingerprint_receipt import CONTROL_BITS, SMALL, duration, resources
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k, v in Trial.payload().items()}
    assert not report["trial_stderr"]
    lines = iter(report["trial"].splitlines())
    resources(lines)
    label, seconds = next(lines).split()
    assert label == "SETUP"
    elapsed = duration(seconds)
    for bits in CONTROL_BITS:
        _, times = pair(lines, bits, 1 << (bits-23), SMALL, (0, 1))
        elapsed += times[0][0]+times[1][0]
    label, seconds = next(lines).split()
    assert label == "WALL" and elapsed <= duration(seconds) <= Decimal(str(report["trial_seconds"]))
    assert list(lines) == [Trial.success]
    print("All 28 original control rows matched. Planted rejections per arm at 41 and 71-83 bits", 0, 13)
    print("Released attempt, report digest", folder.name, entry["report_sha256"])
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], entry["released"]-entry["started"],
          len(entry["meter_checks"]), ledger["elapsed_estimate"], ledger["metered"])


def main():
    if not __debug__:
        raise RuntimeError("Enable all control checks")
    if "--remote" in sys.argv:
        return gfn_t4.main(Trial, __doc__)
    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--status", action="store_true")
    args = parser.parse_args()
    if args.status:
        return gfn_t4.main(Trial, __doc__)
    if args.verify:
        return verify(args.verify)
    from gfn_discovery_match_t4 import manifest

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Manifest", digest)
    preflight(data)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run == digest, "source changed after preflight")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])


if __name__ == "__main__":
    main()
