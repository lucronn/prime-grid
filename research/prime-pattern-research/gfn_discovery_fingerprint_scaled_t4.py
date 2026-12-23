"""Compare the scaled nine-level and original six-product screens on a free T4."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_t4
from gfn_discovery_fingerprint_t4 import configuration as baseline, grid, windows


DRIVER = Path(__file__).name
PAIRED = "c64f39a28b9a22f498ef80413fb5a0c32af136a57bc7935f900c982f4e19e1e2"
# Exact confirmation counts from the frozen, serialized scaled arm.
SCALED_CHECKS = {41: 6493, **dict(enumerate((12, 7, 6, 7, 11, 7, 6, 11, 6, 8, 5, 8, 11), 71))}
KERNELS = (("gate", 256, 17412), ("fingerprint", 320, 32756), ("scaled", 320, 32756))


def schedule(index):
    from gfn_discovery_fingerprint_receipt import CONTROL_BITS, SMALL, WARM, WIDTH

    ranges = [(WARM, WARM+WIDTH)]
    for bits in CONTROL_BITS:
        start = 1 << (bits-23)
        ranges.append((start, start+SMALL))
    for panel in [grid.windows(0), grid.windows(1), *(windows(r) for r in range(5))]:
        assert len(panel) == 16
        ranges.extend((k, k+WIDTH) for _, k, _ in panel)
    ranges.sort()
    assert all(b <= c for (_, b), (c, _) in zip(ranges, ranges[1:]))
    return windows(index)


def configuration(index):
    if index not in (3, 4):
        raise ValueError("Expected scaled primary or replication")
    base = baseline(0)

    class Trial(base):
        name = f"gfn-discovery-scaled-{index}"
        driver = DRIVER
        files = (*base.files, DRIVER)
        identity = {"calibration": name, "seed": 20261222581+index}
        success = "PASS SCALED PREFIX"

        @staticmethod
        def payload():
            from gfn_discovery_fingerprint_scaled import paired
            from gfn_discovery_match_t4 import manifest
            from gfn_five_sources import _replace

            data = paired(None)
            gfn_t4.require(manifest(data) == PAIRED, "changed host comparison")

            def cases(panel):
                return ",\n".join(f"{{{b}, {k}ULL, {arm}}}" for b, k, arm in panel)

            data[grid.CASE] = f"RUN = {index}\n"
            data[grid.HEADER] = _replace(data[grid.HEADER], cases(windows(0)), cases(schedule(index)))
            first = '    resources("fingerprint",fingerprint::screen,threads);'
            second = '    resources("scaled",scaled::screen,threads);'
            unit = _replace(data[grid.UNIT], second+"\n"+first, first+"\n"+second)
            unit = _replace(unit, "        Result r;", """        Result r;
        require(result.rejected==Print(control.k && bits!=41),"wrong rejection count");""")
            unit = _replace(unit, r'%016llx %.9f\n",', r'%016llx %.9f %llu\n",')
            unit = _replace(unit, "Print(r.keys),seconds);", "Print(r.keys),seconds,result.rejected);")
            data[grid.UNIT] = _replace(unit, base.success, Trial.success)
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            return data

    return Trial


def checked_group(lines, bits, start, length, arms, *, check_totals=None):
    """Compare control counters before delegating all pass, hit and key checks."""
    from gfn_discovery_fingerprint_controls_t4 import original_rows
    from gfn_discovery_fingerprint_receipt import SMALL, group

    records = []
    for arm in arms:
        row = next(lines, "").split()
        expected = int(length == SMALL and bits != 41)
        if len(row) != 14 or row[-1] != str(expected):
            raise ValueError(f"Planted rejection mismatch at {start} for arm {arm}")
        if length == SMALL:
            control = original_rows()[bits, 1].copy()
            control[4] = str(arm)
            if arm:
                control[7] = str(SCALED_CHECKS[bits])
            if row[:-2] != control:
                raise ValueError(f"Control mismatch at {bits} bits for arm {arm}")
        records.append(" ".join(row[:-1]))
    return group(iter(records), bits, start, length, arms, check_totals=check_totals)


def preflight(data, trial):
    from gfn_discovery_fingerprint_scaled import preflight as replay
    from gfn_discovery_fingerprint_receipt import self_test

    self_test()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        replay(folder, data, checked_group)
        script = f"""
from gfn_discovery_grid_case import RUN
from {Path(DRIVER).stem} import configuration
trial = configuration(RUN)
assert trial.files == {trial.files!r} and trial.identity == {trial.identity!r}
assert trial.build("g++-13", False) == {trial.build("g++-13", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", script], cwd=folder, check=True, timeout=10)


def verify(index, attempt):
    from gfn_discovery_fingerprint_receipt import score
    from mersenne_guarded_replay import RACE

    trial = configuration(index)
    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k, v in trial.payload().items()}
    print("Released attempt, report digest", folder.name, entry["report_sha256"])
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], entry["released"]-entry["started"],
          len(entry["meter_checks"]), ledger["elapsed_estimate"], ledger["metered"])
    result = score(report, schedule(index), KERNELS, checked_group, trial.success)
    print("Each arm recovered 6482 known hits, 26 signed plants and 13 specific rejections")
    return result


def main():
    if not __debug__:
        raise RuntimeError("Enable source and arithmetic checks")
    if "--remote" in sys.argv:
        from gfn_discovery_grid_case import RUN
        return gfn_t4.main(configuration(RUN), __doc__)

    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--replication", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--status", action="store_true")
    args = parser.parse_args()
    index = 4 if args.replication else 3
    trial = configuration(index)
    if args.status:
        sys.argv[1:] = ["--status"]
        return gfn_t4.main(trial, __doc__)
    if args.verify:
        return verify(index, args.verify)

    from gfn_discovery_match_t4 import manifest

    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    digest = manifest(data)
    print("Manifest", digest)
    preflight(data, trial)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run == digest, "source changed after preflight")
        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        return verify(index, report["attempt"])


if __name__ == "__main__":
    main()
