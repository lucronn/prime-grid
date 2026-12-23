"""Compare the cached grid and a six-product fingerprint on the same free T4."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from random import Random
import sys

import gfn_discovery_grid_t4 as grid
import gfn_t4

DRIVER = Path(__file__).name
HEADER = "gfn_discovery_fingerprint.cuh"
WIDTH = grid.WIDTH


def windows(run):
    rng = Random(20261222581+run)
    draws = []
    for bits in (*range(71, 84), 81, 82, 83):
        low = 1 << (bits-23)
        high = 2*low
        if bits == 83:
            if len(draws) == 15:
                low = 5 << 58
            else:
                high = 5 << 58
        start = WIDTH*rng.randrange(low//WIDTH, high//WIDTH)
        assert low <= start and start+WIDTH <= high and start != 3 << 57
        draws.append((bits, start))
    rng.shuffle(draws)
    return [(bits, start, (i+run)%2) for i, (bits, start) in enumerate(draws)]


def adapt(data, run):
    """Keep the old control kernel, masks, confirmations, timing and gate intact."""
    from gfn_five_sources import _replace

    def cases(schedule):
        return ",\n".join(f"{{{b}, {k}ULL, {arm}}}" for b, k, arm in schedule)

    data[grid.HEADER] = _replace(data[grid.HEADER], cases(grid.windows(run)), cases(windows(run)))
    body = data[grid.UNIT]
    body = _replace(body, "void require(bool", f'#include "{HEADER}"\n\nvoid require(bool')
    body = _replace(body, "start+length<=(W(5)<<58)", "start+length<=(W(1)<<61)")
    body = _replace(body, " && checks==other.checks", "")
    body = _replace(body, "if (arm) join<true>", "if (arm) fingerprint::screen")
    body = _replace(body, "else join<false>", "else join<true>")
    body = _replace(body, '    resources("direct",join<false>,threads);\n', "")
    body = _replace(body, '    resources("cached",join<true>,threads);',
                    '    resources("cached",join<true>,threads);\n'
                    '    resources("fingerprint",fingerprint::screen,threads);')
    data[grid.UNIT] = _replace(body, "PASS GRID", "PASS FINGERPRINT")
    for name in (DRIVER, HEADER):
        data[name] = (gfn_t4.DIR/name).read_text()
    return data


def configuration(run):
    base = grid.configuration(run)

    class Trial(base):
        name = f"gfn-discovery-fingerprint-{run}"
        driver = DRIVER
        files = (*base.files, DRIVER, HEADER)
        identity = {"calibration": name, "seed": 20261222581+run}
        success = "PASS FINGERPRINT"

        @staticmethod
        def payload():
            return adapt(base.payload(), run)
    return Trial


def verify(trial, attempt, run):
    from gfn_discovery_fingerprint_receipt import verify as assess
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k,v in trial.payload().items()}
    print("Released attempt, report digest", folder.name, entry["report_sha256"])
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], entry["released"]-entry["started"],
          len(entry["meter_checks"]), ledger["elapsed_estimate"], ledger["metered"])
    return assess(report, run)


def main():
    if not __debug__:
        raise RuntimeError("Enable source and screen checks")
    if "--remote" in sys.argv:
        from gfn_discovery_grid_case import RUN
        return gfn_t4.main(configuration(RUN), __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("--replication", action="store_true")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = cli.parse_args()
    run = int(args.replication)
    trial = configuration(run)
    if args.status:
        sys.argv[1:] = ["--status"]
        return gfn_t4.main(trial, __doc__)
    if args.verify:
        return verify(trial, args.verify, run)

    from gfn_discovery_fingerprint_preflight import preflight
    from gfn_discovery_match_t4 import manifest

    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    digest = manifest(data)
    print("Manifest", digest)
    preflight(data, run)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run==digest, "source changed after preflight")
        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        return verify(trial, report["attempt"], run)


if __name__ == "__main__":
    main()
