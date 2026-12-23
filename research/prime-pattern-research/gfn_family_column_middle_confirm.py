"""Confirm only the qualifying disjoint-root middle schedule with every visit reversed."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
import sys

import gfn_family_column_middle_t4 as first
import gfn_t4


ATTEMPT = "d57db366ab12432d821840880b0121a7"
FORWARD = "b960c5703d841ba44dcb6f567d649a08617279db4725eb76554c1ca6e8e04801"
RECEIPT = "e4e460723cb6574e9d9c806d883b2a5fca699be404d7761ff8cfcf3e4756de35"
ORDERS = tuple(order[::-1] for order in first.ORDERS)
DRIVER = Path(__file__).name


class Trial(first.Trial):
    name = "gfn-family-column-middle-confirm"
    identity = dict(first.Trial.identity, calibration=name, order=list(ORDERS),
                    seed=20261223047, initial=ATTEMPT)
    driver = DRIVER
    files = (*first.Trial.files, DRIVER)

    @staticmethod
    def payload():
        from gfn_discovery_match_t4 import manifest, PREPARE
        from gfn_family_column_middle import UNIT
        from gfn_five_sources import _replace

        data = first.Trial.payload()
        gfn_t4.require(manifest(data) == FORWARD, "forward comparison drift")
        data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
        data[PREPARE] = _replace(data[PREPARE], "20261223013ULL", f"{Trial.identity['seed']}ULL")
        data[UNIT] = _replace(data[UNIT], ",".join(map(json.dumps, first.ORDERS)),
                              ",".join(map(json.dumps, ORDERS)))
        return data


def preflight(data, original):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_match_t4 import PREPARE
    from gfn_family_column_middle import UNIT
    from gfn_family_column_middle_recount import REVERSED

    assert ORDERS == REVERSED
    assert (Trial.identity["seed"]-first.Trial.identity["seed"]) % 2**32
    # The unchanged forward driver uses a synthetic forward timing record.
    # Its recount also separately checks a reversed synthetic chronology.
    first.preflight(first.Trial, data, original)
    with TemporaryDirectory() as tmp:
        for name, code in data.items():
            if name.endswith(".py"):
                (Path(tmp)/name).write_text(code)
        worker = f"""from {Path(DRIVER).stem} import Trial
assert Trial.files == {Trial.files!r} and Trial.identity == {Trial.identity!r}
assert Trial.driver == {DRIVER!r} and Trial.window == {Trial.window}
assert Trial.build('g++-13',True) == {Trial.build('g++-13',True)!r}
assert Trial.build('g++',False) == {Trial.build('g++',False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=tmp, check=True, timeout=15)
    assert "{" + ",".join(map(json.dumps, ORDERS)) + "}" in data[UNIT]
    assert f"uint32_t({Trial.identity['seed']}ULL)" in data[PREPARE]
    print("Reversed binary order, seed and isolated driver checked")


def initial(original):
    from gfn_family_column_forty_price import evaluate_runs
    from mersenne_guarded_replay import RACE

    folder = RACE/("cuda-"+first.Trial.name)/ATTEMPT
    assert sha256((folder/"report.json").read_bytes()).hexdigest() == RECEIPT
    with redirect_stdout(None):
        results = first.verify(first.Trial, ATTEMPT, original)
        assert not results["N"][0] and evaluate_runs(results["B"])
    return results["B"]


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
    cli.add_argument("--reprice", action="store_true")
    args = cli.parse_args()
    original = reference()
    prior = initial(original)
    attempt = args.verify
    if not attempt:
        data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
        digest = manifest(data)
        print("Manifest", digest)
        preflight(data, original)
        if not args.run:
            return
        from gfn_inverse_t4 import run_free
        gfn_t4.require(digest == args.run, "confirmation source drift")
        Trial.payload = staticmethod(lambda: data)
        attempt = run_free(Trial)["attempt"]

    assert attempt != ATTEMPT
    sample = first.verify(Trial, attempt, original)["B"]
    print("Reverse trial only")
    single = evaluate_runs(sample)
    print("Componentwise least favorable of both trials")
    joint = evaluate_runs(prior, sample)
    print("B confirmed", single and joint)
    if single and joint and args.reprice:
        from gfn_family_column_forty_cutoffs import evaluate_runs as exact
        exact(prior, sample)


if __name__ == "__main__":
    main()
