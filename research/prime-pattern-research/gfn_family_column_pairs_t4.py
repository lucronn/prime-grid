"""Time the two-word transpose against the deployed staged columns on a known composite."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean, median
from struct import pack
import sys

import gfn_family_column_repeat as repeat
import gfn_family_column_t4 as pilot
import gfn_t4


DRIVER = Path(__file__).name
SEED = 20261222809
# Short-trial K, D, S slots correspond to global K, deployed staged S, and paired P.
EXPECTED = {
    **pilot.ARCHIVED,
    "D1": "817411b7ed3611effdf876c6297dda88fc54a55eda87833ea3200d4ad7fd575b",
    "D3": "a19a04dabbfb9d00ce321bcd4d0cbec0b57b3abee3e68af1f18872219dd612a2",
    "S1": "678a23322f305f7cff6f3a3d5b3366021ea8f923b7c75f44e1005b0c59d21d45",
    "S3": "4e8bb71792c3612f655389e6ffc2c7bc314eafde3053c2114ad99c4e4948db9f",
}


def hardware(profiles, log):
    regs = pilot.resources(log)
    gfn_t4.require({k: v["digest"] for k, v in profiles.items()} == EXPECTED, "kernel change")
    for key, profile in profiles.items():
        gfn_t4.require(regs[key] == {"K": 64, "D": 60, "S": 63}[key[0]], "register change")
        gfn_t4.require(profile["ops"]["LDG.E.U8.SYS"] == 4, "unexpected byte loads")
    return regs


class Trial(pilot.Trial):
    name = "gfn-family-column-pairs"
    driver = DRIVER
    identity = dict(calibration=name, orders=list(pilot.ORDERS), rounds=pilot.ROUNDS,
                    multiplier=484, seed=SEED, arms=["global", "staged", "pairs"])
    files = (*pilot.Trial.files, repeat.DRIVER, DRIVER)

    @staticmethod
    def payload():
        from gfn_family_column import HEADER, rounded
        from gfn_family_column_pairs import dispatch, transform
        from gfn_five_sources import _replace

        data = pilot.Trial.payload()
        data[DRIVER] = Path(__file__).read_text()
        data[repeat.DRIVER] = (gfn_t4.DIR/repeat.DRIVER).read_text()
        data[rounded.LAYOUT] = transform(repeat.typed_copy(data[rounded.LAYOUT]), "P")
        fixed = repeat.fixed_dispatch(data[HEADER])
        first, rest = fixed.split("namespace ring::remapped {")
        _, staged = rest.split("namespace ring::resident {")
        paired = dispatch(staged, "P", "pair_transform")
        data[HEADER] = (first+"namespace ring::remapped {"+staged+
                        "namespace ring::resident {"+paired)
        unit = pilot.parent.UNIT
        data[unit] = _replace(data[unit], "20261222373ULL", f"{SEED}ULL")
        worker = data[gfn_t4.DRIVER]
        start = worker.index("        from gfn_family_column_t4 import native, resources")
        stop = worker.index('        execute("trial", ["./check"])', start)
        data[gfn_t4.DRIVER] = worker[:start]+"""        from gfn_family_column_pairs_t4 import hardware, repeat
        profiles = repeat.capture(execute, report, "pair", "check")
        report["registers"] = hardware(profiles, report["build_stderr"])
"""+worker[stop:]
        return data


def preflight(data):
    from unittest.mock import patch

    def check(kernels, *, typed):
        assert typed
        found = set()
        for name, (body, ops) in kernels.items():
            if "pipeline" not in name:
                continue
            key = pilot.identify(name)
            found.add(key)
            assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
            assert ops["bar.warp.sync"] == 1 and ops["shfl.sync.bfly.b32"] == 16
            assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
            assert ops["bar.sync"] == ops["ld.const.b32"] == 1+int(key[0] != "K")
            assert ops.total() == {"K": 2549, "D": 2590, "S": 2509}[key[0]]
            if key[0] in "DS":
                # Both arms have two carry stores. P packs sixteen transpose words per side.
                pairs = 8 if key[0] == "S" else 0
                assert ops["ld.shared.v2.b32"] == 7+pairs and ops["ld.shared.b32"] == 35-2*pairs
                assert ops["st.shared.v2.b32"] == 2+pairs and ops["st.shared.b32"] == 33-2*pairs
            print(key, "PTX", ops.total())
        assert found == set(EXPECTED)

    with patch("gfn_family_column.check_pipelines", check):
        pilot.preflight(data, Trial, typed=True)


def compare(rows):
    passed = True
    for phase in "MP":
        group = [(order, times) for label, order, times in rows if label == phase]
        assert len(group) == 12
        for start, clock in ((0, "GPU"), (3, "host")):
            triples = [times[start:start+3] for _, times in group]
            control, staged, pairs = map(mean, zip(*triples, strict=True))
            delta = [s-p for _, s, p in triples]
            subsets = [delta[:6], delta[6:]]
            for earlier in (True, False):
                subsets.append([gain for (order, _), gain in zip(group, delta, strict=True)
                                if (order.index("S") < order.index("D")) == earlier])
            assert all(len(values) == 6 for values in subsets)
            worst = min(map(mean, subsets))
            wins = sum(x > 0 for x in delta)
            print(phase, clock, "global, staged, paired us", control, staged, pairs,
                  "difference, %, median, wins, worst", mean(delta), 100*mean(delta)/staged,
                  median(delta), wins, worst)
            passed &= mean(delta) >= 15 and wins >= 9 and worst > 0
            if phase == "M":
                passed &= pairs < control
    print("Promote for replication", passed)
    return passed


def verify(attempt):
    import re
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_parity_receipt import check_header
    from gfn_family_column import TABLE, MAPPED_TABLE
    from gfn_family_column_audit import constants
    from mersenne_guarded_replay import RACE

    supervisor = gfn_t4.supervisor(Trial)
    root = supervisor.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((root/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] and ledger["metered"] == 0 and not ledger["active"]
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(root, supervisor)
        data = Trial.payload()
        head = check_header(data["parity_schedule.h"])
    pilot.check_sources(report, entry["report_sha256"], data)
    assert report["build_exit"] == 0 and "V13.0.88" in report["version"]
    listing, image = repeat.unpack(report, "pair")
    profiles = pilot.native(listing)
    assert hardware(profiles, report["build_stderr"]) == report["registers"]
    dispatch = bytearray()
    for name in (TABLE, MAPPED_TABLE):
        blocks = re.findall(r"\{([\d, ]+)\}", data[name])
        assert len(blocks) == 40
        for block in blocks:
            words = list(map(int, block.split(",")))
            dispatch.extend(pack("<152I", *words, *([0]*(152-len(words)))))
    contents = constants(image, profiles, dispatch=bytes(dispatch))
    for key, text in contents.items():
        assert text == ("0000008000000000" if key[0] == "K" else "38610000000000000000008000000000")
    rows, sensors = pilot.parse(report, head)
    print("Receipt, sources, image", entry["report_sha256"], manifest(data), sha256(image).hexdigest())
    print("Build, trial, lease seconds, checks, estimated and billed CU", report["build_seconds"],
          report["trial_seconds"], entry["released"]-entry["started"], len(entry["meter_checks"]),
          ledger["elapsed_estimate"], ledger["metered"])
    print("Sensors", sensors)
    return compare(rows)


def main():
    if "--remote" in sys.argv or "--status" in sys.argv:
        return gfn_t4.main(Trial, __doc__)
    if not __debug__:
        raise RuntimeError("enable trial checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--stage", type=Path)
    args = cli.parse_args()
    if args.verify:
        return verify(args.verify)
    from gfn_discovery_match_t4 import manifest
    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", digest)
    preflight(data)
    if args.stage:
        args.stage.mkdir()
        for name, body in data.items():
            (args.stage/name).write_text(body)
    if args.run:
        from gfn_inverse_t4 import run_free
        gfn_t4.require(digest == args.run, "trial sources changed")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])


if __name__ == "__main__":
    main()

