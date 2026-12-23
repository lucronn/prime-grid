"""Compare the 130-round schedule against staged S and global K on the d=484 composite."""

from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
import re
from struct import pack
import sys
from unittest.mock import patch

import gfn_family_column_pairs_t4 as harness
from gfn_family_column_pairs_t4 import Trial as PairedTrial, pilot, repeat
import gfn_t4


DRIVER = Path(__file__).name
SEED = 20261222971
EXPECTED = {
    **harness.EXPECTED,
    "S1": "4ba56f7b5248537121328d96585bffb592e87d49e7ba8246250f352aa59b22e8",
    "S3": "5afbfa760492e25bb74cfc81d65b5351c6a918fa6e09907767a4283d11f68f91",
}


def hardware(profiles, log):
    registers = pilot.resources(log)
    gfn_t4.require({k:v["digest"] for k,v in profiles.items()} == EXPECTED, "kernel change")
    for key, profile in profiles.items():
        gfn_t4.require(registers[key] == (60 if key[0] == "D" else 64), "register change")
        gfn_t4.require(profile["ops"]["LDG.E.U8.SYS"] == 4, "byte loads")
        gfn_t4.require(profile["ops"]["STG.E.U8.SYS"] == 1, "parity store")
        count = profile["barriers"].get("BAR.SYNC 0x3, 0x100", 0)
        gfn_t4.require(count == (2 if key[0] == "S" else 0), "narrow barriers")
    return registers


# Exercise the first wrap through a cooperative boundary on each draw table.
# After two swaps, next points to the parity produced by the first square.
WRAP = """        check_witness(arms[0],last_draw[phase]);
        for (int j=0; j<3; ++j) {
            restore(arms[j],phase);
            parity_segment::advance(arms[j],multipliers,2,j==0 ? -1 : j);
            std::vector<uint8_t> first(length);
            check(cudaMemcpy(first.data(),arms[j].next,length,cudaMemcpyDeviceToHost));
            for (int i=0; i<length; ++i)
                require(first[i]==(i==length-1 || (i==0 && phase==0)),"first wrap parity");
        }
        match(0);"""


class Trial(PairedTrial):
    name = "gfn-family-column-forty"
    driver = DRIVER
    identity = dict(PairedTrial.identity, calibration=name, seed=SEED, arms=["global","staged","offset"])
    files = (*PairedTrial.files, DRIVER)

    @staticmethod
    def payload():
        from gfn_family_column import HEADER, rounded, sources_for
        from gfn_family_column_forty_native import DISPATCH, TRANSFORM, variant
        from gfn_five_sources import _replace

        data = PairedTrial.payload()
        prefix, _ = data[HEADER].split("namespace ring::resident {")
        _, staged = prefix.split("namespace ring::remapped {")
        original = repeat.typed_copy(sources_for("S")[rounded.LAYOUT])
        offset = variant({TRANSFORM:original, DISPATCH:"namespace resident {"+staged}, "offset")
        data[rounded.LAYOUT] = offset[TRANSFORM]
        resident = _replace(offset[DISPATCH], "namespace resident {", "namespace ring::resident {")
        data[HEADER] = prefix + resident.replace("folded_transform", "pair_transform")
        unit = pilot.parent.UNIT
        data[unit] = _replace(data[unit], f"{harness.SEED}ULL", f"{SEED}ULL")
        data[unit] = _replace(data[unit], WRAP.splitlines()[0], WRAP)
        data[DRIVER] = Path(__file__).read_text()
        data[gfn_t4.DRIVER] = _replace(
            data[gfn_t4.DRIVER], "from gfn_family_column_pairs_t4 import hardware, repeat",
            "from gfn_family_column_forty_t4 import hardware, repeat")
        return data


def preflight(data):
    def check(kernels, *, typed):
        assert typed
        found = set()
        for name, (body, ops) in kernels.items():
            if "pipeline" not in name:
                continue
            key = pilot.identify(name)
            found.add(key)
            arm = key[0]
            assert body.count("barrier.sync 1, 512;") == 2
            assert body.count("barrier.sync 2, 512;") == 1
            assert body.count("barrier.sync 3, 256;") == int(arm=="S")
            assert ops["bar.warp.sync"] == 1
            assert ops["shfl.sync.bfly.b32"] == (24 if arm=="S" else 16)
            assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
            assert ops["bar.sync"] == 1+int(arm != "K")
            assert ops["ld.const.b32"] == {"K":1, "D":2, "S":0}[arm]
            print(key, "PTX", ops.total())
        assert found == set(EXPECTED)

    with patch("gfn_family_column.check_pipelines", check):
        pilot.preflight(data, Trial, typed=True)


def validate_image(data, listing, image, log):
    from gfn_family_column import TABLE, MAPPED_TABLE
    from gfn_family_column_audit import constants

    profiles = pilot.native(listing)
    regs = hardware(profiles, log)
    dispatch = bytearray()
    for name in (TABLE, MAPPED_TABLE):
        blocks = re.findall(r"\{([\d, ]+)\}", data[name])
        assert len(blocks) == 40
        for block in blocks:
            words = list(map(int, block.split(",")))
            assert len(words) in (142,143,152)
            dispatch.extend(pack("<152I", *words, *([0]*(152-len(words)))))
    contents = constants(image, profiles, dispatch=bytes(dispatch))
    for key, text in contents.items():
        assert text == ("38610000000000000000008000000000" if key[0]=="D" else "0000008000000000")
    return regs


def verify(attempt):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_parity_receipt import check_header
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
    assert "V13.0.88" in report["version"]
    listing, image = repeat.unpack(report, "pair")
    assert validate_image(data, listing, image, report["build_stderr"]) == report["registers"]
    rows, sensors = pilot.parse(report, head)
    print("Receipt, sources, image", entry["report_sha256"], manifest(data), sha256(image).hexdigest())
    print("Build, trial, lease seconds, checks, estimated and billed CU", report["build_seconds"],
          report["trial_seconds"], entry["released"]-entry["started"], len(entry["meter_checks"]),
          ledger["elapsed_estimate"], ledger["metered"])
    print("Sensors", sensors)
    return harness.compare(rows)


if __name__ == "__main__":
    if "--remote" in sys.argv or "--status" in sys.argv:
        gfn_t4.main(Trial, __doc__)
    else:
        with patch.multiple(harness, Trial=Trial, preflight=preflight, verify=verify):
            harness.main()
