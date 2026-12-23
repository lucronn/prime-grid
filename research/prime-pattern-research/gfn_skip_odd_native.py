"""Reconcile ten half-scaled builds with both native unconditional column controls."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

from gfn_skip_counts import instructions, opcode
from gfn_skip_interval_check import compiled_groups
from gfn_skip_odd import ARMS, PINS, sources
from gfn_skip_root_summary import ROUTES, barriers, fixed, savings
from gfn_skip_slope_counts import target
import gfn_skip_wings_native as wings


CUBINS = {
    "odd_one": "97f3f28319a86db27e5f865e62637702e8028114f7ae4257f72965daa985bff7",
    "odd_four": "b5e21cf75ff3f4a75e44d27813269be70fb9f1233dad710e97490e8e711b29fa",
    "packed_one": "363789f8951c6551b1ba0b0403d4dbbbd8007bc9f1af54c44934872a8ea28c3f",
    "packed_four": "63958c6358c602fca3c9bf54f5ee2f8bda53f25f3ac87465ac66e76939bc3590",
    "sparse_one": "3b401e3dad4efa394032596cb3e76993a3a1d4eeb439056a9319ea3610cf902c",
    "sparse_four": "1e964d59ea5fd4ae487a8b1fe3907523cc030b96fd4bb40bdf613c3837c43c10",
    "tight_one": "4db86655f1485ba4eabef74d8e606cb849c8e62380b3629dd405dfa9438bbddb",
    "tight_four": "259dd1883417cfb8d046fd655474cb938639060f2a75c63c6cada2df18561325",
    "spaced_one": "6a3bdbc0af0f7e90c86de480401d3b66fa8570a9f6040d00b66beb4eebc68961",
    "spaced_four": "45e2e79c9c683666c26e7dbb595dd1dd9848aec235a837118a074b1e216a8dea",
}


def column_helper(code, end):
    call = next(line for line in code[end:] if opcode(line) == "CALL.REL.NOINC")
    registers = {
        "WARPSYNC R14": (12, 14, 17, 16, 15),
        "WARPSYNC R10": (8, 10, 13, 12, 11),
    }[code[target(call)+1]]
    wings.column_helper(code, end, registers=registers)


def audit(folder):
    arm, point = folder.name.split("_")
    for name, source in sources(arm, point).items():
        assert (folder/name).read_bytes() == source.encode(), name
    assert sha256((folder/"square.cubin").read_bytes()).hexdigest() == CUBINS[folder.name]
    text = (folder/"assembly.txt").read_text()
    print("Kernel fingerprint", *compiled_groups(text, ("_ZN4ring8pipeline", "_ZN14pair_transform6detail")))
    kernels = instructions(text, False)
    for name, code in kernels.items():
        if "7columns" in name:
            expected = 639 if "ILb1E" in name else (614 if arm in ("tight", "spaced") else 617)
            assert code.index("EXIT")+1 == expected
            assert "SEL" not in map(opcode, code)
    with patch.multiple(wings.native, column_helper=column_helper, carry_corrections=wings.carry_helper):
        return wings.native.analyze(folder), barriers(folder)


def compare(control, experiments):
    previous = {}
    for point in PINS:
        baseline, sync = wings.audit(control/("wings_"+point))
        for arm in ARMS:
            revised, new_sync = audit(experiments/(arm+"_"+point))
            assert sync == new_sync
            if arm in previous:
                assert previous[arm] == revised
                continue
            previous[arm] = revised
            for m in (1, 3):
                print(arm, m, revised[m].direct.issue)
                for route in ROUTES:
                    for metric in ("issue", "stalls"):
                        x, y = [getattr(getattr(p[m], route), metric) for p in (baseline, revised)]
                        a, b = x.visits()[1], y.visits()[1]
                        print(route, metric, b, round(savings(a, b), 7), fixed(x, y))
                print("Direct waits, loads and bytes",
                      *(getattr(revised[m].direct, k).visits()[1] for k in ("waits", "loads", "bytes_per_lane")))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable audit checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("control", type=Path)
    cli.add_argument("experiments", type=Path)
    options = cli.parse_args()
    compare(options.control, options.experiments)
