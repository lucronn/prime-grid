"""Compare the compact 4-block middle against both arithmetic-matched and standard K."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
import re

from gfn_discovery_centered_native import BINARIES
from gfn_discovery_middle_native import profile
from gfn_discovery_middle_nine import choices, stage
from gfn_discovery_middle_reuse import IMAGES as PADDED, read_trial, requests
from gfn_discovery_parity_work import percent, slice_work
from gfn_discovery_shift_receipt import native
from gfn_discovery_torus_native import verify_digest
from gfn_skip_counts import MIDDLE, instructions
from gfn_skip_root_stalls import controls


IMAGES = {
    "484_skipped": "7a733408f22b6fe7b26eecd792ed08f71a2c67d43f6ead699677e1b677536de0",
    "538_skipped": "89e45ab0f27b4c25ba496831fe3671fb1b9261ea449b0951395bd74b20ebc641",
    "484_skipped_negate": "74f4f627f0cd51b6c8a0b76c188c06d4daf6abd442162cea5b67c24cf991734b",
    "538_skipped_negate": "bcf85149fa0bef2ba175a62a353fc4af97b607719daa3f5c025d9e9b94d0c484",
    "484_shared": "e4d0a2bd9915337626184dcf73fce7aa95bddeafdb3fb229f5b3511e2b0b11e0",
    "484_shared_both": "261c3b8454ea10ab56e0ef076f6b3366d2f6fe80987e69be4ffb7ed031d8b19d",
    "484_shared_negate": "8985106c4c2bd2827943730bd91a396a77ca4817be072ff171f391910778263f",
    "484_xor": "9ee72d5109f383db70509340a35bd0c1875e8942aba1d50a8fad7e85f8874ac8",
}
SPILLS = {"shared": (8, 4, 4), "shared_both": (104, 104, 132),
          "shared_negate": (8, 8, 8), "xor": (72, 72, 108)}


def compact(folder, mode, exterior):
    verify_digest(folder, IMAGES[folder.parent.name])
    assembly = (folder/"assembly.txt").read_text()
    code = instructions(assembly, False, kernel_count=8)
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=8)
    times = controls(folder, code)
    name, = [key for key in code if "middle" in key]
    log = (folder/"compiler.txt").read_text()
    resources = (folder/"resource.txt").read_text()
    match = re.search(rf"Function properties for {name}\s+(\d+) bytes stack frame, "
                      r"(\d+) bytes spill stores, (\d+) bytes spill loads", log)
    spill = tuple(map(int, match.groups()))
    assert spill == SPILLS.get(mode, (0, 0, 0))
    assert re.search(rf"Function {name}:\s+REG:64 STACK:{spill[0]} SHARED:16384 LOCAL:0\b", resources)
    assert "Used 64 registers" in log[match.end():].splitlines()[1]
    body = code[name]
    with redirect_stdout(None):
        visits, spacing, waits, memory = profile(body, times[name])
    print(folder.parent.name, "stack/stores/loads", spill, "work", visits, spacing, waits, memory)
    if any(spill):
        return None
    with redirect_stdout(None):
        native(log)
    # Compare all instruction and control words, ignoring the anonymous function's name.
    other = {}
    for block in assembly.split("Function : ")[1:]:
        symbol = block.split()[0]
        if symbol != name:
            words = re.findall(r"/\* 0x([0-9a-f]{16}) \*/", block)
            assert words and len(words) == 2*len(code[symbol])
            key = "compare" if "compare" in symbol else symbol
            other[key] = sha256("".join(words).encode()).digest()
    assert len(other) == 7 and other == exterior
    assert body.index("EXIT")+1 == visits
    # Account separately for the new uniform constant fetch of the root pointer.
    uniform = "ULDC.64 UR4, c[0x0][0x168]"
    assert body.count(uniform) == 1
    traffic = requests([x for x in body[:visits] if x != uniform], mode)
    return (visits, spacing, waits), traffic


def compare(table, original, candidates):
    for mode, (work, traffic) in candidates.items():
        _, parent, old_traffic = original[mode]
        assert old_traffic == traffic
        print(mode, "sectors and bytes/block", traffic)
        for base in dict.fromkeys((parent, table["middle"])):
            assert all(3*x < 4*y for x, y in zip(work, base, strict=True))
            print("Middle change % vs", base, tuple(-v for v in percent(base, work)))
        for steps in (1537, 1584):
            for kind in ("sum", "peak"):
                before = slice_work(table, steps, kind)
                after = slice_work(table, steps, kind, work)
                delta = tuple(-v for v in percent(before, after))
                print(steps, kind, "whole change % vs K", delta)
                if kind == "sum" and steps == 1584:
                    # A sensitivity only. Treat visits as proportional to elapsed
                    # time and let only the middle see increased visit throughput.
                    middle = steps*MIDDLE*table["middle"][0]
                    print("K visit share %", 100*middle/before[0])
                    for increase in (.05, .10, 1/3):
                        cost = before[0]-middle+steps*MIDDLE*work[0]/(1+increase)
                        print("Throughput change", increase, "modeled saving %", 100*(1-cost/before[0]))
    a, b = (candidates[mode][0] for mode in ("skipped", "skipped_negate"))
    assert a[0] > b[0] and a[1] < b[1] and a[2] < b[2]


def audit(root, control, reuse):
    reference = None
    for case in ("484", "538"):
        original, candidates = {}, {}
        with redirect_stdout(None):
            exterior, table, original["skipped"] = read_trial(
                control/(case+"_skipped")/"parity", "skipped", BINARIES[case, "skipped"])
            second, _, original["skipped_negate"] = read_trial(
                reuse/(case+"_skipped_negate")/"parity", "skipped_negate", PADDED[case, "skipped_negate"])
        assert second == exterior
        assert all(row[0] == 80 for row in original.values())
        for additional, branch in ((False, "built"), (True, "tested")):
            stage(root/branch, False, case, additional)
            for mode in choices(case, additional):
                result = compact(root/branch/(case+"_"+mode)/"parity", mode, exterior)
                if result is not None:
                    candidates[mode] = result
        assert candidates.keys() == original.keys()
        if reference is None:
            reference = table, original, candidates
        assert reference == (table, original, candidates)
    compare(*reference)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable native and address checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("control", type=Path)
    parser.add_argument("reuse", type=Path)
    args = parser.parse_args()
    audit(args.root, args.control, args.reuse)
