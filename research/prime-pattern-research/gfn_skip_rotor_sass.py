"""Check fixed-pitch addressing and charge all native paths against the raw worker."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re

import gfn_skip_held_sass as prior
import gfn_skip_rotor as rotor
from gfn_skip_counts import instructions, opcode
from gfn_skip_root_stalls import controls, metrics, walk
from gfn_skip_slope_counts import target


PIN = "91e6483c3f80637ff937506ec51fc038d9f3d40ff29590734d604b830eea02eb"


def check_files(root):
    pin = sha256()
    for arm in rotor.ARMS:
        for point in rotor.held.moved.POINTS:
            folder = root/f"{arm}_{point}"
            data = rotor.sources(arm, point)
            assert all((folder/name).read_bytes() == body.encode() for name, body in data.items())
            assert (folder/"exit.cu").read_text() == prior.front.prior.EXIT
            pin.update(rotor.held.moved.fingerprint(data).encode())
            for name in ("square.cubin", "exit.cubin"):
                pin.update(sha256((folder/name).read_bytes()).digest())
    assert pin.hexdigest() == PIN
    print("Sources and native binaries", pin.hexdigest())


def addresses(folder, arm):
    """Check native memory operands on each direct carry and count dependency stalls."""
    kernels = instructions((folder/"assembly.txt").read_text(), False)
    schedules = controls(folder, kernels)
    result = {}
    for name, code in kernels.items():
        if "pipeline" not in name:
            continue
        multiplier = int(name.split("ILi")[1][0])
        start, end = target(code[99]), target(code[97])
        pcs = walk(code, start, end, False)
        operations = Counter(opcode(code[i]) for i in pcs)
        bases = []
        for op in ("LDG.E.SYS", "STG.E.SYS"):
            operands = [re.search(r"\[(R\d+)(?:\+(0x[0-9a-f]+))?\]", code[i])
                        for i in pcs if opcode(code[i]) == op]
            assert len(operands) == 11 and all(operands)
            fixed = arm == "flat" or (op == "STG.E.SYS" and arm == "tip")
            offsets = sorted(int(match[2] or "0", 16) for match in operands)
            if fixed:
                assert offsets == [j*65536 for j in range(11)]
                base, = {match[1] for match in operands}
                bases.append(base)
            else:
                assert offsets == [0]*11
        if arm == "flat":
            assert bases[0] == bases[1]
        sites, distances, waits, loads, size = metrics(code, schedules[name], pcs)
        assert (loads, size) == (14, 48)
        result[multiplier] = sites, operations["IMAD.WIDE.U32"], distances, waits
    return result


def compare(root, prior_root):
    check_files(root)
    prior.check_files(prior_root)
    results = {}
    for arm in ("raw", *rotor.ARMS):
        prefix = (prior_root if arm == "raw" else root)/arm
        one, four = (prefix.with_name(arm+"_"+point) for point in ("one", "four"))
        current, details = prior.audit(one, arm)
        assert prior.audit(four, arm) == (current, details)
        counts = addresses(one, arm)
        assert addresses(four, arm) == counts
        print(arm, "carry visits, unsigned wide, issue distance, waits", counts)
        profiles, edges = current
        assert edges == {1: 158038725, 3: 158038725}
        for key, (total, peaks) in sorted(profiles.items()):
            assert profiles[1, key[1]] == profiles[3, key[1]]
            if key[0] == 1:
                print(arm, key, details[key], total, min(peaks), max(peaks))
        results[arm] = current

    for label, bits in (("one", bin(prior.front.top_bits("one"))[2:][29:1613]),
                        ("four", bin(prior.front.top_bits("four"))[2:][29:1613]),
                        ("plain", "0"*1537)):
        assert (len(bits), bits.count("1"), bits[-1]) == {
            "one": (1584, 784, "1"), "four": (1584, 796, "0"), "plain": (1537, 0, "0")}[label]
        for helper in (False, True):
            control = prior.front.interval(results["raw"], bits, helper)
            for arm in rotor.ARMS:
                candidate = prior.front.interval(results[arm], bits, helper)
                prior.both.report(f"{label} {arm} helpers={helper}", control, candidate)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable binary and addressing checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("previous", type=Path)
    args = cli.parse_args()
    compare(args.root, args.previous)
