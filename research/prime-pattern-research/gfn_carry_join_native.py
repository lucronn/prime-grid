"""Reconcile compiled centered square visits and the ordinary T4 exit."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path

from gfn_carry_mid_native import collect, generate
from gfn_skip_bank_issue import paired
from gfn_skip_counts import opcode, verified
from gfn_skip_relay_critical import fixed_roles
from gfn_skip_scale_native import fingerprint, stage
from gfn_skip_scale_sass import EXIT, exits


PIN = "650b9600f6b1e703b308f8759887a4e494bfd313534d44e7c128e31b4484885c"
PILOT = ("control", "forward", "middle", "both", "ordinary", "control-explicit",
         "middle-explicit", "both-explicit", "ordinary-explicit")
CONFIRM = ("control", "middle", "both", "ordinary")


def measure(folder, *, data=None):
    """Add the exact ordinary carry and exit checks to the shared schedule audit."""
    assert (folder/"exit.cu").read_text() == EXIT
    with redirect_stdout(None):
        records, schedule, columns = collect(folder, data=data)
        kernels = verified(folder)
    for name, code in kernels.items():
        if "7columns" not in name:
            continue
        assert sum(opcode(s) == "BAR.SYNC" for s in code) == 1
        assert sum(opcode(s) == "STG.E.SYS" for s in code) == 16
        if "ILb0E" in name:
            assert any(s.endswith("+0x442a0]") for s in code)
    end = exits(folder, True)
    assert end[1] == end[3]
    last = end[1]+records["visits"][-1]+columns
    return records, fixed_roles(schedule), last


def check_files(root):
    digest = sha256()
    baseline = None
    for point in ("one", "four"):
        folder = root/("both_"+point)
        result = measure(folder)
        if baseline is None:
            baseline = result
        assert baseline == result
        assert sum(result[0]["visits"]) == 130_031_784
        digest.update(fingerprint(generate(folder.name)).encode())
        for name in ("square.cubin", "exit.cubin"):
            digest.update(sha256((folder/name).read_bytes()).digest())
    assert digest.hexdigest() == PIN
    print("Centered sources and both native pairs verified", PIN)


def compare(pilot, replica):
    prices = {arm: measure(pilot/(arm+"_one")) for arm in PILOT}
    for arm in CONFIRM:
        assert measure(replica/(arm+"_four")) == prices[arm]
    base, _, prior_exit = prices["control"]
    reference = sum(base["visits"])
    assert (reference, prior_exit) == (134_402_568, 150_309_573)
    print("Arm, visits, distance, masks, path, exit, min/max paired saving %, mixed/plain saving %")
    for arm, (row, path, last) in prices.items():
        assert all(base[k] == row[k] for k in ("loads", "bytes"))
        visits, distance, masks = (sum(row[key]) for key in ("visits", "distances", "waits"))
        peaks = [100*(1-y/x) for x, y in zip(paired(base["visits"]), paired(row["visits"]), strict=True)]
        intervals = [100*(1-(n*visits+last)/(n*reference+prior_exit)) for n in (1583, 1536)]
        print(arm, visits, distance, masks, path, last,
              *(round(x, 6) for x in (min(peaks), max(peaks), *intervals)))
    print("Centered peak change %, minimum, maximum, increased, placements")
    selected = prices["both"][0]
    for metric in ("visits", "distances", "waits"):
        before, after = paired(base[metric]), paired(selected[metric])
        changes = [100*(y/x-1) for x, y in zip(before, after, strict=True)]
        print(metric, round(min(changes), 6), round(max(changes), 6),
              sum(change > 0 for change in changes), len(changes))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable hardware and arithmetic assertions")
    cli = ArgumentParser(description=__doc__)
    action = cli.add_mutually_exclusive_group(required=True)
    action.add_argument("--stage", type=Path, nargs=2)
    action.add_argument("--compare", type=Path, nargs=2)
    args = cli.parse_args()
    if args.stage:
        for root, arms, point in zip(args.stage, (PILOT, CONFIRM), ("one", "four"), strict=True):
            for arm in arms:
                folder = root/(arm+"_"+point)
                folder.mkdir(parents=True)
                stage(folder, generate(folder.name))
    else:
        compare(*args.compare)
