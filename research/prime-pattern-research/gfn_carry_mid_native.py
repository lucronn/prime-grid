"""Audit sm_75 trees for the centered middle and column experiment."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
import re

from gfn_carry_mid_ptx import sources
from gfn_skip_bank_issue import profile
from gfn_skip_compact_path import audit
from gfn_skip_compact_weights import KEYS, bounds, costs, worst
from gfn_skip_counts import opcode, verified
from gfn_skip_direct_critical import compare
from gfn_skip_divide8_sass import GROUPS, PER_FIELD, occupancy
from gfn_skip_slope_counts import target


DIRECTIONS = ("control", "splits", "joins", "both")
PAIRED = ("control", "both", "ordinary")
NAMES = (*PAIRED, "control-explicit", "both-explicit", "ordinary-explicit")


def generate(name):
    arm, point = name.split("_")
    return sources(arm.removesuffix("-explicit"), point, arm.endswith("-explicit"))


def stage(root):
    for point, arms in (("one", (*NAMES, "splits", "joins")), ("four", PAIRED)):
        for arm in arms:
            path = root/f"{arm}_{point}"
            path.mkdir(parents=True)
            for name, text in generate(path.name).items():
                (path/name).write_text(text)


def boundary(kernels):
    """Price both ordinary columns. The six weighted fields execute the preweight."""
    total = 0
    for name, code in kernels.items():
        if "7columns" not in name:
            continue
        end = code.index("EXIT")
        jumps = [i for i, s in enumerate(code[:end]) if opcode(s).startswith(
            ("BRA", "JMP", "CALL", "BRX", "BSSY", "BSYNC", "RET", "EXIT"))]
        assert [i for i, s in enumerate(code[:end]) if s.startswith("@")] == jumps
        total += (end+1)*PER_FIELD*sum(GROUPS.values())
        if "ILb1E" in name:
            assert not jumps
            continue
        pc, = jumps
        assert code[pc].startswith("@!P0 BRA ")
        test, = [i for i, s in enumerate(code[:pc]) if "0x41080000" in s]
        compare_q = re.fullmatch(r"ISETP.GT.AND P0, PT, (R\d+), 0x41080000, PT", code[test])
        assert compare_q and not any(" P0," in s for s in code[test+1:pc])
        assert any(s.startswith(f"LDG.E.SYS {compare_q[1]}, [") for s in code[:test])
        destination = target(code[pc])
        assert pc < destination < end
        total -= (destination-pc-1)*PER_FIELD*GROUPS["T"]
    return total


def collect(folder, *, data=None):
    if data is None:
        data = generate(folder.name)
    assert all((folder/name).read_text() == body for name, body in data.items())
    with redirect_stdout(None):
        kernels = verified(folder)
        assert len(kernels) == 5
        for name in kernels:
            occupancy(folder, name)
        work, report = audit(folder)
        prices = profile(folder)[0]
    assert prices["visits"] == report.visits
    columns = boundary(kernels)
    print(folder.name, *[sum(prices[key]) for key in KEYS], "middle", report.visits[-1],
          "columns", columns, "wide", sum(report.wide))
    return prices, work, columns


def sensitivity(prices):
    base = costs(prices["control"])
    limits = bounds(base)
    best = []
    for columns in DIRECTIONS:
        for middle in DIRECTIONS:
            merged = {k: (*prices[columns][k][:-1], prices[middle][k][-1]) for k in KEYS}
            total, (placement, pair, weights) = worst(costs(merged), base, limits)
            if columns == middle or (total <= 1 and placement <= 1):
                print(columns, middle, "aggregate and placement savings %",
                      round(float(100*(1-total)), 6), round(float(100*(1-placement)), 6),
                      pair, weights)
            if columns != "control" or middle != "control":
                best.append((max(total, placement), columns, middle))
    value, columns, middle = min(best)
    print("Least adverse change", columns, middle, "max premium %", float(100*(value-1)))


def run(roots):
    folders = [folder for root in roots for folder in root.iterdir() if folder.is_dir()]
    assert len(folders) == len({folder.name for folder in folders}) == 11
    pin = sha256()
    results = {}
    for folder in sorted(folders, key=lambda path: path.name):
        results[folder.name] = collect(folder)
        pin.update((folder.name+"\n").encode())
        pin.update((folder/"square.cubin").read_bytes())
    print("Native pin", pin.hexdigest())
    for arm in PAIRED:
        assert results[arm+"_one"] == results[arm+"_four"]
    for suffix in ("", "-explicit"):
        assert results["ordinary"+suffix+"_one"][:2] == results["both"+suffix+"_one"][:2]
    base, work, columns = results["control_one"]
    assert sum(base["visits"]) == 134_402_568 and base["visits"][-1] == 61_820_928
    control_exit = 150_309_573
    print("Arm, path, savings % aggregate, path, min/max paired, wins/losses")
    for arm in (*DIRECTIONS[1:], "ordinary"):
        price, trial, changed = results[arm+"_one"]
        assert all(price[k] == base[k] for k in ("loads", "bytes"))
        before, after = base["visits"][-1], price["visits"][-1]
        compare(arm, work, trial, before, after)
        revised = control_exit+changed-columns+after-before
        print("Boundary", revised, "mixed and plain interval savings %", *[
            round(100*(1-(k*sum(price["visits"])+revised)/(k*sum(base["visits"])+control_exit)), 6)
            for k in (1583, 1536)])
    sensitivity({arm: results[arm+"_one"][0] for arm in DIRECTIONS})


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--stage", type=Path)
    cli.add_argument("folders", nargs="*", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable native checks")
    if args.stage:
        stage(args.stage)
    else:
        run(args.folders)
