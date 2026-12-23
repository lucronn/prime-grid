"""Audit linked fourth-power decoder trials and confirm the selected kernels."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

import numpy as np

from gfn_discovery_direct_paths import target
from gfn_discovery_rotated_sass import WARPS
from gfn_family_four_timing_elf import STEMS, TEXT, constants, sections
from gfn_family_join_bias import BATCHES, MIXED, join, sources
from gfn_family_join_price import SPACING
from gfn_family_join_residue_audit import (
    carry_traffic, extra_carry_products, middle, rejected, traffic_counts,
)
from gfn_family_join_timing import KERNELS, MODE, prior
from gfn_family_middle_pairs_waits import CASES
from gfn_fourth_anchor_link import PUBLIC
from gfn_fourth_link_cost import BASE, LENGTH, cases, interval, native, profile
from gfn_skip_counts import opcode


RESTORED = (228_056_559_928, 493_456_648_706, 12_705_332_557)
SELECTED = (226_778_411_320, SPACING[MODE], 12_919_438_669)
ORDERED_DIGEST = "f0d7cf50781587d592c1ac1f376c7d85a5f5ecae19ca6561148d5edca67d1d8f"


@dataclass
class Result:
    upper: tuple
    costs: dict
    digest: str
    other: dict
    dispatch: tuple
    carry: dict
    middle_traffic: tuple
    samples: np.ndarray
    live: int


def check_pilot(folder):
    """Match the full schedule and numerical constants to the timing payload."""
    expected = TEXT | KERNELS
    checked = set()
    for path in folder.glob("*.cubin"):
        functions, _ = sections(path.read_bytes())
        for symbol, kernel in functions.items():
            role, = [role for role, stem in STEMS.items() if symbol.startswith("_ZN"+stem)]
            key = "B."+role
            assert kernel["digest"] == expected[key]
            assert kernel["constants"] == constants(prior.RADIX)[key].hex()
            assert role not in checked
            checked.add(role)
    assert checked == STEMS.keys()


def measure(path, direct=True):
    with redirect_stdout(None):
        code, timing, images, dispatch = native(path)
        name, = [key for key in code if "middle" in key]
        body = code[name]
        mid, stats, loads, live, ops, samples = middle(
            (path/"assembly.txt").read_text(), body, timing[name], True)
        data, digest = profile(path, middle_cost=lambda b, t: mid)
        assert digest == images.pop(name)
    assert loads == ([(47, 516), (46, 508)] if direct else [(49, 516), (48, 508)])
    end = body.index("EXIT")+1
    fork, = [i for i, op in enumerate(body[:end]) if opcode(op) == "BRA"]
    short = body[:fork+1]+body[target(body[fork]):end]
    traffic = tuple(traffic_counts(group) for group in (body[:end], short))
    carry = carry_traffic(code, timing, dispatch[0], direct)
    upper = interval(data, 0, 3)
    for _, n, last in cases():
        reduction = 396_318 if last == 1 and direct else 0
        assert interval(data, n, last) == (upper[0], upper[1]-reduction, upper[2])
    if digest == KERNELS["B.middle"]:
        assert stats == [(1383, 2920, 50), (1278, 2712, 49)]
        assert live == 12 and ops[0] == 14
    return Result(upper, data, digest, images, dispatch, carry, traffic, samples, live)


def qualify(trial, original, previous):
    """Separate the paired load widths, constant operands and explicit uniform load."""
    assert trial.dispatch == original.dispatch == previous.dispatch
    assert trial.carry == original.carry == previous.carry
    assert trial.other == original.other
    assert all(trial.costs[k] == v for k, v in original.costs.items() if k != "middle")
    totals = Counter()
    for field, old, new in zip(("S", "T"), previous.middle_traffic, trial.middle_traffic, strict=True):
        delta = new.copy()
        delta.subtract(old)
        assert delta.pop("LDG.E.128.CONSTANT.SYS") == 1
        assert delta.pop("LDG.E.U.128.CONSTANT.SYS") == 1
        assert delta.pop("LDG.E.64.CONSTANT.SYS") == -4
        for op in ("IMAD.WIDE", "UIMAD.WIDE", "ULDC.64", "c[0x2]"):
            totals[op] += delta.pop(op)*WARPS[field]*LENGTH
        assert not any(delta.values()), delta
    loads = totals["ULDC.64"]
    visits, spacing, waits = trial.upper
    passes = loads <= 0 and visits < PUBLIC[0] and spacing < PUBLIC[1] and waits <= PUBLIC[2]
    return passes, totals


def audit(args):
    previous = measure(args.previous/"public", False)
    assert previous.upper == PUBLIC
    original = measure(args.initial/"original")
    assert original.upper == RESTORED
    assert original.digest == "0480ddb91f892f0b6957ddd2cefd56009c416487d259b6cde2071312e1eeb157"
    digest = sha256()
    eligible = {}
    spills = set()
    for batch in BATCHES:
        folder = getattr(args, batch)
        for mode in join.stage(folder, False, sources(batch)):
            path = folder/mode
            if failures := rejected(path):
                assert len(failures) == 1 and failures[0][1:] == (8, 8)
                spills.add(mode)
                continue
            trial = measure(path)
            digest.update(bytes.fromhex(trial.digest))
            passes, changes = qualify(trial, original, previous)
            print(mode, trial.upper, "extra ULDC", changes["ULDC.64"], "live", trial.live, passes)
            if passes:
                eligible[mode] = trial
    assert spills == {"plus_03", "plus_13"}
    assert len(eligible) == 8
    assert digest.hexdigest() == ORDERED_DIGEST

    def rank(name):
        visits, spacing, waits = eligible[name].upper
        return spacing, visits, waits

    assert MODE == min((name for name in eligible if name not in MIXED), key=rank)
    winner = eligible[MODE]
    assert winner.upper == SELECTED and winner.digest == KERNELS["B.middle"]
    for name in set(MIXED).intersection(eligible):
        visits, spacing, waits = eligible[name].upper
        assert spacing >= SELECTED[1] or visits > SELECTED[0] or waits > SELECTED[2]
    print("Ordered middle digest", digest.hexdigest())
    check_pilot(args.confirm/"balanced")
    join.stage(args.prior_fourth, False, join.confirm(True))
    for name in join.stage(args.confirm, False, sources("confirm", MODE)):
        control = measure(args.prior_fourth/(name+"_restored"))
        trial = measure(args.confirm/name)
        assert control.digest == original.digest and control.upper == RESTORED
        assert trial.digest == winner.digest and trial.costs == winner.costs
        assert qualify(trial, control, previous) == qualify(winner, original, previous)
        print(name, trial.upper)
    _, changes = qualify(winner, original, previous)
    print("Selected changes against old fourth", dict(changes))
    wide = extra_carry_products() + changes["IMAD.WIDE"] + changes["UIMAD.WIDE"]
    print("Extra wides and break-even spacing", wide, (PUBLIC[1]-SELECTED[1])/wide)
    for label, before in (("B", BASE), ("fourth", PUBLIC), ("restored", RESTORED)):
        print(label, "deltas %", *(round(100*(a/b-1), 10) for a, b in zip(SELECTED, before, strict=True)))
    for label, before in (("fourth", previous), ("restored", original)):
        gap = before.samples-winner.samples
        equal = [i for i, point in enumerate(CASES) if point[0] == point[1]]
        print(label, "wins, ties, losses, equal-global wins and range",
              (gap > 0).sum(), (gap == 0).sum(), (gap < 0).sum(),
              (gap[equal] > 0).sum(), gap.min(), gap.max())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the binary checks")
    parser = ArgumentParser(description=__doc__)
    for name in (*BATCHES, "confirm", "previous", "prior_fourth"):
        parser.add_argument(name, type=Path)
    audit(parser.parse_args())
