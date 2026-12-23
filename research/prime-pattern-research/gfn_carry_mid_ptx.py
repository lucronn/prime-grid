"""Compare centered middle and column arithmetic with the lane-negative control."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_carry_center as columns
import gfn_carry_center_back as reverse
import gfn_carry_center_ptx as ptx
import gfn_carry_mid as forward
import gfn_carry_mid_back as inverse
import gfn_skip_compact as compact
from gfn_five_sources import _replace
from gfn_skip_front_map import LAYOUT


ARMS = ("control", "forward", "middle", "both", "ordinary")


def sources(arm, point, explicit=False):
    data = compact.sources(compact.SELECTED, point)
    assert arm in (*ARMS, "splits", "joins") and compact.SELECTED == "lane-negative"
    if arm == "splits":
        data[LAYOUT] = forward.install(columns.install(data[LAYOUT]))
    elif arm == "joins":
        data[LAYOUT] = inverse.install(reverse.install(data[LAYOUT]))
    elif arm != "control":
        body = forward.install(columns.install(data[LAYOUT]))
        if arm != "forward":
            body = inverse.install(body)
        if arm in ("both", "ordinary"):
            body = reverse.install(body)
        else:
            body = _replace(body, "(Base==2 || Base==32) && !skip_forward", "false")
        if arm != "both":
            body = _replace(body, "else if constexpr (!skip_forward)",
                            "else if constexpr (Base>=512 && !skip_forward)")
        data[LAYOUT] = body
    if explicit:
        ptx.explicit_round(data)
    return data


def compare(point, explicit):
    print(point, "explicit", explicit, " ".join(ARMS))
    records = {}
    with TemporaryDirectory() as tmp:
        for arm in ARMS:
            data = sources(arm, point, explicit)
            records[arm] = ptx.compile_arm(Path(tmp), data)
            if arm in ("middle", "both"):
                print(arm, compact.moved.fingerprint(data))
    for name, base in sorted(records["control"].items()):
        codes = [records[arm][name] for arm in ARMS]
        print(name, *[code.total() for code in codes])
        control, split, middle, both, ordinary = codes
        if name == "middle":
            assert middle == both == ordinary
            print("Forward adds", dict(split-control), "removes", dict(control-split))
            print("Inverse adds", dict(middle-split), "removes", dict(split-middle))
        else:
            assert base == split == middle
            if name == "exit_forward":
                assert base == ordinary
            else:
                assert both == ordinary
        for op in set().union(*codes):
            if op.startswith(("bar.", "shfl.", "vote.", "ld.", "st.")):
                assert all(code[op] == base[op] for code in codes), (name, op)
    return records


def join(point, arm):
    from gfn_carry_mid_join import harness
    from gfn_skip_signal_join import check
    assert arm in ("middle", "both")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        reference = harness(folder) if arm == "both" else None
        check(folder, "center-"+arm, point, data=sources(arm, point), paired_reference=True,
              harness=reference)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--join", choices=("middle", "both"))
    cli.add_argument("--point", choices=("one", "four"), default="one")
    cli.add_argument("--explicit", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable source and arithmetic checks")
    if args.join:
        join(args.point, args.join)
    else:
        compare(args.point, args.explicit)
