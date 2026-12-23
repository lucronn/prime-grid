"""Apply the interior-exchange policy to both arms of the packed comparison."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from pathlib import Path

from gfn_carry_mid_cost import ROLES, audit
from gfn_carry_mid_matched import choose, stretches
from gfn_carry_mid_matched_check import audit as check_order
from gfn_carry_mid_cost import kernels, middle, pipeline
from gfn_skip_bank_issue import profile
from gfn_skip_compact import bank, sources
from gfn_skip_compact_weights import bounds, costs, worst


EXPECTED = {
    "packed": (0, 0),
    "lane-negative": (195388, -208728),
    "grouped-lane": (508428, 262908),
    "lane": (693454, 91502),
    "wide": (563674, 586),
}


def replay(folder):
    """Check selected plans independently of the exhaustive subset solver."""
    summaries = []
    for name, code, words in kernels(folder):
        center = "6middle" in name
        roles = {"middle": middle(code)} if center else {r: (c, n) for r, c, n in pipeline(code)}
        saved = {r: 0 for r in roles}
        for left, right, skip in stretches(code):
            if skip or right-left < 8 or not any(c[left] for c, _ in roles.values()):
                continue
            controls = words[left:right]
            _, credit, _, _ = choose(tuple(code[left:right]), tuple(w >> 41 & 15 for w in controls),
                                     tuple(w >> 52 & 63 for w in controls))
            for r, (counts, n) in roles.items():
                saved[r] += n*counts[left]*credit
        if center:
            mid = saved
        else:
            summaries.append(saved)
    assert len(summaries) == 2 and summaries[0] == summaries[1]
    return summaries[0] | mid


def measure(folder):
    arm, point = folder.name.split("_")
    data = bank.sources(arm, point) if arm == "packed" else sources(arm, point)
    assert all((folder/name).read_text() == body for name, body in data.items())
    with redirect_stdout(None):
        base = profile(folder)[0]
    independent = audit(folder)
    for src, dst in (("visits", "visits"), ("distance", "distances"), ("wait", "waits")):
        assert tuple(independent[r][src] for r in ROLES) == base[dst]
    saved = replay(folder)
    gains, _, pipeline_plans, middle_plans = check_order(folder)
    assert all(gains["multiple", r] == saved[r] for r in ROLES)
    revised = dict(base)
    revised["distances"] = tuple(n-saved[r] for n, r in zip(base["distances"], ROLES, strict=True))
    return base, revised, saved, pipeline_plans, middle_plans


def ratios(arm, test, ref, limits):
    agg, (peak, pair, weights) = worst(costs(test), ref, limits)
    change = (1-agg, 1-peak)
    print(arm, *(round(float(100*x), 7) for x in change), pair, weights)
    return tuple(round(10**8*x) for x in change)


def compare(packed, joined, single):
    results = {}
    for arm in EXPECTED:
        root = {"packed": packed, "lane-negative": joined, "grouped-lane": joined}.get(arm, single)
        one = measure(root/(arm+"_one"))
        if arm in ("packed", "lane-negative"):
            assert one == measure(root/(arm+"_four"))
        assert all(one[0][k] == results.get("packed", one)[0][k] for k in ("loads", "bytes"))
        print(arm, *(one[2][r] for r in ROLES), sum(one[2].values()), len(one[3]), len(one[4]))
        results[arm] = one
    assert sum(results["lane-negative"][2].values()) == 2_025_408
    for ref_index in (0, 1):
        base = costs(results["packed"][ref_index])
        limits = bounds(base)
        assert worst(base, base, limits)[0] == Fraction(1)
        if not ref_index:
            print("Compiled control sweep")
            for arm, row in results.items():
                assert ratios(arm, row[0], base, limits) == EXPECTED[arm]
        print("Exchange vs packed with exchange =", bool(ref_index))
        for arm, row in results.items():
            ratios(arm, row[1], base, limits)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("packed", type=Path)
    cli.add_argument("joined", type=Path)
    cli.add_argument("single", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable native and placement checks")
    compare(args.packed, args.joined, args.single)
