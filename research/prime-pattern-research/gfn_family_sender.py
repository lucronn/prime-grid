"""Stage and audit encoded neighboring-column carries on the linked SM75 path."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import gfn_discovery_compact_link as link
import gfn_discovery_compact_price as price
import gfn_discovery_dot as dot
import gfn_discovery_parity_kernel as parity
from gfn_discovery_pivot_native import reduction, wait_range
from gfn_five_sources import _replace


CONTROLS = {"sent": "base", "both": "dots", "full": "plain"}
NEIGHBORS = {"five": (5,), "six": (6,), "add2": (2, 5, 6), "add8": (5, 6, 8)}
MODES = ("base", "dots", "plain", *CONTROLS, *NEIGHBORS)
ORIGINAL = "c6a72306ac3205daccd500f53fdb84d497c4ec0ceccefc1ec04713739d374c5c"


def header(mode):
    assert mode in MODES
    source = parity.carry()
    assert sha256(source.encode()).hexdigest() == ORIGINAL
    products = CONTROLS.get(mode, mode)
    if products != "base":
        source = dot.source(source, "linear")
    if products == "dots" or products in NEIGHBORS:
        lengths = NEIGHBORS.get(products, (5, 6))
        condition = " || ".join(f"Count=={length}" for length in lengths)
        source = _replace(source, "Count==2 || Count==5 || Count==6 || Count==8", condition)
    if mode not in CONTROLS:
        return source
    # Encode after applying the parity correction. The receiver can add the
    # exchanged word directly when forming the low Montgomery multiplier.
    tag = "    result.sent[0] = S(U(w)-(((U(plan.q[5])^sign)-sign)&mismatch));"
    source = _replace(source, tag, tag+"""
    #pragma unroll
    for (int j=0; j<6; ++j) {
        result.sent[j] = S(U(result.sent[j])*(2u-U(plan.q[5+j])));
    }""")
    source = reduction(source, "mad")
    source = _replace(source, "prepared+U(previous[j])*inverse", "prepared+U(previous[j])")
    # L-1-f lies in [0, R) for every signed predecessor, even -2^31.
    return _replace(source, "plan.radix[j])+(W(1)<<31);", "plan.radix[j])+(W(1)<<31)-1;")


def implementation(plan, mode):
    params = "".join(parity.parameters(plan, a) for a in (1, 3))
    return plan, header(mode), params


def compare(results, name, control):
    """Intersect the endpoint tests over both parameter sets and both exit factors."""
    passes = True
    for metric in ("sum", "peak"):
        old = [row for case in results for row in case[control][metric]]
        new = [row for case in results for row in case[name][metric]]
        differences = [tuple(x-y for x, y in zip(a, b, strict=True))
                       for a, b in zip(old, new, strict=True)]
        passes &= all(v > 0 and s > 0 and w >= 0 for v, s, w in differences)
        print(name, "vs", control, metric, price.savings(old, new))
        if metric == "sum":
            # For combined peak cost one would need to recompute block maxima.
            print("  summed spacing plus wait penalty, strict bounds",
                  wait_range((0, 0, 0), differences),
                  "wins at zero", all(s > 0 for _, s, _ in differences))
    print(name, "vs", control, "passes every static test", passes)


def wait_sources(folder):
    """Recount masks on each dispatched path and the back edge for both factors."""
    code, times, _, (counts, _) = price.native(folder)
    totals = []
    for name, body in code.items():
        if "pipeline" not in name:
            continue
        timing = times[name]
        routes, start = price.paths(body)
        end = routes["F"][-1]
        assert start == 115 and body[end+4].startswith("VOTE.ANY ")
        visits = {k: price.tally(route, timing)[2]*counts[k] for k, route in routes.items()}
        visits["vote"] = 1280*141*int(bool(timing[end+4][1]))
        visits["loop"] = 1280*141*price.tally(range(end+5, end+9), timing)[2]
        visits["epoch"] = 1280*142*price.tally([51, 52, end+1, end+2, end+3], timing)[2]
        # Count startup separately, including partially active root banks.
        visits["setup"] = sum(n*price.tally(path, timing)[2] for n, path in (
            (1280, [*range(7), *range(42,51)]), (800, range(7,18)),
            (78*10, range(18,22)), (78*9, range(22,25)),
            (78*8, range(25,33)), (78*2, range(33,42))))
        common = [*range(53,62), *range(65,69), 109, 110, 114]
        visits["grid"] = 40*141*price.tally(32*common + list(range(69,103)), timing)[2]
        resident, _ = price.base_resident(folder, body, timing, False)
        assert sum(visits.values()) == resident[2]
        totals.append(visits)
    first, second = totals
    assert first == second
    return first


def wait_check(folder, results):
    old = wait_sources(folder/"base")
    new = wait_sources(folder/"dots")
    difference = {k: new[k]-old[k] for k in old}
    print(folder.name, "dots extra waits per resident step", difference)
    for before, after in zip(results["base"]["sum"], results["dots"]["sum"], strict=True):
        assert after[2]-before[2] == (price.LENGTH-1)*sum(difference.values())


def audit(root):
    results = []
    print("Visits, encoded spacing, wait sites. Corners", price.CORNERS)
    for d in (484, 538):
        word = price.actual(d)
        print(d, "mixed script", word)
        results.append({mode: price.scores(root/str(d)/mode, d, word, implementation)
                        for mode in MODES})
        wait_check(root/str(d), results[-1])
    for name in MODES[1:]:
        compare(results, name, "base")
        if name in CONTROLS and CONTROLS[name] != "base":
            compare(results, name, CONTROLS[name])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source and instruction checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "verify", "audit"))
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    link.panel(root, write=args.action=="stage", record=args.action=="audit",
               arms=MODES, generate=implementation, record_arm="full")
    if args.action == "audit":
        audit(root)
