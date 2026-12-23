"""Exact placement sensitivity for the compiled column schedules."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path

from gfn_floor_placement import ROLES
from gfn_skip_bank_issue import profile
from gfn_skip_compact import SELECTED, sources
from gfn_skip_direct_counts import BLOCKS
from gfn_skip_relay_critical import supports


KEYS = ("visits", "distances", "waits")
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def costs(data):
    """Give each possible resident set its three prices, including the middle once."""
    table = {pair: [] for pair in ROLES}
    table["step"] = []
    for metric in KEYS:
        *totals, middle = data[metric]
        by_role = {}
        for role, total, count in zip("CFI", totals, BLOCKS, strict=True):
            assert total % count == 0
            by_role[role] = total // count
        for pair in ROLES:
            load = sum(by_role[key] for key in pair)
            table[pair].append(middle + 40 * load)
        table["step"].append(sum(data[metric]))
    return table


def dot(row, weights):
    return row[0]*weights[0] + row[1]*weights[1] + row[2]*weights[2]


def rays(rows):
    """Intersect coordinate planes and equal-price planes of active control pairs."""
    result = set(AXES)
    for peak in rows:
        planes = list(AXES)
        for other in rows:
            difference = tuple(a-b for a, b in zip(peak, other, strict=True))
            if min(difference) < 0 < max(difference):
                planes.append(difference)
        for (a, b, c), (d, e, f) in combinations(planes, 2):
            cross = (b*f-c*e, c*d-a*f, a*e-b*d)
            divisor = gcd(*cross)
            if divisor == 0 or min(cross) < 0 < max(cross):
                continue
            weights = tuple(abs(x)//divisor for x in cross)
            if dot(peak, weights) == max(dot(row, weights) for row in rows):
                result.add(weights)
    return result


def bounds(control):
    """For each candidate pair and ray, keep the smallest feasible control peak."""
    limits = {pair: {} for pair in ROLES}
    for shape in supports():
        rows = [control[pair] for pair in shape]
        for weights in rays(rows):
            price = max(dot(row, weights) for row in rows)
            for pair in shape:
                previous = limits[pair].get(weights, price)
                limits[pair][weights] = min(price, previous)
    return limits


def worst(table, control, limits):
    aggregate = max(Fraction(a, b) for a, b in zip(table["step"], control["step"], strict=True))
    placement = max((Fraction(dot(table[pair], w), old), pair, w)
                    for pair in ROLES for w, old in limits[pair].items())
    return aggregate, placement


def survey(bank, folders):
    with redirect_stdout(None):
        reference = profile(bank/"packed_one")[0]
        assert profile(bank/"packed_four")[0] == reference
    control = costs(reference)
    limits = bounds(control)
    aggregate, (peak, _, _) = worst(control, control, limits)
    assert aggregate == peak == 1
    builds = {"packed": reference}
    for root in folders:
        for path in sorted(root.glob("*_one")):
            name = path.name.removesuffix("_one")
            if name == "readonly":
                continue  # The compiler spill check already disqualifies this build.
            assert name not in builds
            assert all((path/k).read_text() == v for k, v in sources(name, "one").items())
            with redirect_stdout(None):
                data = profile(path)[0]
                other = root/(name+"_four")
                if other.exists():
                    assert all((other/k).read_text() == v for k, v in sources(name, "four").items())
                    assert profile(other)[0] == data
            assert all(data[key] == reference[key] for key in ("loads", "bytes"))
            builds[name] = data
    print("Alternatives", len(builds)-1, "placement types", len(supports()))
    print("Build, middle, worst aggregate and peak savings %, limiting pair, weights")
    for name, data in builds.items():
        variants = {"compiled": data}
        for middle in ("packed", "negative", "biased"):
            adjusted = {key: (*data[key][:3], builds[middle][key][-1]) for key in KEYS}
            if any(adjusted[key] != data[key] for key in KEYS):
                variants["synthetic-"+middle] = adjusted
        for label, candidate in variants.items():
            total, (peak, pair, weights) = worst(costs(candidate), control, limits)
            if max(total, peak) < 1 or (name == SELECTED and label == "compiled"):
                print(name, label, round(float(100*(1-total)), 6),
                      round(float(100*(1-peak)), 6), pair, weights)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("bank", type=Path)
    parser.add_argument("folders", type=Path, nargs="+")
    args = parser.parse_args()
    survey(args.bank, args.folders)
