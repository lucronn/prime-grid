"""Bound the late/K peak-work ratio for all fixed nonnegative price mixtures.

K's two nontrivial Pareto fronts have the same difference 16*(47,10,-3).
On either side of the resulting plane K is linear. The late cost, a sum
of maxima of linear forms, is subadditive and positively homogeneous.
So on each cone, an upper bound late <= r*K on its generating rays holds
on every nonnegative combination of those rays. The three coordinate axes
and the two intersections of the plane with the coordinate faces suffice.

Prices for visits, fixed spacing and wait sites apply to every block, role
and epoch. Variable stalls and grid polling lie outside this work model.
"""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from pathlib import Path
from struct import pack

from gfn_discovery_centered_native import BINARIES
from gfn_discovery_direct_paths import roles
from gfn_discovery_middle_native import profile
from gfn_discovery_parity_native import inspect
from gfn_discovery_parity_work import paths
from gfn_discovery_shift_order import words
from gfn_discovery_split_native import IMAGES, routes
from gfn_discovery_torus_native import verify_digest
from gfn_skip_compact_weights import dot


RAYS = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (3, 0, 47), (0, 3, 10))
PRICES = {
    "skipped": (95080560, 203722280, 4665440, 493147120, 655402040),
    "late": (89990600, 192571480, 4565120, 473229880, 623360840),
}


def common_costs(code, times):
    middle, = [profile(body, times[name])[:3] for name, body in code.items() if "middle" in name]
    left, right = [paths(body, times[name]) for name, body in code.items() if "columns" in name]
    # Each exit includes the three wholly padded warps.
    first, third = [paths(body, times[name]) for name, body in code.items() if "direct_exit" in name]
    assert first == third
    edge = tuple(45056*(x+y)+z for x, y, z in zip(left, right, first, strict=True))
    return tuple(45056*v for v in middle), edge


def role_costs(body, timing, mode):
    selected = roles(body, False) if mode == "skipped" else routes(mode, body)
    return {
        role: (len(path), sum(timing[i][0] for i in path), sum(bool(timing[i][1]) for i in path))
        for role, path in selected.items()
    }


def block_cost(word, costs):
    lower = ("idleI", "F", "I")[word & 3]
    tag = word >> 24
    if tag == 0:
        upper = {"seed": 1, "skip": 15}
    elif tag < 128:
        upper = {"C": 16}
    elif tag == 255:
        upper = {"idleC": 16}
    else:
        upper = {"N": 8, "idleN": 8}
    return tuple(16*costs[lower][i]+sum(n*costs[k][i] for k, n in upper.items()) for i in range(3))


def front(points):
    def dominates(other, point):
        return other != point and all(a >= b for a, b in zip(other, point, strict=True))

    return tuple(sorted(p for p in points if not any(dominates(q, p) for q in points)))


def check_control(fronts):
    pairs = {f: n for f, n in fronts.items() if len(f) > 1}
    assert pairs == {
        ((16304, 35104, 816), (17056, 35264, 768)): 114,
        ((9920, 22000, 592), (10672, 22160, 544)): 12,
    }
    assert sum(n for f, n in fronts.items() if len(f) == 1) == 16
    for first, second in pairs:
        assert tuple(y-x for x, y in zip(first, second, strict=True)) == (16*47, 16*10, -16*3)


def audit_image(root, d, mode):
    folder = root/f"{d}_{mode}"/"parity"
    control = mode == "skipped"
    digest = verify_digest(folder, (BINARIES if control else IMAGES)[d, mode])
    with redirect_stdout(None):
        code, times = inspect(folder, expected_digest=digest)
        epochs = words((folder/"gfn_aligned_octet_dispatch.inc").read_text(), 142 if control else 130)
        common = common_costs(code, times)
    table = b"".join(pack("<152I", *row, *([0]*(152-len(row)))) for row in zip(*epochs, strict=True))
    assert (folder/"square.cubin").read_bytes().count(table) == 1
    first, third = [role_costs(body, times[name], mode)
                    for name, body in code.items() if "pipeline" in name]
    assert first == third
    fronts = Counter(front({block_cost(word, first) for word in row}) for row in epochs)
    if control:
        check_control(fronts)

    def price(ray):
        # Price each block before taking the maximum in its epoch.
        peak = sum(n*max(dot(point, ray) for point in f) for f, n in fronts.items())
        return 1280*dot(first["entry"], ray)+40*peak

    prices = tuple(map(price, RAYS))
    assert prices == PRICES[mode]
    print(d, mode, "boundary prices", prices)
    return common, prices, fronts


def audit(root):
    results = {}
    for mode in PRICES:
        results[mode] = audit_image(root, "484", mode)
        assert results[mode] == audit_image(root, "538", mode)
    common, old, _ = results["skipped"]
    other, new, _ = results["late"]
    assert common == other == ((59789312, 127283200, 2748416), (82636468, 174159732, 4078695))
    middle, edge = common
    print("Rays (visits, spacing, waits)", RAYS)
    for length in (32, 33, 1537, 1584):
        savings = []
        for ray, before, after in zip(RAYS, old, new, strict=True):
            fixed = dot(edge, ray)+length*dot(middle, ray)
            baseline = fixed+(length-1)*before
            savings.append(Fraction(100*(length-1)*(before-after), baseline))
        assert 0 < savings[2] < min(savings[:2]+savings[3:])
        print(length, "peak saving %", [round(float(s), 9) for s in savings], "minimum", savings[2])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable binary and pricing checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    audit(parser.parse_args().root)
