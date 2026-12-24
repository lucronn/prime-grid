"""Link the selected forward preconditioning with the B and chained controls."""

from argparse import ArgumentParser
from pathlib import Path

from gfn_family_dot_audit import audit
from gfn_family_dot_link import MIDDLE, REFERENCE, UNIT, archive, linked, named_middle, stage
from gfn_family_dot_preflight import preflight
from gfn_family_middle_balance import SUBSETS, layout, masks
from gfn_five_sources import _replace


ARM = "mask26"
EXPECTED = "e404cb41276c8335b8d602819c562be12aa8b21c0bbd71f0b1777399454e31f5"

# Independently encode just the five private planes across the two bases.
# The older columns and every depth-three load use their original slots.
ROOTS = """std::vector<folded_transform::Bank> balanced_roots() {
    auto table = folded_transform::roots();
    for (auto& bank : table) {
        const unsigned factor = 2u-unsigned(bank.first[0].value);
        const auto precondition = [factor](auto& root) {
            root.value = int(unsigned(root.value)*factor);
        };
        for (int b : {512,8192}) {
            const int prior = (b-2)/15;
            for (int i=0; i<b; ++i) {
                if (b==8192) precondition(bank.first[2+2*prior+i]);
                auto& pair = bank.twins[7*prior+i+2*b];
                precondition(pair.a);
                precondition(pair.b);
            }
        }
    }
    return table;
}

"""


def middle(header):
    """Give the selected helpers their own namespace and the kernel the trial ABI."""
    trial = layout(named_middle(header, {"both": "both"}), *SUBSETS[ARM])
    marker = "__global__ void __launch_bounds__(256,3) both("
    begin = trial.index(marker)
    end = trial.index("\n}", begin)+2
    body = trial[begin:end].replace(" both(", " alternate(")
    assert body.count("    run<") == 5
    body = body.replace("    run<", "    balanced_ops::detail::run<")
    body = _replace(body, "    terminal(", "    balanced_ops::detail::terminal(")
    helpers = (trial[:begin]+trial[end:]).replace("namespace reuse_transform", "namespace balanced_ops")
    control = named_middle(header, {"chain": "chain"})
    return helpers+"\n"+_replace(control, marker, body+"\n"+marker)


def program():
    # Reuse the three-slot driver, replacing its entire middle unit.
    data = linked("root")
    data[MIDDLE] = middle(archive()[MIDDLE])
    assert SUBSETS[ARM][:2] == ("chain", "positive") and masks(SUBSETS[ARM][2]) == (2, 3)
    body = data[UNIT]
    body = _replace(body, "void experiment() {", ROOTS+"void experiment() {")
    body = _replace(body, "void compare(const folded_transform::Bank* k)",
                    "void compare(const folded_transform::Bank* k, const folded_transform::Bank* changed)")
    body = _replace(body, "alternate_segment::Buffers{state.image,work,k,",
                    "alternate_segment::Buffers{state.image,work,changed,")
    body = _replace(body, "auto* k = initialize('A',alternate_segment::resources,folded_transform::roots,",
                    "auto* changed = initialize('A',alternate_segment::resources,balanced_roots,")
    body = _replace(body, "auto* m = initialize('C',", "control.clear();\n    auto* k = initialize('C',")
    body = _replace(body, """    // Setup for each arm was measured above. Use one root address in all runs.
    check(cudaFree(m));
""", "")
    body = _replace(body, "comparison.compare(k);", "comparison.compare(k,changed);")
    body = _replace(body, "    check(cudaFree(k));", "    check(cudaFree(changed));\n    check(cudaFree(k));")
    assert body.count("::Buffers{state.image,work,k,") == 2
    data[UNIT] = body
    return data


def check_roots(folder):
    """Compare the launcher's root conversion with the independent host generator."""
    from subprocess import run
    from tempfile import TemporaryDirectory

    from gfn_family_middle_balance import COMPILER, PRIMES, integrated, plan, rounded

    data = integrated(plan())
    header = data[rounded.LAYOUT]
    candidate = layout(header, *SUBSETS[ARM])
    test = r"""
#include <cassert>
#include <cstring>
#include <iostream>
#include <memory>
#include "ordinary.cuh"
#include "selected.cuh"
namespace folded_transform = pair_transform;
""" + _replace(ROOTS, "balanced_roots() {\n    auto table = folded_transform::roots();",
               """balanced_roots(unsigned q) {
    std::vector<folded_transform::Bank> table(1);
    folded_transform::detail::make_roots(table.data(),q);""") + """
int main() {
    unsigned q;
    int count = 0;
    while (std::cin >> q) {
        const auto table = balanced_roots(q);
        auto selected = std::make_unique<selected_transform::Bank>();
        selected_transform::detail::make_roots(selected.get(),q);
        assert(!std::memcmp(table.data(),selected.get(),sizeof(*selected)));
        ++count;
    }
    assert(count == 64);
    std::cout << "Independent packed banks matched " << count << '\\n';
}
"""
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name in (rounded.ARITHMETIC, "gfn_dither_ntt.h"):
            (work/name).write_text(data[name])
        (work/"ordinary.cuh").write_text(header)
        (work/"selected.cuh").write_text(candidate.replace("namespace pair_transform", "namespace selected_transform"))
        (work/"roots.cpp").write_text(test)
        run([*COMPILER, "-I.", "roots.cpp", "-o", "roots"], cwd=work, check=True, timeout=60)
        run([work/"roots"], input=" ".join(map(str, PRIMES)), text=True, cwd=work, check=True, timeout=60)
    assert ROOTS in (folder/UNIT).read_text()


def root_sweep(programs):
    """Vary only root latency on [32,512], holding work, shared, release at 64,8,1."""
    from fractions import Fraction
    from itertools import combinations

    from gfn_family_middle_pairs_waits import path_forms, reverse

    lines = {}
    for arm, rows in programs.items():
        by_slope = {}
        for (a, b, c, e), intercept in path_forms(rows).items():
            value = intercept+64*b+8*c+e
            by_slope[a] = max(by_slope.get(a, value), value)
        lines[arm] = sorted(by_slope.items())
        print("Root delay lines", arm, lines[arm])

    def winner(arm, root):
        return max((a*root+b, a) for a, b in lines[arm])

    def knots(arms):
        points = {Fraction(32), Fraction(512)}
        for (a, b), (c, d) in combinations([line for arm in arms for line in lines[arm]], 2):
            if a != c:
                point = Fraction(d-b, a-c)
                if 32 < point < 512:
                    points.add(point)
        return sorted(points)

    for arm, rows in programs.items():
        for r in knots([arm]):
            assert winner(arm, r)[0] == reverse(rows, (r, 64, 8, 1))
    for reference in ("both", "chain"):
        points = knots([reference, "alternate"])
        last = None
        for lo, hi in zip(points, points[1:]):
            r = (lo+hi)/2
            cost, _ = winner(reference, r)
            changed, _ = winner("alternate", r)
            diff = cost-changed
            sign = (diff > 0)-(diff < 0)
            if sign != last:
                print("Root range from", lo, reference, "minus trial sign", sign)
                last = sign
            if winner(reference, lo)[0] == winner("alternate", lo)[0]:
                print("Tie", reference, lo, winner(reference, lo)[0])
            assert diff == reverse(programs[reference], (r, 64, 8, 1))-reverse(
                programs["alternate"], (r, 64, 8, 1))


def delays(folder):
    from gfn_family_dot_audit import ARMS, linked_names
    from gfn_family_middle_pairs_waits import CASES, ROW, forward, reverse

    listing = (folder/"assembly.txt").read_text()
    blocks = {s.split()[0]: s for s in listing.split("Function : ")[1:]}
    names = linked_names()
    costs, programs = {}, {}
    for key, arm in ARMS.items():
        rows = []
        for _, op, _, high in ROW.findall(blocks[names[key]]):
            rows.append((op.strip(), int(high, 16) >> 41))
            if op.strip() == "EXIT":
                break
        assert rows[-1][0] == "EXIT"
        programs[arm] = rows
        costs[arm], groups = forward(rows)
        assert all(reverse(rows, point) == cost for point, cost in zip(CASES, costs[arm], strict=True))
        print(arm, "wait classes", groups)
    for baseline in ("both", "chain"):
        delta = costs["alternate"]-costs[baseline]
        for mode in ("all", "equal global delays"):
            indices = [i for i, point in enumerate(CASES) if mode == "all" or point[0] == point[1]]
            diff = delta[indices]
            print(baseline, mode, "won, tied, lost", (diff < 0).sum(), (diff == 0).sum(),
                  (diff > 0).sum(), "min, max difference", diff.min(), diff.max())
            for k in (indices[diff.argmin()], indices[diff.argmax()]):
                print(CASES[k], "baseline, changed", costs[baseline][k], costs["alternate"][k])
    root_sweep(programs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable program checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "audit"))
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    stage(args.folder, program(), write=args.action == "stage")
    if args.action == "stage":
        check_roots(args.folder)
        preflight(args.folder)
    else:
        hashes = audit(args.folder)
        assert hashes == {**REFERENCE, "alternate": EXPECTED}
        print("Linked code matches the two controls and mask 26.")
        delays(args.folder)
