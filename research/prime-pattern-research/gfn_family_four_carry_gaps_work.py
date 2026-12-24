"""Connected short-square checks and offline cost tests of both gap groupings."""

from contextlib import redirect_stdout
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_five_exchange_work as probe
import gfn_discovery_rotated_recover as reference
import gfn_family_four_carry_gaps as gaps
from gfn_discovery_carry_pivot import classes
from gfn_discovery_carry_pivot_work import terms
from gfn_discovery_direct_kernel import CARRY, PLAN
from gfn_family_join_bias import join, linked, panels, variant
from gfn_five_sources import _replace


def group_first(header, p, order="normal", position="normal"):
    start = header.index("    const W common =", header.index("    First result;"))
    end = header.index("    //", start)
    assert header[start:end].count("paired<5>") == 1
    groups = [classes(w) for w in p.matrix]
    rows = list(range(6))
    if order == "reverse":
        rows.reverse()
    elif order == "late":
        rows.sort(key=lambda j: len(groups[j]), reverse=True)
    lines = []
    for j in rows:
        assert all(len(g) <= 2 for g in groups[j])
        if position != "normal":
            groups[j].sort(key=len, reverse=position == "first")
        products = "+".join(terms(g, p.matrix[j]) for g in groups[j])
        lines.append(f"    const W sum{j} = {products};")
        lines.append(f"    result.p[{j}] = reduce(sum{j},plan.q[{j+5}]);")
        lines.append(f"    result.sent[{j}] = S(U(x[{j+5}])-U(result.p[{j}]));")
    return header[:start]+"\n".join(lines)+"\n"+header[end:]


def group_last(header, p, grouped, reverse=False):
    """Use direct v products and keep the common h times previous correction."""
    start = header.index("    const W common = x.common+cross;")
    end = header.index("    #pragma unroll\n    for (int i=5;", start)
    assert header[start:end].count("paired<8>") == 1
    lines = []
    for i in (reversed(range(5)) if reverse else range(5)):
        pieces = classes(p.output_weights(1, i)[:6]) if grouped else [[j] for j in range(6)]
        lines.extend(["    {", f"        constexpr Row row = plan.output[{i}];",
                      "        constexpr S h = row.weight[6], prior = row.weight[7];",
                      "        constexpr Row local = {{h,prior},I(h)*prior};",
                      "        W value = paired<2>(correction,local,cross);"])
        for group in pieces:
            assert 1 <= len(group) <= 2
            for a in (1, 3):
                assert len({p.output_weights(a, i)[j] for j in group}) == 1
            operands = "+".join(f"x.terms[{j}]" for j in group)
            lines.append(f"        value += W(I({operands})*row.weight[{group[0]}]);")
        lines.extend([f"        value += W(I(alpha)*plan.alpha[{i}]);",
                      f"        output[{i}*stride] = U(reduce(value,plan.q[{i}]));", "    }"])
    return header[:start]+"\n".join(lines)+"\n"+header[end:]


def versions(radix, solo, joint, target):
    with redirect_stdout(None):
        files = variant(linked(radix, False), "plus_both")
    control = reference.plan(radix)
    assert files[PLAN] == parameters(control)
    original = files[CARRY]
    yield "control", control, original
    first = gaps.rescale(radix, *solo)
    yield "scaled", first, original
    yield "first", first, group_first(original, first)
    both = gaps.rescale(radix, *joint)
    gaps.verify_matches(both, target)
    first_header = group_first(original, both)
    yield "paired", both, first_header
    yield "direct", both, group_last(first_header, both, False)
    yield "joint", both, group_last(first_header, both, True)


def parameters(p):
    return "".join(reference.parameters(p, a) for a in (1, 3))


def check(folder, cases):
    """Run the identical compiled code through the existing dense integer oracle."""
    source = ["#include <stdint.h>\n#include <stdio.h>\n#include <stdlib.h>",
              f"constexpr int n = {reference.LENGTH};",
              'int read_word() { int x; if (scanf("%d",&x)!=1) exit(2); return x; }']
    driver = _replace(reference.DRIVER, "namespace short_carry", "namespace direct")
    calls = []
    for index, (_, p, header) in enumerate(cases):
        body = _replace(header.removeprefix("#pragma once\n"), f"#include <{PLAN}>", parameters(p))
        source.extend([f"namespace trial{index} {{", body, driver, "}"])
        for a in (1, 3):
            calls.append(f"case {4*index+a}: trial{index}::step<{a}>(); break;")
    source.extend(["int main() { switch (read_word()) {", *calls, "default: return 1; } }"])
    binary = folder/"carry"
    run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror", "-fsanitize=undefined",
         "-fno-sanitize-recover=all", "-x", "c++", "-", "-o", binary],
        input="\n".join(source), text=True, check=True, timeout=45)
    rejected = 0
    factors = (1, 3, 3, 1)
    for index, (label, p, _) in enumerate(cases):
        rng = Random(20261223071)
        # This trajectory ends in an exact zero carry. Keep it as a regression case.
        zero = (3,) if label == "first-tight-late-first" and p.radix == panels()["public"] else ()
        rejected += reference.replay(binary, index, p, factors, rng, reference.signed_limits(),
                                     zero_steps=zero)
    assert rejected == 2*(len(factors)-1)*len(cases)
    steps = len(factors)*len(cases)
    print("Steps, emitted words, injected faults rejected", steps, steps*reference.LENGTH*11, rejected)


def quote(folder, cases):
    kernel = probe.parity.kernel
    (folder/"cuda_runtime.h").write_text(kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE)
    (folder/"cooperative_groups.h").write_text(kernel.STUB)
    source = probe.probe_source(folder, 484, False)
    results = {}
    for label, p, header in cases:
        (folder/CARRY).write_text(header)
        (folder/PLAN).write_text(parameters(p))
        for name, body, ops in probe.parity.kernel_bodies(folder, source):
            a = int(name.split("ILi")[1][0])
            assert not any(op.startswith(("ld.local", "st.local", "call")) for op in ops)
            counts, details, _ = probe.costs(body, ops)
            loop, wide, _, live, setup, extra = details
            visits = counts.total()
            doubled = visits+probe.wide_count(counts)
            assert visits == 65536*loop+setup and doubled == visits+65536*wide+extra
            results[label, a] = visits, doubled, live, loop, wide
    assert len(results) == 2*len(cases)
    return results


def schedules(radix, trials):
    with redirect_stdout(None):
        original = variant(linked(radix, False), "plus_both")[CARRY]
    yield "control", reference.plan(radix), original
    for name, (solo, joint, target) in trials.items():
        first = gaps.rescale(radix, *solo)
        both = gaps.rescale(radix, *joint)
        gaps.verify_matches(both, target)
        for order in ("normal", "reverse", "late"):
            for pos in ("first", "last"):
                label = f"first-{name}-{order}-{pos}"
                yield label, first, group_first(original, first, order, pos)
            header = group_first(original, both, order)
            for reverse in (False, True):
                label = f"joint-{name}-{order}-"+("reverse" if reverse else "normal")
                yield label, both, group_last(header, both, True, reverse)


def qualifies(prices, name):
    for a in (1, 3):
        unit, double, live, *_ = prices[name, a]
        base, higher, peak, *_ = prices["control", a]
        if unit >= base or double >= higher or live > peak:
            return False
    return True


def reorder(samples, trials):
    cases = list(schedules(samples["public"], trials))
    with TemporaryDirectory() as tmp:
        prices = quote(Path(tmp), cases)
    selected = {"control"}
    for family in ("first", "joint"):
        names = [name for name, _, _ in cases if name.startswith(family)]
        scores = {name: tuple(map(max, zip(prices[name, 1][:3], prices[name, 3][:3], strict=True)))
                  for name in names}
        passed = [name for name in names if qualifies(prices, name)]
        print(family, "trials, passing, distinct worst profiles", len(names), len(passed),
              sorted(set(scores.values())))
        if passed:
            selected.add(min(passed, key=lambda name: (scores[name], name)))
    assert selected == {"control", "first-tight-late-first"}
    for name in ("public", "low", "high", "balanced"):
        print("Selected input", name)
        cases = [case for case in schedules(samples[name], trials) if case[0] in selected]
        with TemporaryDirectory() as tmp:
            check(Path(tmp), cases)
            prices = quote(Path(tmp), cases)
        for label in sorted(selected-{"control"}):
            assert qualifies(prices, label)
            print("Confirmation", name, label, prices[label, 1], prices[label, 3])


def main():
    solo, joint, target = gaps.optimize(False)
    for scales in (solo, joint):
        gaps.ranges(*scales)
    samples = panels() | {"balanced": 4*join.BALANCED**4}
    records = []
    for name in ("public", "low", "high", "balanced"):
        cases = list(versions(samples[name], solo, joint, target))
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            print("Input", name)
            check(folder, cases)
            prices = quote(folder, cases)
        records.append(prices)
        for label, _, _ in cases:
            first, last = prices[label, 1], prices[label, 3]
            print(label, first, "same" if first == last else last)
    for label, _, _ in cases[1:]:
        changes = [[row["control", a][j]-row[label, a][j] for j in range(3)]
                   for row in records for a in (1, 3)]
        worst = tuple(map(min, zip(*changes, strict=True)))
        print(label, "minimum savings in unit, extra-wide and live words", worst,
              "pass", min(worst[:2]) > 0 and worst[2] >= 0)
    tighter = gaps.optimize(False, gaps.CORRELATED)
    for scales in tighter[:2]:
        gaps.ranges(*scales, gaps.CORRELATED)
    reorder(samples, {"old": (solo, joint, target), "tight": tighter})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the replay checks")
    main()
