"""Offline SM75 PTX comparison on the parity square's 142-round dispatch.

This uses the original, unstaged cooperative boundary. PTX local operations
are checked here. Register allocation, spills and issue timing require SASS.
"""

from collections import Counter
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_discovery_mont_pair import FUNNEL
from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_extremes import role, setup, signatures
from gfn_discovery_parity_kernel import kernel, plan, rounded
from gfn_discovery_parity_retime import order
from gfn_discovery_prefix_weight import paths, traces, work
from gfn_discovery_signed_branch import variant as arithmetic
from gfn_dither_columns_ptx import kernel_bodies
from gfn_family_quartet import compact, fused, sources, variant
from gfn_five_sources import _replace


ROLES = ("forward", "middle", "pipeline1", "pipeline3", "inverse", "exit1", "exit3")
WARPS = 45056
STEPS = 1584


def count(code):
    """Include predicated sites, addresses and explicit conversions."""
    result = Counter(s.lstrip("@!") for s in code)
    assert not any("local" in op or "call" in op for op in result)
    return result


def profile(ops):
    def sites(*prefixes):
        return sum(n for op, n in ops.items() if op.startswith(prefixes))

    widths = Counter()
    for op, n in ops.items():
        if op.startswith("ld.global."):
            match = re.search(r"\.(?:v(\d+)\.)?[busf](\d+)$", op)
            assert match, op
            width = int(match[1] or 1)*int(match[2])//8
            widths[width] += n
    products = [sites("mul."+kind+".", "mad."+kind+".") for kind in ("hi", "wide", "lo")]
    return (ops.total(), *products, sites("add.s64", "add.u64", "sub.s64", "sub.u64"),
            sites("cvt."), sites("bra"), sites("bar.", "barrier."), sites("shfl."),
            sites("ld.shared."), sites("st.shared."), sites("st.global."), widths.total(),
            sum(k*v for k, v in widths.items()), dict(sorted(widths.items())))


def forward_path(body, code, prices):
    # Recover the instruction mix for an active forward warp, in addition
    # to the static sites of the kernel containing all seven role paths.
    instructions, _, routes = traces(body)
    found = []
    for route in routes:
        names = [instructions[i].split()[0] for i in route]
        if "bar.warp.sync" in names or "st.global.b32" not in names:
            continue
        if names.index("shfl.sync.bfly.b32") < names.index("barrier.sync"):
            found.append(count(code[i] for i in route))
    forward, = found
    assert forward.total() == prices["fwd"]
    return forward


def measure(data):
    """Compile the supplied source bundle and check the dispatch paths."""
    modules, prices, active = {}, {}, {}
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        setup(folder, data)
        with (folder/"cuda_runtime.h").open("a") as handle:
            handle.write(FUNNEL)
        source = "#include <stdexcept>\n#include <square.cu>\n"
        for name, body, ops in kernel_bodies(folder, source):
            key = role(name)
            assert key in ROLES and key not in modules
            if "#define QUARTET_WIDE_MAD" in data[rounded.LAYOUT]:
                mirror = "#define QUARTET_COMPACT 1" in data[rounded.LAYOUT]
                expected = 148 if key=="middle" and mirror else 104
                if key in ("forward", "middle", "pipeline1", "pipeline3"):
                    assert ops["mad.wide.s32"] >= expected, (key, ops["mad.wide.s32"], expected)
            modules[key] = signatures(body, ops)
            assert count(modules[key][2]) == ops
            if key.startswith("pipeline"):
                assert body.count("barrier.sync 1, 512;") == 2
                assert body.count("barrier.sync 2, 512;") == 1
                assert ops["ld.const.b32"] == ops["bar.warp.sync"] == 1
                assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
                prices[key] = paths(body, ops)
                active[key] = forward_path(body, modules[key][2], prices[key])
    assert set(modules) == set(ROLES)
    assert prices["pipeline1"] == prices["pipeline3"]
    assert active["pipeline1"] == active["pipeline3"]
    return modules, prices["pipeline1"], active["pipeline1"]


def report(name, current, control, epochs):
    modules, prices, active = current
    old, previous, _ = control
    print(name, "sites hi wide lo add/sub64 cvt branches barriers shuffles",
          "shared_ld shared_st global_st global_ld global_ld_bytes ld_widths")
    for key in ROLES:
        flow, memory, code = modules[key]
        if key in ("forward", "middle", "pipeline1", "pipeline3"):
            print(key, *profile(count(code)))
        if flow != old[key][0]:
            print(key, "flow changed")
        if memory != old[key][1]:
            changes = Counter(dict(memory))
            changes.subtract(dict(old[key][1]))
            print(key, "memory site changes", {k: v for k, v in changes.items() if v})
    assert modules["exit1"] == old["exit1"] and modules["exit3"] == old["exit3"]
    print("Active forward path", *profile(active))
    print("Inverse column, exits 1/3, active inverse and carry",
          *(len(modules[k][2]) for k in ROLES[4:]), prices["inv"], prices["carry"])
    visits, peak = work(epochs, prices)
    prior, busiest = work(epochs, previous)
    print("Cooperative visits and peak, changes", visits, peak, visits-prior, peak-busiest)
    # Compare only non-exit work because both exit signatures must match.
    # Keep warp visits distinct from static sites when there is a branch.
    fixed = ("forward", "inverse", "middle")
    if any(op.startswith("bra") for view in (modules, old)
           for k in fixed for op in count(view[k][2])):
        print("Branching standalone role, skipping interval aggregation")
        return

    def interval(view, cooperative):
        ends = sum(len(view[k][2]) for k in ("forward", "inverse"))
        return (STEPS-1)*cooperative + WARPS*(ends+STEPS*len(view["middle"][2]))

    total, baseline = interval(modules, visits), interval(old, prior)
    print("Non-exit PTX warp visits over 1584 steps, change, saving %",
          total, total-baseline, round(100*(baseline-total)/baseline, 6))


def compare(data, **trials):
    """Compare any generated variants of the same control source bundle."""
    epochs = order.words(data[kernel.dispatch.TABLE])
    assert len(epochs) == 142
    control = measure(data)
    report("control", control, control, epochs)
    for name, trial in trials.items():
        assert trial[kernel.dispatch.TABLE] == data[kernel.dispatch.TABLE]
        report(name, measure(trial), control, epochs)


def wide_fused(data):
    result = fused(data)
    result[rounded.LAYOUT] = "#define QUARTET_WIDE_MAD\n"+result[rounded.LAYOUT]
    return result


def wide_compact(data):
    result = compact(data)
    result[rounded.LAYOUT] = "#define QUARTET_WIDE_MAD\n"+result[rounded.LAYOUT]
    return result


def vector_compact(data, threshold=512):
    """Share the same immutable aligned pair of roots in both directions."""
    result = wide_compact(data)
    body = """
template<int Base>
PAIR_INLINE RootTwin read_plane(const RootTwin* address) {
#if defined(__CUDA_ARCH__)
    if constexpr (Base>=THRESHOLD) {
        RootTwin r;
        asm("ld.global.nc.v4.s32 {%0, %1, %2, %3}, [%4];"
            : "=r"(r.a.value), "=r"(r.a.quotient), "=r"(r.b.value), "=r"(r.b.quotient)
            : "l"(address));
        return r;
    }
#endif
    return *address;
}
"""
    marker = "template<int Count>\nstruct LayerRoots"
    header = _replace(result[rounded.LAYOUT], marker, body.replace("THRESHOLD", str(threshold))+"\n"+marker)
    for table in ("table", "w"):
        for index in ("i", "j"):
            access = f"{table}->twins[common+{index}]"
            header = _replace(header, access, f"read_plane<Base>(&{access})")
    result[rounded.LAYOUT] = header
    return result


def study():
    """Run both field cases with expanded and mirror tables."""
    for p in (plan(), second()):
        print("d", p.d)
        raw = sources(p)
        data = variant(raw, "shared_both")
        outer = arithmetic(raw, "skipped")
        epochs = order.words(raw[kernel.dispatch.TABLE])
        assert len(epochs) == 142
        control = measure(data)
        report("shared_both", control, control, epochs)
        # The timed B choice combines K columns with a shared-offset
        # middle. Price that split on this older cooperative schedule too.
        k, prices, active = measure(outer)
        mixed = (dict(k, middle=control[0]["middle"]), prices, active)
        report("K columns + shared_both middle", mixed, control, epochs)
        for transform in (fused, compact, wide_fused, wide_compact, vector_compact):
            candidate = measure(transform(data))
            assert candidate[0]["inverse"] == control[0]["inverse"]
            report(transform.__name__+" vs shared_both", candidate, control, epochs)
            k_trial = measure(transform(outer))
            assert k_trial[0]["inverse"] == k["inverse"]
            combined = (dict(k_trial[0], middle=candidate[0]["middle"]), *k_trial[1:])
            report(transform.__name__+" vs K columns + shared_both middle", combined, mixed, epochs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable PTX checks")
    study()
