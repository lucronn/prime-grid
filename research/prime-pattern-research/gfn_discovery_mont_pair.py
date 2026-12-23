"""Audit a two-level paired Montgomery reduction on the full parity transform."""

from argparse import ArgumentParser
from collections import Counter
from copy import copy
from itertools import combinations, product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_direct_short import nonsquare
from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_check import N, field_bounds, output_limit
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_parity_kernel import ROOT, plan, rounded, sources
from gfn_discovery_signed_branch import variant
from gfn_five_sources import _replace
from gfn_half_fold_check import K, LIMIT, R

CORRECTED = (1, 3, 6, 9, 11, 13, 15)
PAIRED = (3, 6)


def layers(corrected, paired):
    assert set(paired) <= set(corrected)
    return "".join("M" if d in paired else "D" if d in corrected else "S" for d in range(17))


def root_rows(q):
    """Absolute root and quotient residual after physical input permutations."""
    powers = np.ones(1 << 17, dtype=np.int64)
    seed = nonsquare(q)
    for d in range(17):
        n = 1 << d
        step = pow(seed, (q-1)//(4*n), q)
        row = powers[n:2*n]
        row[:] = powers[:n]*step % q
        oriented = np.where(np.arange(n) & 2, row[::-1], row)
        w = np.minimum(oriented, q-oriented)
        yield w, np.abs(R*w-q*((R*w+q//2)//q))


def trace(q, rows, pattern):
    pad = max(q-K, 2*(K-q))
    bound = q
    peak = 0
    for d, (kind, (w, error)) in enumerate(zip(pattern, rows, strict=True)):
        if d:
            bound = np.repeat(bound, 2)
        if kind == "M":
            bound = (q*LIMIT+bound*(w+1))//R
        elif kind == "D":
            bound = q+pad+(bound*error+R-1)//R
        else:
            assert kind == "S"
            bound = bound+(q*LIMIT+bound*error)//R
        high = int(bound.max())
        if high >= LIMIT:
            return False, high, d, int((bound >= LIMIT).sum())
        if high > peak:
            peak, depth = high, d
    assert 3*q < R
    return True, peak, depth, int(bound.max())


def masks(corrected, paired):
    # At the largest q the initial and D budgets allow at most one S.
    # M allows at most two. Generate all feasible gap lengths including
    # the final suffix, even for deeper M steps requiring shared tables.
    for indices in combinations(range(corrected), paired):
        kinds = ["M" if j in indices else "D" for j in range(corrected)]
        limits = [1]+[2 if kind == "M" else 1 for kind in kinds]
        if sum(limits)+corrected < 17:
            continue
        for gaps in product(*(range(n+1) for n in limits)):
            if sum(gaps)+corrected == 17:
                yield "S"*gaps[0]+"".join(k+"S"*n for k, n in zip(kinds, gaps[1:], strict=True))


def search():
    variable, fixed, _ = field_bounds()
    assert len(PRIMES) == 64 and set(variable+fixed) == set(PRIMES)
    qmax = max(PRIMES)
    assert 4*(qmax//2) >= LIMIT
    rows = list(root_rows(qmax))
    # Five corrections allow at most 16 layers, even if all are M.
    assert 1+3*5 < 17
    shallow = [pattern for m in (4, 5, 6) for pattern in masks(6, m)]
    assert not list(masks(6, 3))
    assert not list(masks(7, 1))
    candidates = list(masks(7, 2))
    hybrid = layers(CORRECTED, PAIRED)
    full = layers(CORRECTED, CORRECTED)
    assert len(candidates) == 21 and hybrid in candidates
    control = (1, 3, 6, 9, 11, 14)
    missed = trace(qmax, rows, layers(control, control))
    assert missed == (False, 2_186_021_731, 16, 86)
    print("Proposed six-M control", missed)
    survivors = shallow+candidates+[full]
    print("Candidates by non-skip and M counts", Counter((17-p.count("S"), p.count("M")) for p in survivors))
    worst = {pattern: (0,) for pattern in survivors}
    last = Counter()
    for q in PRIMES:
        rows = list(root_rows(q))
        for pattern in survivors.copy():
            ok, peak, depth, end = trace(q, rows, pattern)
            if not ok:
                survivors.remove(pattern)
                continue
            worst[pattern] = max(worst[pattern], (peak, q, depth))
            last[pattern] = max(last[pattern], end)
    assert full in survivors and hybrid in survivors
    assert [p for p in survivors if p in shallow] == ["SMSSMSSMSMSSMSMSS"]
    assert sum(p in candidates for p in survivors) == 3
    print("Passes by non-skip and M counts", Counter((17-p.count("S"), p.count("M")) for p in survivors))
    for pattern in survivors:
        print(pattern, "peak, q, depth, max end", *worst[pattern], last[pattern])


def offset_control():
    q = 1_092_616_193
    vector = [-1073741825, 0, -1092612410, -1092614981, 1073744556, 0, 1092612410, 1092614981]
    other = [-1073744654]+vector[1:]
    roots = []
    for d in range(4):
        w = pow(nonsquare(q), (q-1)//(4 << d), q)
        w = w-q if w > q//2 else w
        roots.append((w, (R*w+q//2)//q))

    def arm(values):
        assert max(map(abs, values)) < q
        for d, (w, t) in enumerate(roots[:3]):
            out = []
            for a, b in zip(values[::2], values[1::2], strict=True):
                if d == 1:
                    s = a-q*(a//K)+b*w-q*(b*t//R)-q
                else:
                    s = a+b*w-q*((b*t+LIMIT)//R)
                assert abs(s) < LIMIT
                out.append(s)
            values = out
        return values[0]

    x, y = arm(vector), arm(other)
    assert (x, y) == (1966157501, 1966154672)
    for source, expected in ((vector, x), (other, y)):
        assert arm([-u for u in source]) == -expected
    w, t = roots[-1]
    m, residue = divmod(y*t, R)
    high = x+y*w-q*(m+1)
    assert high > LIMIT and residue
    print("One-offset obstruction, quotient, residual, signed miss", m, residue, high)


def words():
    counts = Counter()
    for q in PRIMES:
        assert q*(q-2) % R == R-1
        inverse = pow(q, -1, R)
        h = q//2
        edges = [-LIMIT+1, -q, -h, -1, 0, 1, h, q, LIMIT-1]
        for w in (-h, -17, -1, 1, 2301, h):
            for x, y in product(edges, edges+[-LIMIT]):
                a = (q-2)*x % R
                b = (q-2)*w % R
                wide = y*w+LIMIT
                for sign in (1, -1):
                    p = (b*y+sign*a+LIMIT) % R-LIMIT
                    exact = y*w+sign*x
                    assert p == (-inverse*exact+LIMIT) % R-LIMIT
                    top = q*p+wide
                    assert -2**63 <= top < 2**63
                    result = top//R
                    assert R*result == exact+q*p
                    assert abs(result) <= (q*LIMIT+abs(y*w)+abs(x))//R < LIMIT
                    counts["signed"] += 1
                    counts["ties"] += p == -LIMIT
                    counts["omitted bias errors"] += (top-LIMIT)//R != result
        # x = -L breaks the positive output. The proof must exclude it.
        assert (q*(-LIMIT)+LIMIT)//R != (-LIMIT-q*LIMIT)//R
        counts["excluded endpoints"] += 1
    assert counts["ties"] and counts["omitted bias errors"]
    print("Scalar checks", dict(counts))


def scaled(p):
    new = copy(p)
    new.fields = []
    for q, denominator, target, scale in p.fields:
        sigma = scale*pow(R, len(PAIRED), q) % q
        gain = target*pow(denominator, -1, q) % q
        restored = sigma*pow(R, -len(PAIRED), q) % q
        assert restored == scale and ((N//8)*restored**2-gain*R) % q == 0
        assert ((N//8)*sigma**2-gain*R) % q != 0
        new.fields.append((q, denominator, target, sigma))
    return new


MONT = """
PAIR_INLINE void mont_pair(S& a, S& b, Root root, S q, bool reverse) {
    using oriented::I;
    const S x = reverse ? b : a;
    const S y = reverse ? a : b;
    const U plain = U(x)*(U(q)-2u);
    // Both signs use the same wide addend. The low half absorbs +/-x.
    const S positive = S(U(root.quotient)*U(y)+plain);
    const S negative = S(U(positive)-plain-plain);
    const I wide = I(y)*root.value+(I(1)<<31);
    const S sum = S((I(q)*positive+wide)>>32);
    const S difference = S((I(q)*negative+wide)>>32);
    a = reverse ? difference : sum;
    b = reverse ? sum : difference;
}

"""


def payload(p):
    assert layers(CORRECTED, PAIRED) == "SDSMSSMSSDSDSDSDS"
    data = variant(sources(scaled(p)), "shift")
    header = data[rounded.LAYOUT]
    # Forward-private twins at global depths 3 and 6. The inverse twins
    # have already been copied from the unmodified temporary root array.
    anchor = "            twin[6*b] = {f[8*b], f[12*b]};"
    header = _replace(header, anchor, anchor+"""
            if (b==2 || b==32) {
                RootTwin& pair = twin[b==2 ? 2*b : 0];
                pair.a.quotient = S(U(pair.a.value)*(q-2u));
                pair.b.quotient = S(U(pair.b.value)*(q-2u));
            }""")
    marker = "PAIR_INLINE void split("
    header = _replace(header, marker, MONT+marker)
    header = _replace(header, "constexpr bool skip_forward = Base==1 || (Depth&1);", """
    constexpr bool paired = (Base==2 && Depth==2) || (Base==32 && Depth==1);
    constexpr bool skip_forward = Base==1 || Base==32 || (Depth&1);""")
    marker = "    else split(a,b,w,q,nq,!direct && reverse,skip_forward);"
    data[rounded.LAYOUT] = _replace(header, marker, """    else if constexpr (paired) mont_pair(a,b,w,q,!direct && reverse);
"""+marker)
    return data


def stage_transform(folder):
    data = payload(plan())
    assert data[rounded.LAYOUT] == payload(second())[rounded.LAYOUT]
    for name in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(data[name])


def edges(folder):
    from gfn_pair_connected import COMPILER

    stage_transform(folder)
    binary = folder/"edges"
    run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
        check=True, timeout=60)
    run([binary], input=" ".join(map(str, PRIMES)), text=True, check=True, timeout=60)


def physical(folder):
    from gfn_discovery_parity_transform import host_source
    from gfn_pair_connected import COMPILER

    records = []
    for p in (plan(), second()):
        for q, denominator, target, sigma in scaled(p).fields:
            gain = target*pow(denominator, -1, q) % q
            records.append((q, sigma, gain, output_limit(q)))
    stage_transform(folder)
    body = host_source(records)
    # Without the new input scale the expected gain loses R^4.
    body = _replace(body, "int bad_scale = 0;", """
        const W old = dither_ntt::detail::power(U((W(1)<<32)%q),q-5,q);
        int bad_scale = 0;""")
    body = _replace(body, "4*expected%q", "old*expected%q")
    source = folder/"physical.cpp"
    source.write_text(body)
    binary = folder/"physical"
    run([*COMPILER, "-I", folder, "-I", ROOT, source, "-o", binary], check=True, timeout=90)
    run([binary], check=True, timeout=180)
    print("Checked coefficients", N*len(records))


def entry_constants(constants, original, new):
    """Update only input scales, preserving the independent inverse oracle."""
    from gfn_dither_device import initializer

    assert original.d == new.d == 484
    amp = original.radix//22+1

    def inputs(p):
        return initializer(initializer([2*amp*s % q, amp*s % q]) for q, _, _, s in p.fields)

    old_scales = initializer(row[-1] for row in original.fields)
    new_scales = initializer(row[-1] for row in new.fields)
    constants = _replace(constants, old_scales, new_scales)
    return _replace(constants, inputs(original), inputs(new))


def chain(folder, data=None):
    from gfn_discovery_parity_chain import compile_staged, stage
    from gfn_discovery_parity_schedule import schedule
    from gfn_dither_device import initializer

    original = plan()
    new = scaled(original)
    stage(folder, payload(original) if data is None else data)
    (folder/"parity_schedule.h").write_text(schedule(new))
    header = folder/"parity_constants.hpp"
    header.write_text(entry_constants(header.read_text(), original, new))
    old_scales = initializer(row[-1] for row in original.fields)
    new_scales = initializer(row[-1] for row in new.fields)
    restart = ROOT/"gfn_discovery_parity_restart.h"
    body = restart.read_text()
    left = body.index("{", body.index("constexpr I scales[]"))
    right = body.index(";", left)
    assert "".join(body[left:right].split()) == old_scales.replace(" ", "")
    (folder/restart.name).write_text(body[:left]+new_scales+body[right:])
    source = folder/"gfn_discovery_parity_chain.cpp"
    source.write_text((ROOT/source.name).read_text())
    compile_staged(folder, source=source)


FUNNEL = """
__device__ inline unsigned __funnelshift_l(unsigned lo, unsigned hi, unsigned shift) {
    unsigned out;
    asm("shf.l.wrap.b32 %0, %1, %2, %3;" : "=r"(out) : "r"(lo), "r"(hi), "r"(shift));
    return out;
}
"""


def virtual(folder, data):
    from gfn_discovery_parity_extremes import role, setup, signatures
    from gfn_discovery_prefix_weight import paths
    from gfn_dither_columns_ptx import kernel_bodies

    setup(folder, data)
    with (folder/"cuda_runtime.h").open("a") as stream:
        stream.write(FUNNEL)
    modules = {}
    pipelines = {}
    for name, body, ops in kernel_bodies(folder, "#include <square.cu>\n"):
        key = role(name)
        modules[key] = signatures(body, ops)
        if key.startswith("pipeline"):
            pipelines[key] = paths(body, ops)
    assert len(modules) == 7 and pipelines["pipeline1"] == pipelines["pipeline3"]
    return modules, pipelines["pipeline1"]


def compare(folder):
    from gfn_discovery_parity_retime import order
    from gfn_discovery_parity_kernel import kernel
    from gfn_discovery_prefix_weight import work

    epochs = order.words(kernel.table())
    assert len(epochs) == 142
    for p in (plan(), second()):
        base = sources(p)
        control, old = virtual(folder, variant(base, "skipped"))
        shift = virtual(folder, variant(base, "shift"))
        paired = virtual(folder, payload(p))
        assert shift[0]["middle"] == paired[0]["middle"]
        for label, (modules, cur) in (("K", (control, old)), ("shift", shift), ("two-M", paired)):
            assert control.keys() == modules.keys()
            for key, (flow, memory, code) in modules.items():
                assert flow == control[key][0], key
                change = Counter(dict(memory))
                change.subtract(dict(control[key][1]))
                if any(change.values()):
                    print("Memory difference", key, {k: v for k, v in change.items() if v})
            assert modules["inverse"] == control["inverse"]
            assert old["loads"] == cur["loads"]
            print("Carry", cur["carry"], "entry, inverse, idle", cur["entry"], cur["inv"], cur["idle"])
            visits, peak = work(epochs, cur)
            print("d, mode, PTX per forward, middle, cooperative total and peak",
                  p.d, label, cur["fwd"], len(modules["middle"][2]), visits, peak)
            print("Standalone forward and exits", *(len(modules[k][2]) for k in ("forward", "exit1", "exit3")))
            if label != "K":
                diff = Counter(modules["pipeline1"][2])
                diff.subtract(control["pipeline1"][2])
                print("Pipeline 1 op changes", {k: v for k, v in sorted(diff.items()) if v})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    parser = ArgumentParser()
    actions = {"edges": edges, "physical": physical, "chain": chain, "ptx": compare}
    parser.add_argument("mode", choices=("bounds", *actions))
    args = parser.parse_args()
    if args.mode == "bounds":
        words()
        offset_control()
        search()
    else:
        with TemporaryDirectory() as tmp:
            actions[args.mode](Path(tmp))
