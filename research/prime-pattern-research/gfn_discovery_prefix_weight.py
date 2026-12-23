"""Fold the first internal K root into the output weights of the parity carry."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from copy import copy
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_centered_pair import variant
from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_chain import compile_staged, stage
from gfn_discovery_parity_check import field_bounds, nonsquare, output_limit
from gfn_discovery_parity_extremes import role, setup, signatures
from gfn_discovery_parity_kernel import kernel, parameters, plan, rounded, sources
from gfn_discovery_parity_retime import cache, check_words, make_trace, order, shift
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_half_fold_check import K, LIMIT, R
from gfn_pair_connected import COMPILER


def bounds():
    variable, fixed, words = field_bounds()
    # Use the existing guard proof up to the six projected inputs.
    u = max(words[q] for q in variable)
    v = {}
    for q in fixed:
        p = (5*u*(q//2)+LIMIT*q)//R
        transfer = max(q, p+words[q])
        v[q] = (p*(q//2)+transfer+LIMIT*q)//R
    level, carry = 13, 10_800_829
    for group in (variable, fixed):
        first, later = [], []
        for q in group:
            mass = v[q]+2*carry if q in v else sum(v.values())+level+carry
            assert mass*(q//2) < 2**63 and max(v.values())+q//2 < LIMIT
            cap = (mass*(q//2)+LIMIT*q)//R
            assert cap < q and 2*cap < LIMIT
            radius = 2*cap
            first.append(radius)
            # K's last forward stage decodes both arms from wrapping words.
            for depth in range(1, 17):
                error = radius*(q//2)
                if depth % 2:
                    radius = q+max(q-K, 2*(K-q))+(error+R-1)//R
                else:
                    radius += (LIMIT*q+error)//R
                assert radius < LIMIT
                later.append(radius)
            assert 3*q < R and output_limit(q) < q
        print("Fields, first max, later max, remaining signed margin",
              len(group), max(first), max(later), LIMIT-max(first+later))
    return [v[q] for q in fixed]


def weighted_plan(p):
    upper = copy(p)
    upper.fields = []
    for q, base, target, scale in p.fields:
        root = pow(nonsquare(q), (q-1)//4, q)
        assert root*root % q == q-1
        upper.fields.append((q, base, target, scale*root % q))
    return upper


MODES = ("branch", "reverse", "fence")


def payload(p, mode="branch"):
    assert mode in MODES
    data = variant(sources(p), "skipped")
    upper = weighted_plan(p)
    data[kernel.PLAN] += "template<int A>\nDIRECT_STEP constexpr Plan twisted();\n"
    for a in (1, 3):
        data[kernel.PLAN] += _replace(parameters(upper, a), "parameters<", "twisted<")

    carry = data[kernel.CARRY]
    start = carry.index("template<int A>\nDIRECT_STEP uint8_t emit(")
    emit = _replace(carry[start:], "template<int A>", "template<int A, bool Upper=false>")
    emit = _replace(emit, "constexpr Plan plan = parameters<A>();",
                    "constexpr Plan plan = Upper ? twisted<A>() : parameters<A>();")
    if mode == "reverse":
        for left, right in ((0, 5), (5, 11)):
            emit = _replace(emit, f"for (int i={left}; i<{right}; ++i) {{",
                            f"for (int k={left}; k<{right}; ++k) {{\n"
                            f"        const int i = Upper ? {left+right-1}-k : k;")
    data[kernel.CARRY] = carry[:start]+emit
    barrier = """
#if defined(__CUDA_ARCH__)
        // Keep the compiler from merging the two distinct constant rows.
        asm volatile("" ::: "memory");
#endif
""" if mode == "fence" else ""
    data[kernel.RING] = _replace(data[kernel.RING],
        "    next[index] = direct::emit<A>(y,h,current,plane);", """
    // All sixteen rows in this carry block belong to the same half.
    if (first >= rows/2) {
        next[index] = direct::emit<A,true>(y,h,current,plane);
""" + barrier + """    } else {
        next[index] = direct::emit<A>(y,h,current,plane);
    }""")

    header = data[rounded.LAYOUT]
    start = header.index("PAIR_INLINE void column_phase(")
    end = header.index("\n}", start)
    plain = "\n".join(f"                prefix_pair(x.r{i},x.r{i+8});" for i in range(8))
    control = "x = column_run<false,1,1>(x,q,table,1);"
    part = _replace(header[start:end], control, """if constexpr (input_pitch==32) {
"""+plain+"""
            } else """+control)
    header = header[:start]+part+header[end:]
    marker = "template<bool Before, bool Inverse, bool Held>"
    data[rounded.LAYOUT] = _replace(header, marker, """PAIR_INLINE void prefix_pair(S& a, S& b) {
    const S x = a;
    a = S(U(x)+U(b));
    b = S(U(x)-U(b));
}

"""+marker)
    return data


def local(folder, p, limits, mode):
    data = payload(p, mode)
    for name, content in data.items():
        (folder/name).write_text(content)
    (folder/"limits.inc").write_text(", ".join(map(str, limits))+"\n")
    binary = folder/"prefix"
    run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
        check=True, timeout=60)
    run([binary], check=True, timeout=45)


def chain(folder, mode, small):
    stage_chain(folder, payload(plan(), mode), small)
    compile_staged(folder)


def stage_chain(folder, data, small):
    if small:
        epochs = shift.packed(schedules()["small"], inverse_first=True)
        assert len(epochs) == 142
        data[kernel.dispatch.TABLE] = shift.initializer(
            shift.initializer(row) for row in zip(*epochs, strict=True))
        assert order.words(data[kernel.dispatch.TABLE]) == epochs
    stage(folder, data)
    tiled = folder/"tiled.hpp"
    original = """                for (int r=0; r<rows; ++r)
                    assert(std::equal(data+r*width,data+r*width+16,carried.data()+f*length+r*pitch+col));"""
    weighted = """                const int64_t q = job.bank->first[0].value;
                const int64_t root = job.bank->first[1].value;
                for (int r=0; r<rows; ++r) {
                    for (int j=0; j<16; ++j) {
                        const int64_t x = S(carried[f*length+r*pitch+col+j]);
                        const int64_t y = S(data[r*width+j]);
                        if (r<rows/2) assert(x==y);
                        else assert((x*root-y)%q==0 && std::abs(y)<q);
                    }
                }"""
    tiled.write_text(_replace(tiled.read_text(), original, weighted))


def traces(body):
    # Enumerate paths of a single dispatch epoch through the virtual kernel.
    ops = []
    labels = {}
    for line in body.splitlines():
        line = line.partition("//")[0].strip()
        if line.startswith("$") and line.endswith(":"):
            labels[line[:-1]] = len(ops)
        elif re.match(r"^(?:@!?%p\d+\s+)?[a-z]", line):
            ops.append(line)
    initial = next(i for i, op in enumerate(ops) if op.startswith("bra.uni"))
    loop = labels[ops[initial].split()[-1][:-1]]
    assert ops[loop+3].startswith("bar.sync") and ops[-1] == "ret;"
    assert all("bra" not in op and "ret" not in op for op in ops[:initial])
    todo = [(loop, [])]
    paths = []
    while todo:
        pc, route = todo.pop()
        while pc != loop or not route:
            assert len(route) < len(ops)
            route.append(pc)
            ins = ops[pc]
            if "bra" in ins.split() or "bra.uni" in ins.split():
                dest = labels[ins.split()[-1][:-1]]
                if ins.startswith("@"):
                    todo.append((dest, route.copy()))
                else:
                    pc = dest
                    continue
            if ins.startswith("ret"):
                break
            pc += 1
        else:
            # Epoch zero omits a single grid stub. The final return offsets it.
            if loop+3 in route:
                assert len(set(route)) == len(route)
                assert ops[route[-1]].startswith("@")
                assert labels[ops[route[-1]].split()[-1][:-1]] == len(ops)-1
                paths.append(route)
    return ops, initial+1, paths


def global_loads(path):
    sizes = Counter()
    for line in path:
        match = re.search(r"ld\.global(?:\.v(\d+))?\.[bus](\d+)", line)
        if match:
            sizes[int(match[1] or 1)*int(match[2])//8] += 1
    assert sum(sizes.values()) == sum("ld.global" in line for line in path)
    return sizes


def carry_visits(code, routes, count):
    """Count distinct sites for one warp, including both parities."""
    groups = defaultdict(list)
    for path in routes:
        ins = [code[i] for i in path]
        if not any(line.startswith("barrier.sync 2") for line in ins):
            groups["regular"].append(path)
        elif sum(line.startswith("shfl.sync.idx") for line in ins) == 1:
            groups["skip"].append(path)
        else:
            groups["first"].append(path)
    for role_name in ("regular", "skip"):
        pair = groups[role_name]
        assert sorted(sum("ld.global.b8" in code[i] for i in path) for path in pair) == [0, 2]
    # The initializer is mixed too. In block 8 one odd lane also negates
    # six transfers and the edge. Other blocks branch past these seven sites.
    first = set().union(*groups["first"])
    barrier, = [i for i in first if code[i].startswith("barrier.sync 2")]
    negate = set(range(barrier-10, barrier-3))
    assert all(code[i].startswith("neg.s32") for i in negate)
    assert all(code[i].startswith("st.shared") for i in range(barrier-3, barrier))
    active = [path for path in groups["first"] if negate.isdisjoint(path)]
    assert first - set().union(*active) == negate
    regular = set().union(*groups["regular"])
    skip = set().union(*groups["skip"])
    assert skip > regular and first > skip
    loads = [global_loads([code[i] for i in path]) for path in (regular, skip, first)]
    assert loads[0] == loads[1] and loads[2] == loads[0]+loads[0]
    return tuple(count(path) for path in (regular, skip, first-negate, first)), loads[0]


def paths(body, ops, *, free_conversions=False):
    code, entry, trace = traces(body)
    assert len(code) == ops.total()

    def count(path):
        if free_conversions:
            return sum(not code[i].startswith("cvt.") for i in path)
        return len(path)

    columns, idle, carries = {}, [], defaultdict(list)
    for path in trace:
        row = [code[i] for i in path]
        names = [line.split()[0] for line in row]
        if "bar.warp.sync" in names:
            # Within one half every warp follows the same emission suffix.
            tail = tuple(path[names.index("bar.warp.sync"):])
            carries[tail].append(path)
        elif "st.global.b32" in names:
            assert names.count("st.global.b32") == 16 and names.count("shfl.sync.bfly.b32") == 8
            forward = names.index("shfl.sync.bfly.b32") < names.index("barrier.sync")
            assert forward not in columns
            columns[forward] = path
        else:
            idle.append(count(path))
    assert len(idle) == 2 and len(carries) in (1, 2)
    if len(carries) == 2:
        # The compiler jumps to the ordinary output row for first < 256.
        tests = [s for s in code if re.match(r"setp.lt.s32\s+%p\d+, %r\d+, 256;", s)]
        test, = tests
        guard = "@"+test.split()[1].rstrip(",")
        pc, = [i for i, op in enumerate(code) if op.split()[0] == guard]
        arms = {int(pc+1 in tail): routes for tail, routes in carries.items()}
        assert len(arms) == 2 and all(pc in tail for tail in carries)
    else:
        arms = dict.fromkeys((0, 1), next(iter(carries.values())))
    lower, memory = carry_visits(code, arms[0], count)
    upper, second_memory = carry_visits(code, arms[1], count)
    assert memory == second_memory
    fwd, inv = columns[True], columns[False]
    loads = [global_loads([code[i] for i in path]) for path in (fwd, inv)]
    return dict(entry=count(range(entry)), idle=sorted(idle), fwd=count(fwd), inv=count(inv),
                loads=(*loads, memory), carry=(lower, upper), static=ops.total())


def compile_paths(folder, data):
    setup(folder, data)
    other = {}
    pipelines = {}
    for name, body, ops in kernel_bodies(folder, "#include <square.cu>\n"):
        key = role(name)
        if key.startswith("pipeline"):
            assert body.count("barrier.sync 1, 512;") == 2
            assert body.count("barrier.sync 2, 512;") == 1
            assert ops["bar.warp.sync"] == ops["bar.sync"] == 1
            pipelines[key] = (paths(body, ops), paths(body, ops, free_conversions=True))
        else:
            other[key] = signatures(body, ops)
    assert len(other) == 5 and len(pipelines) == 2
    assert pipelines["pipeline1"][0] == pipelines["pipeline3"][0]
    return other, pipelines["pipeline1"][0], {k: v[1] for k, v in pipelines.items()}


def schedules():
    base = shift.seam.move(shift.seam.work.make_plan(10, True)[0])
    widths = [len(inv)+len(fwd) for inv, carry, fwd in base if inv or carry or fwd]
    assert len(widths) == 142
    candidates = []
    for cap in range(89, 97):
        trace = shift.assign(shift.counts(widths, cap, True, inverse_first=True))
        epochs = shift.packed(trace, inverse_first=True)
        live, peaks = check_words(trace, epochs)
        assert live <= cap
        area = sum(len(inv)*(len(trace)-t)-len(fwd)*(len(trace)-t-1)
                   for t, (inv, _, fwd) in enumerate(trace))
        candidates.append((peaks, area, cap, trace))
    tight = candidates[0][-1]
    peaks, area, cap, small = min(candidates[1:])
    print("Chosen intermediate cap, peaks, area", cap, peaks, area)
    plans = {"original": base, "permuted": base, "tight": tight,
             "small": small,
             "local": shift.plan(108), "cap108": make_trace(108), "cap128": make_trace(128)}
    return plans


def traffic(plans):
    control = cache(plans["original"])
    print("Original data and draw sectors", control)
    for name in ("small", "local", "cap108", "cap128"):
        counts = cache(plans[name])
        print(name, "extra sectors", [a-b for a, b in zip(counts, control, strict=True)])


def dispatches(plans):
    tables = {}
    for name, trace in plans.items():
        epochs = shift.packed(trace, inverse_first=name != "original")
        if name == "original":
            assert epochs == order.words(kernel.table())
        print(name)
        live, peaks = check_words(trace, epochs)
        if name == "tight":
            assert live <= 89
        if name == "original":
            assert peaks == 140
        tables[name] = epochs
    return tables


def work(epochs, weights):
    """Sum warp visits and the busiest block each epoch, in warp units."""
    idle_carry, idle_column = weights["idle"]
    columns = (idle_column, weights["fwd"], weights["inv"])
    total = 40*32*weights["entry"]
    peak = 32*weights["entry"]
    for row in epochs:
        visits = []
        for block, word in enumerate(row):
            tile = word >> 24
            upper = 16*idle_carry
            if tile != 255:
                regular, skip, first, wrap = weights["carry"][int(block >= 24)]
                upper = 16*regular if tile else 15*skip+(wrap if block == 8 else first)
            visits.append(16*columns[word & 3]+upper)
        total += sum(visits)
        peak += max(visits)

    # Independent sum from the job counts, including the one wrap warp.
    fixed = 1280*weights["entry"]+45056*sum(columns[1:])
    fixed += (len(epochs)*640-90112)*idle_column+(len(epochs)*640-65536)*idle_carry
    for i, (regular, skip, first, wrap) in enumerate(weights["carry"]):
        fixed += 16*(127*16*regular+15*skip+first)
        if i == 0:
            fixed += wrap-first
    assert total == fixed
    return total, peak


def compare(folder, p, tables):
    original, old, reduced = compile_paths(folder, variant(sources(p), "skipped"))
    print(p.d, "K", old)
    reference = {name: work(epochs, old) for name, epochs in tables.items()}
    print("K sum and peak", reference)
    for mode in MODES:
        changed, new, light = compile_paths(folder, payload(p, mode))
        assert changed == original and old["idle"] == new["idle"]
        assert old["entry"] == new["entry"] and old["loads"][1:] == new["loads"][1:]
        print(p.d, mode, new)
        for name, epochs in tables.items():
            total, peak = work(epochs, new)
            before, maximum = reference[name]
            baseline = reference["original"][1]
            print(name, "sum/peak saved, %, peak % vs original", before-total, maximum-peak,
                  round(100*(before-total)/before, 6), round(100*(maximum-peak)/maximum, 6),
                  round(100*(baseline-peak)/baseline, 6))
        if mode == "fence":
            for key, prices in reduced.items():
                for name in ("original", "permuted", "small", "local"):
                    before, maximum = work(tables[name], prices)
                    total, peak = work(tables[name], light[key])
                    print("Free conversions", key, name, "sum and peak savings %",
                          round(100*(before-total)/before, 6), round(100*(maximum-peak)/maximum, 6))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("local", "chain", "small-chain", "ptx", "traffic"))
    parser.add_argument("--mode", choices=MODES, default="fence")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        if args.action in ("chain", "small-chain"):
            chain(folder, args.mode, args.action == "small-chain")
        elif args.action == "local":
            limits = bounds()
            for p in (plan(), second()):
                local(folder, p, limits, args.mode)
        elif args.action == "traffic":
            traffic(schedules())
        else:
            tables = dispatches(schedules())
            for p in (plan(), second()):
                compare(folder, p, tables)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the prefix checks")
    main()
