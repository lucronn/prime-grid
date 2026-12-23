"""Offline warp counts of the exchange and matched 15-bit carry, with uniform output."""

from ast import literal_eval
from collections import Counter
from fractions import Fraction
from functools import cache
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import gfn_discovery_even_one as one
import gfn_discovery_parity_kernel as parity
from gfn_discovery_carry_pivot import search
from gfn_discovery_five_exchange import Exchange, N, R, first, second
from gfn_discovery_float_carry_work import branch, parse, pressure, probe_source
from gfn_discovery_pivot_native import constants_check, implementation
from gfn_dither_device import initializer, row


CARRY = Path(__file__).with_name("gfn_discovery_five_exchange_carry.cuh")
WARP_COUNT = N//32
STRAIGHT = """
    W total = 0;
    #pragma unroll
    for (int i=0; i<Count; ++i) total += W(I(words[i])*row.weight[i]);
    return total;
"""
DOT = """
template<int Count, bool Pair>
DIRECT_STEP W dot(const S* words, const Row& row, W common) {
    if constexpr (Pair) return paired<Count>(words,row,common);
"""+STRAIGHT+"}\n"


def parameters(plan, a):
    whole, frac, psi = plan.projection(a)
    outputs = [row(plan.output_weights(a, j, 0), 6 if j < 5 else 2) for j in range(11)]
    fields = [initializer(plan.fields), "{}", "{}", "true", "{}",
              initializer(plan.pivot_row), initializer(row(w, 4) for w in plan.matrix),
              row(plan.kappa, 6), row(psi, 4), plan.d, whole, frac, initializer(outputs)]
    return f"""template<>
DIRECT_STEP constexpr Plan parameters<{a}>() {{
    return {initializer(fields)};
}}
"""


def exchange_source(plan, pair_first, pair_exit, wide=False):
    """Reuse the Plan, First and Projection storage and Montgomery primitive."""
    base = one.carry(15)
    prefix = base[:base.index("template<int A>\nDIRECT_STEP First recover")]
    narrow = not wide and plan.low_bound < R//2
    flags = f"""
constexpr bool narrow = {str(narrow).lower()};
using Sum = {"U" if narrow else "I"};
constexpr bool pair_first = {str(pair_first).lower()};
constexpr bool pair_exit = {str(pair_exit).lower()};
"""
    header = prefix+DOT+flags+CARRY.read_text()
    return header, "".join(parameters(plan, a) for a in (1, 3))


def cases(p, trial):
    """All four pair choices, plus the rescaled equal-coefficient comparator."""
    count, k, _, _ = search(p)
    assert count == 4
    constants_check(p, k)
    for label in ("paired", "plain", "scaled", "pairs", "pre", "low"):
        if label == "paired":
            old = one.one_plan(p, 15)
            header = one.carry(15)
            params = "".join(one.parameters(old, a) for a in (1, 3))
        else:
            _, header, params = implementation(p, k, "short_"+label)
        for paired in (False, True):
            current = header
            if not paired:
                # Change the final projection and output dots. Keep the first
                # conversion separately selectable, exactly as on the trial.
                start = current.index("template<int A>\nDIRECT_STEP Projection project")
                end, dots = re.subn(r"paired<(\d)>", r"dot<\1,false>", current[start:])
                assert dots == 3
                current = current[:start]+DOT+end
            yield "control", label+("-pair" if paired else "-dot"), current, params
    for f in (False, True):
        for e in (False, True):
            name = ("paired" if f else "plain")+("-pair" if e else "-dot")
            yield "exchange", name, *exchange_source(trial, f, e)
    yield "fallback", "plain-dot", *exchange_source(trial, False, False, wide=True)


def histogram(code):
    return Counter(x.split()[1 if x.startswith("@") else 0] for x in code)


def wide_count(counts):
    return sum(n for op, n in counts.items() if op.startswith(
        ("mul.wide.", "mad.wide.", "mul.lo.s64", "mad.lo.s64", "mul.lo.u64", "mad.lo.u64")))


def mad64(counts):
    return counts["mad.lo.s64"]+counts["mad.lo.u64"]


def expand(counts, scale):
    return Counter({name: v*scale for name, v in counts.items()})


def costs(body, ops):
    """Count paths for all 512 warps. Include the one negated seed."""
    code, labels = parse(body, ops)
    jumps = [(i, labels[branch(line)]) for i, line in enumerate(code) if branch(line) is not None]
    if len(jumps) == 5:
        loop, overhead, live, sample = one.one_prices(body, ops)
        (first, publish), _, (sign, negated), _, (_, start) = jumps
        common = histogram(code[:first+1]+code[publish:start])
        seed = histogram(code[first+1:sign+1]+code[negated:publish])
        bypass = Counter()
        assert overhead == 512*common.total()+32*seed.total()+7
    else:
        # Clang may branch *to* the seed code and insert a separate
        # one-instruction jump over it for the other 480 warps.
        (test, active), (skip, idle), (odd, publish), (sign, negated), (join, end), \
            (last, finish), (back, start) = jumps
        assert any(s.startswith("setp.lt.u32") and s.endswith(", 32") for s in code[:test])
        assert skip == test+1 and active == skip+1 and join+1 == idle
        assert active < odd < sign < negated < join and publish == end == idle+1
        assert all(code[j].startswith("@") for j in (test, odd, sign, last))
        assert all(code[j].startswith("bra.uni") for j in (skip, join, back))
        assert code[publish+1].startswith("barrier.sync 2, 512")
        assert last+1 == back and back+1 == finish and code[finish:] == ["ret"]
        assert any(s.startswith("setp.eq.b32") and s.endswith(", 128") for s in code[start:last])
        common = histogram(code[:skip]+code[publish:start])
        seed = histogram(code[active:sign+1]+code[negated:idle])
        bypass = histogram([code[skip], code[idle]])
        overhead = 512*common.total()+32*seed.total()+480*bypass.total()+7
        sample = histogram(code[start:finish])
        loop = sample.total()
        live = pressure(code, labels)
    assert negated == sign+8 and all(s.startswith("neg.s32") for s in code[sign+1:negated])
    assert sample["ld.global.b8"] == 2 and sample["st.global.b8"] == 1
    assert sample["bar.warp.sync"] == sample["shfl.sync.idx.b32"] == 1
    for part in ("v2", "v4"):
        assert sample[f"ld.shared.{part}.b32"] == sample[f"st.shared.{part}.b32"] == 1
    assert sample["ld.global.b32"]+sample["ld.global.s32"] == sample["st.global.b32"] == 11
    setup = expand(common, 512)+expand(seed, 32)+expand(bypass, 480)
    setup["neg.s32"] += 7
    assert setup.total() == overhead
    # Every warp falls out of the loop once, replacing its back edge with ret.
    counts = expand(sample, WARP_COUNT)+setup
    counts["bra.uni"] -= 512
    counts["ret"] += 512
    assert counts["bra.uni"] >= 0 and counts.total() == loop*WARP_COUNT+overhead
    first_block = expand(common, 16)+seed+expand(bypass, 15)
    assert expand(first_block, 32)+Counter({"neg.s32": 7}) == setup
    return counts, (loop, wide_count(sample), mad64(sample), live, overhead, wide_count(setup)), (
        sample, first_block)


def native_high(runtime):
    """Expose the signed and unsigned high products directly in virtual assembly."""
    for kind, word, sign in (("int", "int64_t", "s"), ("unsigned", "uint64_t", "u")):
        old = f"return (({word})x*y)>>32;"
        assert runtime.count(old) == 1
        runtime = runtime.replace(old, f"""{kind} result;
    asm("mul.hi.{sign}32 %0, %1, %2;" : "=r"(result) : "r"(x), "r"(y));
    return result;""")
    return runtime


def probes(folder, original, trial, runtime_header=parity.kernel.RUNTIME):
    kernel = parity.kernel
    (folder/"cuda_runtime.h").write_text(runtime_header+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE)
    (folder/"cooperative_groups.h").write_text(kernel.STUB)
    source = probe_source(folder, original.d, False)
    prices = {}
    blocks = {}
    for family, name, header, params in cases(original, trial):
        (folder/kernel.CARRY).write_text(header)
        (folder/kernel.PLAN).write_text(params)
        records = {}
        for symbol, body, ops in parity.kernel_bodies(folder, source):
            a = int(symbol.split("ILi")[1][0])
            records[a] = costs(body, ops)
        assert set(records) == {1, 3}
        print(original.d, family, name, *(records[a][1] for a in (1, 3)))
        prices[family, name] = {a: records[a][0] for a in (1, 3)}
        blocks[family, name] = {a: records[a][2] for a in (1, 3)}
    return prices, blocks


def price(counts, w, penalty):
    return counts.total()+(w-1)*wide_count(counts)+penalty*mad64(counts)


@cache
def epochs():
    data = parity.kernel.table().replace("{", "[").replace("}", "]")
    schedule = literal_eval(data)
    assert len(schedule) == 40 and all(len(row) == 142 for row in schedule)
    for block, row in enumerate(schedule):
        active = [word >> 24 for word in row if word >> 24 != 255]
        assert active == (list(range(128)) if block >= 8 else [])
    return list(zip(*schedule, strict=True))


def pipeline(paths, carry, w, penalty, expected):
    """Weight each existing block assignment, including its single seed warp.

    Also bound the peak after arbitrary permutations of the column half-jobs
    within each epoch. The most expensive column goes to the lightest carry.
    """
    columns = [(0, 16*price(fwd, w, penalty), 16*price(inv, w, penalty))
               for fwd, middle, inv in paths]
    middle = sum(n*price(path[1], w, penalty) for n, path in zip((5, 6), paths, strict=True))
    middle *= WARP_COUNT//16
    loop, startup = carry
    regular = 16*price(loop, w, penalty)
    seed = price(startup, w, penalty)
    total, peak, balanced = 0, 0, 0
    for jobs in epochs():
        lower, upper = [], []
        for block, word in enumerate(jobs):
            group = int(((word >> 4) & 15) >= 5)
            lower.append(columns[group][word & 3])
            tile = word >> 24
            value = regular if tile != 255 else 0
            if tile == 0:
                value += seed + 7*int(block == 8)
            upper.append(value)
        total += sum(lower)+sum(upper)
        peak += max(x+y for x, y in zip(lower, upper, strict=True))
        balanced += max(x+y for x, y in zip(sorted(lower), sorted(upper, reverse=True), strict=True))
    assert (total+middle) == expected*WARP_COUNT and balanced <= peak
    # Normalize the maximum to 40 blocks, and give middle perfect balancing.
    return tuple(Fraction(40*value+middle, WARP_COUNT) for value in (peak, balanced))


def gains(prices, phases, blocks, paths):
    """Match schedules for each price and quote the carry and three transform phases."""
    for w in (1, 2):
        for penalty in (0, 1):
            cost = {key: Fraction(price(counts, w, penalty), 16) for key, counts in phases.items()}
            fees = {key: value-cost["control"] for key, value in cost.items()}
            print("w, extra per mad.lo.s64, transforms, delta", w, penalty,
                  float(cost["control"]), {k: float(v) for k, v in fees.items() if k != "control"})
            for a in (1, 3):
                carry = {key: Fraction(price(arms[a], w, penalty), WARP_COUNT)
                         for key, arms in prices.items()}
                def best(group):
                    return min((v, name) for (family, name), v in carry.items() if family == group)
                old, control = best("control")
                new, trial = best("exchange")
                fallback, _ = best("fallback")
                saved = old-new-fees["uniform"]
                reference = pipeline(paths["control"], blocks["control", control][a],
                                     w, penalty, old+cost["control"])
                exchanged = pipeline(paths["uniform"], blocks["exchange", trial][a],
                                      w, penalty, new+cost["uniform"])
                peak, balanced = [float(u-v) for u, v in zip(reference, exchanged, strict=True)]
                print(f"a={a} {control} vs {trial}, carry {float(old):.6f} -> {float(new):.6f},"
                      f" net {float(saved):+.6f} ({float(100*saved/(old+cost['control'])):+.5f}%),"
                      f" peak {peak:+.6f}, balanced {balanced:+.6f},"
                      f" generic {float(old-new-fees['runtime_uniform']):+.6f},"
                      f" free lanes {float(old-new-fees['output']):+.6f},"
                      f" wide exit {float(old-fallback-fees['uniform']):+.6f},"
                      f" grouped comparator {float(carry['control','pairs-dot']-new-fees['uniform']):+.6f}")


def checkpoint_price():
    # Apply the existing protect-every-span allowances at the current quotas.
    starts, grants = 1_582_313, 3_152_037
    setup, interval, terminal = 596_619_457, 77_145_250, 33_062_250
    premium = Fraction(105, 100)
    fee = starts*(setup+318*interval+terminal)+premium*(grants*(setup+interval)+12000*terminal)
    per_ms = (starts*318+premium*grants)/(1000*31_557_600)
    print("Scaled-check allowance, T4-years", float(fee/(31_557_600*10**9)))
    print("Each extra ms, every mixed export, export+refresh", float(per_ms*684), float(per_ms*1367))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    import gfn_discovery_five_exchange_wings as wings

    assert wings.RUNTIME == parity.kernel.RUNTIME
    checkpoint_price()
    with TemporaryDirectory() as work:
        folder = Path(work)
        for high in (False, True):
            runtime = native_high(wings.RUNTIME) if high else wings.RUNTIME
            for original in (first(), second()):
                print("Direct high product, d", high, original.d)
                trial = Exchange(original.radix, N)
                prices, blocks = probes(folder, original, trial, runtime)
                paths = {}
                phases = wings.compare(folder, trial, runtime, phase_paths=paths)
                gains(prices, phases, blocks, paths)
