"""Compare paired, ordinary and equal-weight first rows under two PTX prices."""

from collections import Counter
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import gfn_discovery_parity_kernel as parity
from gfn_discovery_carry_pivot import PivotPlan, certify, classes, first, rescale, second, search
from gfn_discovery_carry_triples import sharp, triples
from gfn_discovery_centered_pair import variant
from gfn_discovery_even_pair import carry as even_carry, even_plan, even_prices, replay
from gfn_discovery_even_work import profile
from gfn_discovery_float_carry_work import branch, parse, prices, probe_source
from gfn_discovery_parity_check import LIMIT, output_limit
from gfn_discovery_parity_grid import PRIMES
from gfn_five_sources import _replace


def terms(group, weights):
    words = "+".join(f"x[{i}]" for i in group)
    w, = {weights[i] for i in group}
    return f"W(I({words})*({w}))"


def order_for_triples(p):
    complements = [sorted(set(range(5))-set(g)) for row in p.matrix
                   for g in classes(row) if len(g) == 3]
    assert len(complements) == 2
    a, b = complements
    middle, = set(range(5))-set(a)-set(b)
    return a+b+[middle]


def conversion(p, mode):
    """Generate straight-line dots. All possibly wrapping accumulations use W."""
    assert mode in ("plain", "pairs", "groups", "hybrid", "permuted")
    shared = mode in ("hybrid", "permuted")
    limits = [sharp(q) for q, *_ in p.fields[:5]]
    lines = []
    if shared:
        order = order_for_triples(p)
        for i, j in ((order[0], order[1]), (order[2], order[3])):
            lines.append(f"    const W pair{i} = W(I(x[{i}])*x[{j}]);")
        lines.append(f"    const W both = pair{order[0]}+pair{order[2]};")

    for j, row in enumerate(p.matrix):
        groups = classes(row)
        products = []
        if shared:
            special = [g for g in groups if len(g) == 3 and mode == "hybrid"]
            if special:
                group, = special
                assert sum(limits[i] for i in group) < LIMIT
                products.append(terms(group, row))
                selected = [i for i in order if i not in group]
                assert selected in (order[:2], order[2:4])
                shared_cost = f"pair{selected[0]}"
            else:
                selected = order[:4]
                products.append(terms(order[-1:], row))
                shared_cost = "both"
            correction = 0
            for a, b in zip(selected[::2], selected[1::2]):
                assert max(limits[a]+abs(row[b]), limits[b]+abs(row[a])) < LIMIT
                products.append(f"W(I(x[{a}]+({row[b]}))*(x[{b}]+({row[a]})))")
                correction += row[a]*row[b]
            suffix = f"-{shared_cost}-W({correction}LL)"
        else:
            width = {"plain": 1, "pairs": 2, "groups": 3}[mode]
            for group in groups:
                for start in range(0, len(group), width):
                    part = group[start:start+width]
                    assert sum(limits[i] for i in part) < LIMIT
                    products.append(terms(part, row))
            suffix = ""
        lines.append(f"    const W sum{j} = "+"+".join(products)+suffix+";")
        lines.append(f"    result.p[{j}] = reduce(sum{j},plan.q[{j+5}]);")
        lines.append(f"    result.sent[{j}] = S(U(x[{j+5}])-U(result.p[{j}]));")
    return "\n".join(lines)+"\n"


def header(p, mode, even=False):
    source = even_carry() if even else parity.carry()
    if not even:
        words = [f"x[{i}]" for i, part in enumerate(p.parts) if part & 1]
        source = _replace(source, "diagonal^U(x[0]^x[1]^x[2]^x[3]^x[4])",
                          "diagonal^U("+"^".join(words or ["0"])+")")
    if mode == "paired":
        return source
    start = source.index("    const W common =", source.index("    First result;"))
    end = source.index("    //", start)
    assert source[start:end].count("paired<5>") == 1
    return source[:start]+conversion(p, mode)+source[end:]


def payload(p, mode, even=False):
    data = variant(parity.sources(p), "skipped")
    data[parity.kernel.CARRY] = header(p, mode, even)
    return data


def wide(code):
    return sum(line.startswith(("mul.wide.", "mad.wide.", "mul.lo.s64", "mad.lo.s64",
                                "mul.lo.u64", "mad.lo.u64")) for line in code)


def quote(body, ops, even):
    # Reconstruct the mask-specific overhead from the labelling verified in prices.
    if even:
        loop, setup, live, _ = even_prices(body, ops)
        publish, start, stop, sign = 6, 7, 8, 5
    else:
        loop, setup, live, _ = prices(body, ops, False)
        publish, start, stop, sign = 8, 11, 12, 7
    code, pos = parse(body, ops)
    assert not any(line.startswith("@") and "bra" not in line for line in code)
    sign_pc, = [i for i, line in enumerate(code) if branch(line) == sign]
    assert wide(code[sign_pc+1:pos[sign]]) == 0
    idle = wide(code[:pos[2]])+wide(code[pos[1]:pos[publish]])
    seed = wide(code[:pos[1]-1])
    setup_wide = 480*idle+32*seed+512*wide(code[pos[publish]:pos[start]])
    loop_wide = wide(code[pos[start]:pos[stop]])
    visits = loop*65536+setup
    return visits, visits+loop_wide*65536+setup_wide, live, loop, loop_wide


def probe(folder, p, mode, even=False):
    source = probe_source(folder, p.d, False)
    kernel = parity.kernel
    (folder/"cuda_runtime.h").write_text(kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE)
    (folder/"cooperative_groups.h").write_text(kernel.STUB)
    (folder/kernel.CARRY).write_text(header(p, mode, even))
    (folder/kernel.PLAN).write_text("".join(parity.parameters(p, a) for a in (1, 3)))
    quotes = {}
    for name, body, ops in parity.kernel_bodies(folder, source):
        a = int(name.split("ILi")[1][0])
        quotes[a] = quote(body, ops, even)
    assert set(quotes) == {1, 3}
    return quotes


def compare(folder, p):
    hits, k, pivot, _ = search(p)
    assert hits == 4
    pair_plan = PivotPlan(p, k)
    full = PivotPlan(p, pivot)
    triple, _ = triples(p)
    results = {}
    for label, plan, modes in (
        ("base", p, ("paired", "plain")),
        ("pair", pair_plan, ("paired", "plain", "pairs")),
        ("full", full, ("paired", "plain", "groups")),
        ("triple", triple, ("paired", "plain", "permuted", "groups", "hybrid")),
    ):
        for mode in modes:
            quotes = probe(folder, plan, mode)
            results[label, mode] = quotes
            print(p.d, label, mode, quotes[1], "same" if quotes[1] == quotes[3] else quotes[3])
    for lab, mode in (("pair", "pairs"), ("full", "groups"),
                      ("triple", "groups"), ("triple", "hybrid")):
        controls = [row for (name, method), row in results.items()
                    if name in ("base", lab) and method in ("plain", "paired", "permuted")]
        differences = [min(row[a][price] for row in controls)-results[lab, mode][a][price]
                       for a in (1, 3) for price in (0, 1)]
        print(p.d, lab, mode, "savings against best controls", differences)
    for a in (1, 3):
        for price in (0, 1):
            assert results["triple", "hybrid"][a][price] < results["triple", "permuted"][a][price]
    return k, pair_plan, full, triple


def schedules(folder, p, k, pair_plan, full, triple):
    for label, plan, mode in (("K", p, "paired"), ("plain", p, "plain"),
                              ("pair-plain", pair_plan, "plain"), ("pairs", pair_plan, "pairs"),
                              ("full-plain", full, "plain"), ("full", full, "groups"),
                              ("triple-plain", triple, "plain"),
                              ("permuted", triple, "permuted"), ("hybrid", triple, "hybrid"),
                              ("groups", triple, "groups")):
        internal, edge = profile(folder, payload(plan, mode), False)
        print(p.d, label, "internal, exits, 1584 with final x3",
              internal, edge, 1583*internal+edge[3])

    # The winning pair constants fit the original guard even when doubled.
    words = {q: output_limit(q) for q in PRIMES}
    certify(p, k, words, even=True)
    original = even_plan(p)
    doubled = rescale(even_plan(p), tuple(2*x for x in k))
    assert doubled.matrix == pair_plan.matrix
    stats = Counter()
    replay(doubled, words, Random(20261222099), stats)
    assert stats["true squares"] == 12
    print(p.d, "even integer check", dict(stats))
    for label, plan, mode in (("even", original, "paired"), ("even-plain", original, "plain"),
                              ("even-pair-plain", doubled, "plain"), ("even-pairs", doubled, "pairs")):
        quotes = probe(folder, plan, mode, even=True)
        internal, edge = profile(folder, payload(plan, mode, even=True), True)
        print(p.d, label, quotes, "internal, exits, 1584 with final x3",
              internal, edge, 1583*internal+edge[3])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable compiler path checks")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for base in (first(), second()):
            schedules(folder, base, *compare(folder, base))
