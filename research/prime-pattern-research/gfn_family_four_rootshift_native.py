"""Verify the three-pair carry and fourth-root shift in linked Turing code."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path

import gfn_family_four_rootshift as shift
import gfn_fourth_link_cost as cost
from gfn_discovery_direct_paths import target, visit
from gfn_discovery_prefix_weight import work
from gfn_family_four_timing_elf import DISPATCH, STEMS, TEXT, resources, sections
from gfn_family_join_bias_audit import SELECTED, check_pilot
from gfn_family_join_residue import stage
from gfn_family_join_residue_audit import middle, rejected, traffic_counts
from gfn_family_join_timing import KERNELS
from gfn_family_ordinal_link import rows
from gfn_family_wide_native import tally
from gfn_fourth_link import linked, panels
from gfn_skip_counts import opcode


INITIAL = ("published", "control", "signed", "epoch", "shift", "combined")
FOLDS = ("fold", "both")
RADICES = panels() | {"balanced": shift.base.RADIX}


def fold_inverse(data):
    """Specialize the sum at the last resident inverse layer on fixed fields."""
    key = shift.rounded.LAYOUT
    header = data[key]
    marker = "template<bool Before, bool Inverse, bool Held, class Roots>"
    start = header.index(marker)
    call = "x = column_run<true,1,1>(x,q,table,1+(lane&7));"
    assert header.count(call) == 2
    fixed = """PAIR_INLINE void folded_pair(S& a, S& b, Root root, S q) {
    const S sum = a+b;
    b = oriented::times(b-a,root,q);
    a = S(U(sum)-U(sum>>30)*U(q));
}

"""
    pairs = "\n".join(f"                folded_pair(x.r{i},x.r{i+8},root,q);" for i in range(8))
    path = """if (q>last_variable) {
                const Root root = table->wings_back[0].b;
"""+pairs+"""
            } else {
                """+call+"""
            }"""
    data[key] = header[:start]+fixed+header[start:].replace(call, path, 1)


def fold_limits():
    from gfn_family_four_carry_gaps import FIXED, U, V, VARIABLE

    p = shift.base.winner(shift.base.RADIX)
    assert max(VARIABLE) < min(FIXED)
    k = 1 << 30
    for j, q in enumerate(FIXED):
        assert k < q < 2*k and shift.wings.weights(q, p.radix) == (1, 1)
        hi = 2*q-k-1
        for d in range(-2, 2):
            for x in (d*k, (d+1)*k-1):
                y = x-(x>>30)*q
                assert k-q <= y <= hi and (x-y)%q == 0
        dot = sum(u*abs(w) for u, w in zip(U, p.matrix[j], strict=True))
        recovered = (dot+shift.LIMIT*q)//shift.R
        sent = recovered+hi
        projected = (recovered*(q//2)+sent+shift.LIMIT*q)//shift.R
        assert hi >= shift.wings.output_limit(q)
        assert sent < shift.LIMIT and projected <= V[j]
        print("Fold q, high, recovery, transfer, projection, old cap",
              q, hi, recovered, sent, projected, V[j])


def generate(radix, name, source):
    if name == "published":
        return shift.base.work.variant(source, "plus_both")
    assert name in INITIAL+FOLDS
    weighted = name in ("shift", "combined", "both")
    long_counter = name in ("epoch", "combined", *FOLDS)
    data = shift.build(radix, "recover" if weighted else "control", "index",
                       source=source, signed=name != "control",
                       addressing="epoch" if long_counter else "base")
    if name in FOLDS:
        fold_inverse(data)
    return data


def inputs(names, fixtures):
    for fixture in fixtures:
        radix = RADICES[fixture]
        with redirect_stdout(None):
            source = linked(radix, False)
        for name in names:
            data = generate(radix, name, source)
            assert all(data[k] == source[k] for k in (cost.TABLE, cost.MAPPED_TABLE))
            yield fixture+"_"+name, data


def prepare(root, names=INITIAL, fixtures=("balanced",), *, create=False):
    files = inputs(names, fixtures)
    return stage(root, create, files)


def check_folds():
    from tempfile import TemporaryDirectory
    from gfn_family_four_rootshift_replay import dense

    fold_limits()
    for name in FOLDS:
        def transform(radix):
            return generate(radix, name, shift.base.port_data(radix, False))

        print("Checking inverse", name)
        with TemporaryDirectory() as tmp:
            dense(Path(tmp), transform=transform, weighted=name == "both")


def kernel_paths(code, name):
    """Decode both halves of the CTA. Include issued sites even for a false predicate."""
    long_loop = name in ("epoch", "combined", *FOLDS)
    weighted = name in ("shift", "combined", "both")
    signed = name not in ("published", "control")
    start = 127 if long_loop else 125
    dispatch = start+6
    assert "0x200, PT" in code[start+2]
    assert code[dispatch-1].startswith("LDC ") and "+0x5f00]" in code[dispatch-1]
    assert code[dispatch].startswith("@!P0 BRA ")
    column = target(code[dispatch])
    tests = [i for i in range(dispatch+1, column) if code[i].startswith("@")
             and opcode(code[i]) == "BRA"]
    if signed:
        regular, idle = tests[:2]
        assert "0xffffff, PT" in code[dispatch+1] and idle == regular+3
        assert code[idle-1] == "@!P0 BREAK B1"
    else:
        idle, regular = tests[:2]
    assert "RZ, PT" in code[idle-(2 if signed else 1)]
    assert code[regular].startswith("@P0 ") and code[idle].startswith("@!P0 ")
    end = target(code[idle])
    skip, odd = tests[2:4]
    assert code[target(code[regular])] == "BSYNC B1"
    assert code[target(code[skip])] == "BSYNC B2" and target(code[odd]) == target(code[skip])
    assert "0x1f, PT" in code[skip-1] and code[end] == "BSYNC B0"
    # The odd lanes take the longer route. Seven wrap negations are predicated.
    assert sum(s.startswith("@") for s in code[odd+1:target(code[odd])]) == 7
    assert len(tests) == 4+weighted
    jumps = {"idleC": [idle]}
    for half in ("lo", "hi"):
        guard = []
        if weighted and half == "hi":
            assert any("0xfffff, PT" in s for s in code[tests[4]-10:tests[4]])
            assert code[tests[4]].startswith("@P0 ")
            guard = [tests[4]]
        jumps["C"+half] = [regular]+guard
        jumps["skip"+half] = [skip]+guard
        jumps["seed"+half] = guard

    first, second, *forks = [i for i in range(column, end) if opcode(code[i]) == "BRA"
                             and code[i].startswith("@")]
    assert "0x1, PT" in "\n".join(code[column:first]) and "0x2, PT" in code[second-1]
    assert code[first].startswith("@!P0 ") and code[second].startswith("@P0 ")
    assert target(code[second]) == end and len(forks) == int(name in FOLDS)
    if forks:
        fork, = forks
        assert any("0x40b00001, PT" in s for s in code[fork-7:fork])
        assert code[fork].startswith("@P1 ") and "0xc3d8]" in code[target(code[fork])]
    jumps.update(F=[dispatch, first], idleI=[dispatch, second], I=[dispatch], T=[dispatch]+forks)
    paths = {key: visit(code, start, end+1, branch) for key, branch in jumps.items()}
    for key in ("I", "T", "F"):
        seq = [code[i] for i in paths[key]]
        ops = Counter(map(opcode, seq))
        assert ops["LDG.E.SYS"] == ops["STG.E.SYS"] == 16
        assert ops["SHFL.BFLY"] == 8 and ops["BAR.SYNC"] == 1
        assert (next(i for i, s in enumerate(seq) if s.startswith("SHFL.")) <
                seq.index("BAR.SYNC 0x1, 0x200")) == (key == "F")
    return paths, start, end


def overhead(code, start, end, active):
    """Preload both banks, count loop control and one successful grid poll."""
    loop = 62 if start == 127 else 61
    done = end+(5 if loop == 62 else 3)
    delta = start-125
    assert code[done] == "@P0 EXIT" and target(code[done+5]) == loop
    assert any("0x8e, PT" in line for line in code[end:done])
    assert [target(code[i+delta]) for i in (62, 71, 78, 112, 117, 120)] == [
        i+delta for i in (125, 75, 119, 119, 106, 124)]
    assert [i for i in range(start) if code[i] == "BAR.SYNC 0x0"] == [53, 75+delta, 124+delta]
    common = visit(code, 63+delta, start, [78+delta])
    leader = visit(code, 63+delta, start, [112+delta])
    assert set(leader)-set(common) == set(range(79+delta, 113+delta))
    # Same lane intervals as cost.preload. The shift build uses R4 instead of R6.
    assert [target(code[i]) for i in (6, 17, 21, 29, 31, 33, 36, 39, 42)] == [
         52, 52, 43, 40, 37, 52, 52, 52, 52]
    assert [code[i].split(", ")[-2] for i in (5, 16, 20, 24, 30, 32)] == [
        "0x280", "0xf", "0x23", "0x33", "0x3b", "0xed"]
    assert code[25].endswith(", -0x40, RZ") and code[52] == "BSYNC B0"
    # Warp 1 reaches four branches, warp 9 falls through and also branches at 33.
    warm = []
    for choices in ((21,), (21, 29, 31, 33), *[(None,)]*7, (33, None)):
        warm.extend(sorted(set().union(*(visit(code, 0, loop, [] if pc is None else [pc])
                                          for pc in choices))))
    yield active, warm
    yield (80-active)*10, visit(code, 0, loop, [17])
    yield 40*12, visit(code, 0, loop, [6])
    yield 1280*142, [*range(loop, 63+delta), *range(end+1, done+1)]
    yield 1280*141, range(done+1, done+6)
    yield 40*141, 31*common+leader


def blocks(path):
    """Decode physical field ownership independently from the auxiliary bank tag."""
    table = rows((path/cost.MAPPED_TABLE).read_text())
    words = list(zip(*(row[:142] for row in table), strict=True))
    epochs = []
    counts = Counter()
    for epoch in words:
        jobs = []
        for block, word in enumerate(epoch):
            action = word & 3
            role = ("idleI", "F", "I")[action]
            if action:
                field = ((word >> 13) & 2047) % 11
                assert (table[block][142] >> (4*((word >> 2) & 1))) & 15 == field
                if role == "I" and field >= 5:
                    role = "T"
            tile = word >> 24
            assert tile == 255 or (block >= 8 and tile < 128)
            half = "hi" if block >= 24 else "lo"
            job = Counter({role: 16})
            if tile:
                job["idleC" if tile == 255 else "C"+half] = 16
            else:
                job["skip"+half] = 15
                job["seed"+half] = 1
            counts.update(job)
            jobs.append(tuple(job.items()))
        epochs.append(Counter(jobs))
    assert counts["T"] == 6*4096 and counts["I"] == 5*4096
    return epochs, counts, words


def prices(schedule, weights):
    """Compute 40 times the per-epoch maximum separately for each cost."""
    epochs, counts, words = schedule
    total = cost.total(*((n, weights[key]) for key, n in counts.items()))
    jobs = {job: cost.total(*((n, weights[key]) for key, n in job))
            for epoch in epochs for job in epoch}
    assert total == cost.total(*((n, jobs[job]) for epoch in epochs for job, n in epoch.items()))
    peaks = []
    for j in range(3):
        peak = sum(max(jobs[key][j] for key in epoch) for epoch in epochs)
        peaks.append(40*peak)
        if weights["I"] == weights["T"]:
            arms = [tuple(weights[k+half][j] for k in ("C", "skip", "seed", "seed"))
                    for half in ("lo", "hi")]
            model = dict(idle=(weights["idleC"][j], weights["idleI"][j]), entry=0,
                         fwd=weights["F"][j], inv=weights["I"][j], carry=arms)
            assert work(words, model) == (total[j], peak)
    return total, tuple(peaks)


def subsets(words, weights, result):
    """Recompute each peak after discounting any subset of eleven inverse fields."""
    import numpy as np

    masks = np.arange(1 << 11)
    fields = np.arange(11)
    covered = (masks[:, None] >> fields) & 1
    by_field = np.zeros((len(words), 12), dtype=np.int64)
    counts = Counter()
    for j, row in enumerate(words):
        for b, word in enumerate(row):
            tag = word & 3
            value = 16*weights[("idleI", "F", "I")[tag]][1]
            tile = word >> 24
            half = "hi" if b >= 24 else "lo"
            if tile:
                value += 16*weights["idleC" if tile == 255 else "C"+half][1]
            else:
                value += 15*weights["skip"+half][1]+weights["seed"+half][1]
            field = ((word >> 13) & 2047) % 11 if tag == 2 else 11
            by_field[j, field] = max(by_field[j, field], value)
            counts[field] += 1
    assert all(counts[j] == 256 for j in fields)
    old = by_field.max(axis=1)
    table = {}
    for title in ("sum", "pair", "column"):
        unit, remainder = divmod(result[title, "IT"][0], 11*256)
        assert not remainder
        new = np.broadcast_to(by_field[:, 11], (len(masks), len(words))).copy()
        for j in fields:
            np.maximum(new, by_field[:, j]-covered[:, j:j+1]*unit, out=new)
        difference = old-new
        assert difference.min() >= 0
        outcomes = list(zip((covered.sum(axis=1)*256*unit).tolist(),
                            (40*difference.sum(axis=1)).tolist(),
                            (difference > 0).sum(axis=1).tolist(), strict=True))
        for group, mask in (("I", 31), ("T", 2047-31), ("IT", 2047)):
            assert outcomes[mask] == result[title, group]
        table[title] = outcomes
    # The aggregate threshold lies between 82 and 83 uniform spacing units.
    # Check its two sides with the original block maxima recomputed.
    for cut in (82, 83):
        reduced = np.maximum(by_field[:, 11], by_field[:, :11].max(axis=1)-16*cut)
        table[cut] = (45056*cut, int(40*(old-reduced).sum()))
    return table


def savings(code, timing, inv, layout, weights, enumerate_fields):
    """Credit the sum, both products or the full column on either or both groups."""
    load, = [i for i in inv if "0xc3d0]" in code[i]]
    assert code[load].startswith("LDS.U.128 ")
    root = int(code[load].split()[1][1:-1])
    terms = [i for i in inv if i > load and opcode(code[i]) in ("IMAD.HI", "IMAD")]
    assert len(terms) == 48
    low = []
    for j in range(16):
        high, mid = terms[j], terms[j+16]
        first = code[high].split(", ")
        second = code[mid].split(", ")
        assert first[0].startswith("IMAD.HI ") and first[1] == "R"+str(root+1+2*(j//8))
        assert second[2] == first[0].split()[1] and second[-1] == "RZ"
        expected = ["R"+str(root+2*(j//8)), first[2], "-"+second[0].split()[1]]
        finish, = [i for i in terms[32:] if code[i].split(", ")[1:] == expected]
        if j < 8:
            low.extend((high, mid, finish))

    def maximum(epoch, values):
        return max(sum(n*values[key][1] for key, n in job) for job in epoch)

    old = [maximum(epoch, weights) for epoch in layout[0]]
    baseline = prices(layout, weights)
    result = {}
    for title, remove in (("sum", low), ("pair", terms), ("column", inv)):
        saved = tally(remove, timing)
        trial = cost.total((1, weights["I"]), (-1, saved))
        for group in ("I", "T", "IT"):
            changed = weights | dict.fromkeys(group, trial)
            deltas = [peak-maximum(epoch, changed) for epoch, peak in zip(layout[0], old, strict=True)]
            gain = [cost.total((1, a), (-1, b)) for a, b in
                    zip(baseline, prices(layout, changed), strict=True)]
            assert 40*sum(deltas) == gain[1][1]
            result[title, group] = (gain[0][1], gain[1][1], sum(d > 0 for d in deltas))
    return result, subsets(layout[2], weights, result) if enumerate_fields else {}


def traffic(code, runs):
    """Charge load/store widths, explicit constant references and synchronizations."""
    result = Counter()
    for count, path in runs:
        seq = [code[i] for i in path]
        stats = traffic_counts(seq)
        for op, number in stats.items():
            if op.startswith(("LD", "ST", "ULDC")):
                kind = op.split(".")[0]
                width = next((b for b in (8, 16, 64, 128)
                              if str(b) in op.split(".") or "U"+str(b) in op.split(".")), 32)
                result[kind+" bits"] += width*number*count
                result[kind] += number*count
            elif op.startswith("c["):
                result[op] += number*count
        for line in seq:
            op = opcode(line)
            if op.startswith(("BAR.", "BSYNC", "MEMBAR", "SHFL.", "ATOM", "RED.", "VOTE")):
                result[op] += count
    return result


def resident(code, timing, name, schedule, layout):
    paths, start, end = kernel_paths(code, name)
    counts, active = schedule
    epochs, jobs, _ = layout
    assert active == 78 and len(epochs) == 142
    assert jobs["I"]+jobs["T"] == counts["I"]
    for key in ("C", "skip", "seed"):
        assert jobs[key+"lo"] == jobs[key+"hi"] == counts[key]//2
    for key in ("idleC", "idleI", "F"):
        assert jobs[key] == counts[key]
    weights = {key: tally(path, timing) for key, path in paths.items()}
    runs = list(overhead(code, start, end, active))
    fixed = cost.total(*((n, tally(path, timing)) for n, path in runs))
    peak_fixed = cost.total(*((n, tally(path, timing)) for n, path in overhead(code, start, end, 80)))
    assert cost.total((1, peak_fixed), (-1, fixed)) == (392, 1798, 24)
    aggregate, peak = prices(layout, weights)
    totals = [cost.total((1, fixed), (1, aggregate)), cost.total((1, peak_fixed), (1, peak))]
    runs.extend((n, paths[key]) for key, n in jobs.items())
    assert totals[0] == cost.total(*((n, tally(path, timing)) for n, path in runs))
    if name in ("published", "control"):
        assert totals[0] == cost.fourth_resident(code, timing, *schedule)
    ceiling = ({}, {})
    if name in ("published", "control", "epoch", "combined"):
        ceiling = savings(code, timing, paths["I"], layout, weights, name == "control")
    return totals, traffic(code, runs), ceiling


def modules(folder, digests):
    build = (folder/"compiler.txt").read_text()
    usage = (folder/"resource.txt").read_text()
    tables, kernels = [], {}
    checksum = sha256()
    for path in sorted(folder.glob("*.cubin")):
        functions, dispatch = sections(path.read_bytes())
        if dispatch:
            tables.append(sha256(dispatch).hexdigest())
        for symbol, kernel in functions.items():
            role, = [key for key, stem in STEMS.items() if symbol.startswith("_ZN"+stem)]
            assert role not in kernels and kernel["digest"] == digests[symbol]
            resources(dict(kernel, symbol=symbol), role, build, usage)
            kernels[role] = (symbol, kernel["digest"], kernel["constants"])
    assert tables == [DISPATCH] and kernels.keys() == STEMS.keys()
    for role in sorted(kernels):
        checksum.update((" ".join(kernels[role])+"\n").encode())
    return kernels, checksum.hexdigest()


def measure(folder, name):
    assert not rejected(folder)
    with redirect_stdout(None):
        code, times, digests, schedule = cost.native(folder)
    kernels, digest = modules(folder, digests)
    assert kernels["middle"][1] == KERNELS["B.middle"]
    assert all(kernels[k][1] == TEXT["B."+k] for k in ("forward", "inverse"))
    layout = blocks(folder)
    data, peak, memory, ceilings = {}, {}, {}, {}
    edges = {}
    lengths = []
    for role in STEMS:
        key, _, _ = kernels[role]
        body, timing = code[key], times[key]
        if role.startswith("pipeline"):
            factor = role[-1]
            prices_pair, memory[role], ceilings[factor] = resident(body, timing, name, schedule, layout)
            data["resident"+factor], peak["resident"+factor] = prices_pair
            lengths.append(len(body)*16)
        elif role == "middle":
            with redirect_stdout(None):
                data[role] = middle((folder/"assembly.txt").read_text(), body, timing, True)[0]
        else:
            with redirect_stdout(None):
                data[{"forward": "F", "inverse": "I"}.get(role, role)] = cost.exterior(body, timing)
            if role.startswith("exit"):
                edges[role] = traffic(body, [(8*8257-3, range(body.index("EXIT")+1)),
                                             (3, range(body.index("@P0 EXIT")+1))])
    assert ceilings["1"] == ceilings["3"] and len(set(lengths)) == 1
    assert memory["pipeline1"] == memory["pipeline3"] and edges["exit1"] == edges["exit3"]
    points = [(cost.interval(data, n, last), cost.interval(data | peak, n, last))
              for _, n, last in cost.cases()]
    assert len(points) == 8
    if name == "published":
        check_pilot(folder)
        assert points[1][0] == SELECTED
    assert digest == SIGNATURE[name]
    print(name, "bytes per pipeline", lengths[0], "kernel signature", digest)
    print("  mixed aggregate, peak", *points[-1])
    return points, kernels, (memory["pipeline1"], edges["exit1"]), ceilings["1"]


# SHA-256 of sorted (symbol, text digest, constant bytes as hex) records.
SIGNATURE = {
    "published": "50e2731674f25b4a29ddf77aa2204e50010610322d3ec04ff7f810b4776873a8",
    "control": "cc43537816f76ba6c1151cd19e7caf3173ced7ad225cea1577ed980f2a9122f7",
    "signed": "0e595c5766d0cd3ca356cf03796d41b75a3c38d9966349f10f7066d2d523cd00",
    "epoch": "9822a8cf6c76b6f0a20b9c7310cd63f448dc2569426c551ac9137a3c844036fa",
    "shift": "2220f5e9b470f198aa2a7c254495885ec2b83e474b64fcf6b9bb9a2c70abb9c3",
    "combined": "3e2a827dd9fd6094385b7625dbb85235728bd565c87638468a4ae0b72d60e297",
    "fold": "304ff36d375990afda484ac4e196de3ec46876fb5261e0fb6a1a8fb99a95b978",
    "both": "4d9c6c1cc917f4d2a2518a8442de28ffde83cb5b2e31a0ec0c6631733eb23e29",
}


def report_subsets(points, table):
    denominators = [max(point[i][1] for point in points) for i in range(2)]
    for cut in (82, 83):
        ratios = [100*(cost.LENGTH-1)*table[cut][i]/denominators[i] for i in range(2)]
        print("  uniform cut", cut, "spacing saved (%)", *map(lambda x: round(x, 6), ratios))
        assert (min(ratios) >= 1.2031) == (cut == 83)
    for title in ("sum", "pair", "column"):
        outcomes = table[title]
        best = []
        passing = []
        for size in range(12):
            eligible = [mask for mask in range(2048) if mask.bit_count() == size]
            winner = max(eligible, key=lambda mask: outcomes[mask][1])
            best.append((winner, outcomes[winner][1]))
            for mask in eligible:
                if all(outcomes[mask][i]*(cost.LENGTH-1)*1_000_000 >= 12031*denominators[i]
                       for i in range(2)):
                    passing.append(mask)
        expected = [] if title == "sum" else [2047]
        assert passing == expected
        print(" ", title, "best masks and peak spacing reductions", best, "pass", passing)
        print("  all fields, aggregate and peak spacing saved (%)",
              *(round(100*(cost.LENGTH-1)*outcomes[-1][i]/denominators[i], 6) for i in range(2)))


def compare(results, name, baseline):
    points, kernels, memory, _ = results[name]
    original, reference, before, _ = results[baseline]
    for role in STEMS:
        if role.startswith("pipeline") or (baseline == "published" and role.startswith("exit")):
            continue
        assert kernels[role] == reference[role]
    extra = [a-b for a, b in zip(memory, before, strict=True)]
    reductions = [[100*(b-a)/b for a, b in zip(new, old, strict=True)]
                  for pair, control in zip(points, original, strict=True)
                  for new, old in zip(pair, control, strict=True)]
    worst = [min(row[i] for row in reductions[j::2]) for j in range(2) for i in range(3)]
    passed = (all(worst[i] > 0 for i in (0, 1, 3, 4)) and worst[2] >= 0 and not any(extra))
    print(" ", name, "vs", baseline, "minimum saved (%)", *(round(v, 6) for v in worst),
          "extra", [dict(sorted(row.items())) for row in extra], "pass", passed)
    return passed


def slopes(q, left, right):
    """Represent projective directions, with None for a vertical vector."""
    return {int(t)*pow(int(s), -1, q) % q if s else None
            for s, t in zip(left, right, strict=True)}


def parallel(q, u, v, pen):
    a, b = pen
    x, y = (u-a) % q, (u-b) % q
    z, w = (-v-a) % q, (v-b) % q
    return bool(((x == 0) & (y == 0)).any() or ((z == 0) & (w == 0)).any()
                or slopes(q, x, y) & slopes(q, z, w))


def small_maps(residues, offsets, q, bound):
    """Resolve the coarse modular exceptions with the actual row norms and determinant."""
    import numpy as np

    for i, j in np.argwhere(np.minimum(residues, q-residues) <= bound*bound):
        # c-d = offsets[i], -(a+b) = offsets[j].
        for a in range(-bound, bound+1):
            b = -int(offsets[j])-a
            if abs(a)+abs(b) > bound:
                continue
            for c in range(-bound, bound+1):
                d = c-int(offsets[i])
                if abs(c)+abs(d) <= bound and (int(residues[i, j])+a*d-b*c) % q == 0:
                    yield a, b, c, d


def shared_product():
    """Try a rank-one correction after removing a small linear map from each butterfly."""
    import numpy as np
    from gfn_family_four_carry_gaps import FIXED, VARIABLE

    bound = 1 << 5
    offsets = np.arange(-2*bound, 2*bound+1, dtype=np.int64)
    # Entries of the shifted rows are reduced first. All cross products fit int64.
    directions = ((1, 0), (0, 1), (1, 1), (1, -1))
    scales = [sign << j for j in range(32) for sign in (1, -1)]
    rows = [(0, 0)]+[(s*x, s*y) for s in scales for x, y in directions]
    assert len(rows) == 257
    side = range(-bound, bound+1)
    small = np.array([(a, b) for a in side for b in side if abs(a)+abs(b) <= bound]).T
    for fixture in ("balanced", "low", "high", "public"):
        gaps, shifted, allowed = [], 0, 0
        for q in (*VARIABLE, *FIXED):
            beta = pow(shift.nonsquare(q), (q-1)//4, q)
            assert beta*beta % q == q-1 and 2*q*q < 1 << 63
            a, b = (np.asarray(rows, dtype=np.int64) % q).T
            base, step = shift.wings.weights(q, RADICES[fixture])
            for degree in range(8):
                u = pow(base*base*pow(step, degree, q), -1, q)
                v = u*beta % q
                center = 2*u*v % q
                residues = (center+u*offsets[:, None]+v*offsets) % q
                gap = min(int(residues.min()), q-int(residues.max()))
                # Cross the rows (u-a,u-b) and (-v-a,v-b) for all independent choices.
                x, y = (u-a) % q, (u-b) % q
                z, w = (-v-a) % q, (v-b) % q
                matches = int(np.count_nonzero((x[:, None]*w-y[:, None]*z) % q == 0))
                # Check by intersecting projective directions, allowing a zero row.
                assert bool(matches) == parallel(q, u, v, (a, b))
                possible = parallel(q, u, v, small)
                if q in FIXED:
                    assert u == 1 and gap == 0 and matches >= len(rows) and possible
                else:
                    exceptions = list(small_maps(residues, offsets, q, bound))
                    assert bool(exceptions) == possible
                    for a0, b0, c0, d0 in exceptions:
                        assert ((u-a0)*(v-d0)-(u-b0)*(-v-c0)) % q == 0
                    if exceptions:
                        print("Small maps", fixture, q, degree, exceptions)
                    allowed += int(possible)
                    gaps.append(gap)
                    shifted += matches
        print("Rank test", fixture, "cases, minimum distance, loose, exact, shifted matches",
              len(gaps), min(gaps), sum(d <= bound*bound for d in gaps), allowed, shifted)
        assert len(gaps) == 40 and allowed == int(fixture == "public") and shifted == 0


def audit(pilot, fold):
    results = {}
    for root, labels in ((pilot, INITIAL), (fold, FOLDS)):
        prepare(root, labels)
        for name in labels:
            result = measure(root/("balanced_"+name), name)
            points, _, _, (ceilings, table) = result
            results[name] = result
            assert all(point == points[(last-1)//2] for point, (_, _, last)
                       in zip(points, cost.cases(), strict=True))
            if ceilings:
                for key in ("sum", "pair", "column"):
                    print(" ", key, "aggregate, peak, epochs for variable, fixed, all",
                          *(ceilings[key, group] for group in ("I", "T", "IT")))
                assert ceilings["column", "T"][1:] == (0, 0)
            if table:
                report_subsets(points, table)
    for name in INITIAL[1:]+FOLDS:
        passed = compare(results, name, "published")
        if name != "control":
            passed &= compare(results, name, "control")
        assert not passed
    for name, reference in (("epoch", "signed"), ("shift", "signed"), ("combined", "epoch"),
                            ("fold", "epoch"), ("both", "combined")):
        compare(results, name, reference)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable all numerical checks")
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("replay")
    commands.add_parser("rank")
    for action in ("stage", "audit"):
        sub = commands.add_parser(action)
        sub.add_argument("pilot", type=Path)
        sub.add_argument("fold", type=Path)
    args = parser.parse_args()
    if args.action == "replay":
        check_folds()
    elif args.action == "rank":
        shared_product()
    elif args.action == "stage":
        print(prepare(args.pilot, create=True))
        print(prepare(args.fold, FOLDS, create=True))
    else:
        audit(args.pilot, args.fold)
