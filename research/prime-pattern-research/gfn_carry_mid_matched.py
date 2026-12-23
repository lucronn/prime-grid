"""Construct and compare one interior adjacent exchange per native arithmetic run."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import accumulate, permutations, product
from pathlib import Path
from random import Random

from gfn_carry_mid_cost import MULTIPLY, ROLES, audit as counts, kernels, middle, opcode, pipeline, target
from gfn_carry_mid_delay import finish, producers
from gfn_carry_mid_edges import guarantee
from gfn_carry_mid_exchange import PER_RUN, TOTAL, adjacency, legal, solve
from gfn_carry_mid_interleave import SEPARATORS, conflict, movable
from gfn_carry_mid_order import registers
from gfn_skip_bank_issue import paired


def stretches(code):
    targets = {target(s) for s in code if opcode(s).startswith("BRA")}
    i = 0
    while i < len(code):
        if not movable(code[i]):
            i += 1
            continue
        j = i+1
        while j < len(code) and movable(code[j]):
            j += 1
        if j-i >= 2:
            yield i, j, bool(targets.intersection(range(i+1, j)))
        i = j


def gap(left, right):
    if left not in MULTIPLY or right not in MULTIPLY:
        return 1
    return 4 if left == "IMAD.HI" else 2


def physical(ops, order, parents, distances):
    """Independent issue-time verification of all adjacency gaps and producer reads."""
    if any(not 1 <= x <= 15 for x in distances):
        return False
    times = {}
    now = 0
    for pos, i in enumerate(order):
        if pos and distances[pos-1] < gap(ops[order[pos-1]], ops[i]):
            return False
        if any(j not in times or now-times[j] < 4 for j in parents[i]):
            return False
        times[i] = now
        now += distances[pos]
    return True


def limits(ops, order, parents, times, i):
    """Bounds on the three local gaps, their two pair sums and their total."""
    low = [gap(ops[order[j]], ops[order[j+1]]) for j in range(i-1, i+2)] + [0, 0, 0]
    # Each crossed producer edge needs four minus its fixed outside distance.
    for end in range(i, i+5):
        if end >= len(order):
            break
        sources = parents[order[end]]
        for begin in range(max(0, end-3), min(end, i+2)):
            if order[begin] not in sources:
                continue
            left = max(begin, i-1)
            right = min(end, i+2)
            fixed = times[left]-times[begin]+times[end]-times[right]
            length = right-left
            if length == 1:
                index = left-i+1
            elif length == 2:
                index = left-i+4
            else:
                assert length == 3
                index = 5
            low[index] = max(low[index], 4-fixed)
    return tuple(low)


def allocate(bounds, exact=None):
    a_min, b_min, c_min, ab, bc, total = bounds
    best = None
    for b in range(b_min, 16):
        a, c = max(a_min, ab-b), max(c_min, bc-b)
        needed = max(a+b+c, total)
        length = needed if exact is None else exact
        if needed > length or length > b+30:
            continue
        a = max(a, length-b-15)
        candidate = length, (a, b, length-a-b)
        if best is None or candidate < best:
            best = candidate
    return best


def permitted(ops, regs, waits, i):
    return (not waits[i+1] and not (ops[i] in MULTIPLY and ops[i+1] in MULTIPLY)
            and not conflict(regs[i], regs[i+1]))


def disjoint(options):
    """Maximum sum of local credits with at least five sites between starts."""
    paths = [(0, ())]
    for i, credit, change, before in options:
        j = len(paths)-1
        while j and options[j-1][0]+5 > i:
            j -= 1
        subtotal, chosen = paths[j]
        if subtotal+credit > paths[-1][0]:
            paths.append((subtotal+credit, chosen+((i, change, before),)))
        else:
            paths.append(paths[-1])
    return paths[-1]


@cache
def choose(lines, distances, waits):
    ops = list(map(opcode, lines))
    regs = [registers(s, MULTIPLY+SEPARATORS) for s in lines]
    original = tuple(range(len(lines)))
    parents, last = producers(regs, original)
    assert physical(ops, original, parents, distances)
    times = list(accumulate(distances, initial=0))
    old = finish(ops, original, parents, 4)
    options = []
    attempts = Counter()
    for i in range(3, len(lines)-4):
        if not permitted(ops, regs, waits, i):
            continue
        attempts["legal"] += 1
        order = (*original[:i], i+1, i, *original[i+2:])
        isolated = old-finish(ops, order, parents, 4)
        if isolated <= 0:
            continue
        attempts["isolated"] += 1
        before, stay = allocate(limits(ops, original, parents, times, i))
        constraints = limits(ops, order, parents, times, i)
        after = allocate(constraints)[0]
        if before <= after:
            continue
        attempts["physical"] += 1
        worst, _ = guarantee(ops, regs, order)
        credit = min(before-after, worst)
        if credit <= 0:
            continue
        attempts["guaranteed"] += 1
        width = times[i+2]-times[i-1]
        assert before <= width and worst <= isolated
        _, changed = allocate(constraints, width-credit)
        _, matched = allocate(constraints, before-credit)
        new_distances = (*distances[:i-1], *changed, *distances[i+2:])
        assert physical(ops, order, parents, new_distances)
        assert physical(ops, order, parents, (*distances[:i-1], *matched, *distances[i+2:]))
        assert producers(regs, order) == (parents, last)
        assert sum(distances)-sum(new_distances) == credit
        assert distances[:2] == new_distances[:2] and distances[-3:] == new_distances[-3:]
        assert all(waits[j] == 0 or set(order[:j]) == set(original[:j]) for j in original)
        options.append((i, credit, changed, stay))
    if not options:
        return 0, 0, (), attempts
    first, best, replacement, stay = max(options, key=lambda item: item[1])
    combined, chosen = disjoint(options)
    order = list(original)
    revised = list(distances)
    fixed = list(distances)
    matched = list(distances)
    for i, changed, before in chosen:
        order[i], order[i+1] = order[i+1], order[i]
        revised[i-1:i+2] = changed
        fixed[i-1:i+2] = before
        improvement = times[i+2]-times[i-1]-sum(changed)
        constraint = limits(ops, order, parents, times, i)
        matched[i-1:i+2] = allocate(constraint, sum(before)-improvement)[1]
    assert physical(ops, order, parents, revised) and physical(ops, original, parents, fixed)
    assert physical(ops, order, parents, matched) and sum(fixed)-sum(matched) == combined
    assert producers(regs, order) == (parents, last)
    assert legal(ops, regs, order) and sum(distances)-sum(revised) == combined
    assert all(waits[j] == 0 or set(order[:j]) == set(original[:j]) for j in original)
    assert revised[:2] == list(distances[:2]) and revised[-3:] == list(distances[-3:])
    worst, _ = guarantee(ops, regs, order)
    if worst < combined:
        attempts["fallback"] += 1
        return best, best, ((first, replacement, stay),), attempts
    return best, combined, chosen, attempts


@cache
def wait_price(lines, waits):
    ops = list(map(opcode, lines))
    regs = [registers(s, MULTIPLY+SEPARATORS) for s in lines]
    parents, _ = producers(regs, range(len(lines)))
    old = finish(ops, range(len(lines)), parents, 4)
    lower = adjacency(ops, regs)
    if old == lower or all(op in MULTIPLY for op in ops):
        return 0, 0, 0
    cuts = tuple(i for i, mask in enumerate(waits) if mask)
    best, expanded, order = solve(ops, regs, 4, PER_RUN, cuts=cuts)
    if order is None:
        return 0, old-lower, expanded
    assert lower <= best <= old
    return old-best, old-best, expanded


def run(folder):
    pipelines = []
    for name, code, words in kernels(folder):
        center = "6middle" in name
        roles = {"middle": middle(code)} if center else {r: (c, n) for r, c, n in pipeline(code)}
        result = {r: Counter() for r in roles}
        checks = Counter()
        plans = []
        for left, right, skip in stretches(code):
            values = {r: c[left]*n for r, (c, n) in roles.items()}
            if not sum(values.values()):
                continue
            if skip:
                checks["branch"] += 1
                continue
            assert all(c[k] == c[left] for c, _ in roles.values() for k in range(left, right))
            controls = words[left:right]
            assert all((w >> 46) & 63 == 63 for w in controls)
            distances = tuple((w >> 41) & 15 for w in controls)
            waits = tuple((w >> 52) & 63 for w in controls)
            lines = tuple(code[left:right])
            low, high, nstates = wait_price(lines, waits)
            checks["expanded"] += nstates
            checks["capped"] += low != high
            best, combined, plan, trials = choose(lines, distances, waits)
            checks.update(trials)
            checks["runs"] += 1
            assert best <= combined <= high
            slack = 0
            for i, replacement, stay in plan:
                prior = distances[i-1:i+2]
                plans.append((left+i, sum(prior)-sum(replacement), prior, replacement))
                slack += sum(prior)-sum(stay)
            for r, n in values.items():
                for label, gain in (("single", best), ("combined", combined), ("slack", slack),
                                    ("low", low), ("high", high)):
                    result[r][label] += n*gain
        if center:
            middle_result = result, checks, plans
        else:
            pipelines.append((result, checks, plans))
    assert len(pipelines) == 2 and pipelines[0] == pipelines[1]
    roles, checks, plans = pipelines[0]
    assert checks["expanded"]+middle_result[1]["expanded"] < TOTAL
    return roles | middle_result[0], checks+middle_result[1], (plans, middle_result[2])


def controls():
    rng = Random(202612214)
    triples = list(product(range(1, 16), repeat=3))
    checked = 0
    for _ in range(24):
        size = rng.randrange(8, 12)
        ops = [rng.choice(("IMAD", "IMAD.HI", "IADD3", "LEA")) for _ in range(size)]
        regs = [(rng.randrange(8), {rng.randrange(8)}) for _ in range(size)]
        original = tuple(range(size))
        parents, _ = producers(regs, original)
        i = rng.randrange(3, size-4)
        order = original
        if permitted(ops, regs, [0]*size, i):
            order = (*original[:i], i+1, i, *original[i+2:])
        times = []
        for j in original:
            now = times[-1]+gap(ops[j-1], ops[j]) if j else 0
            for p in parents[j]:
                now = max(now, times[p]+4)
            times.append(now)
        distances = [b-a for a, b in zip(times, times[1:])] + [1]
        bounds = limits(ops, order, parents, times, i)
        best = min((sum(t), t) for t in triples if physical(
            ops, order, parents, distances[:i-1]+list(t)+distances[i+2:]))
        assert allocate(bounds) == best
        assert allocate(bounds, best[0]-1) is None
        checked += len(triples)
    assert not physical(["IMAD.HI", "IMAD"], [0, 1], {0: (), 1: ()}, [3, 1])
    assert not physical(["LEA", "IADD3"], [0, 1], {0: (), 1: (0,)}, [3, 1])
    assert not permitted(["LEA", "IMAD"], [(0, set()), (1, set())], [0, 1], 0)
    print("Exhaustive distance triples, negative controls", checked, 3)
    # Independently valid swaps four positions apart shorten the same RAW edge.
    ops = ["LEA"]*12
    ops[2] = ops[3] = "IMAD.HI"
    ops[8] = ops[9] = "IMAD"
    parents = {i: () for i in range(12)}
    parents[8] = (3,)
    for left, right in product(range(2), repeat=2):
        order = list(range(12))
        if left:
            order[3], order[4] = 4, 3
        if right:
            order[7], order[8] = 8, 7
        d = [1]*12
        d[2] = 1 if left else 4
        d[8] = 1 if right else 2
        assert physical(ops, order, parents, d) == (not (left and right))
    cases = strict = 0
    for n in range(2, 8):
        for _ in range(10):
            ops = [rng.choice(("IMAD", "IMAD.HI", "IADD3", "LEA")) for _ in range(n)]
            regs = [(rng.randrange(8), {rng.randrange(8)}) for _ in range(n)]
            parents, _ = producers(regs, range(n))
            cuts = tuple(i for i in range(1, n) if rng.randrange(3) == 0)
            free = [p for p in permutations(range(n)) if legal(ops, regs, p)]
            allowed = [p for p in free if all(set(p[:i]) == set(range(i)) for i in cuts)]
            best = min(finish(ops, p, parents, 4) for p in allowed)
            assert best == solve(ops, regs, 4, PER_RUN, cuts=cuts)[0]
            strict += best > min(finish(ops, p, parents, 4) for p in free)
            cases += 1
    assert strict
    print("Wait-cut cases, strict", cases, strict)


def prices(base, trial, control, experiment):
    optim = (1_245_312, 3_578_784, 2_548_480, 6_713_344)
    for wait in (0, 4, 16, 64):
        reference = tuple(base[r]["distance"]+wait*base[r]["wait"] for r in ROLES)
        test = tuple(trial[r]["distance"]+wait*trial[r]["wait"] for r in ROLES)
        baseline = tuple(c-control[r]["combined"] for c, r in zip(reference, ROLES, strict=True))
        revised = tuple(c-experiment[r]["combined"] for c, r in zip(test, ROLES, strict=True))
        generous = tuple(c-v for c, v in zip(test, optim, strict=True))
        fixed = tuple(c-experiment[r]["high"] for c, r in zip(test, ROLES, strict=True))
        for key, initial, new in (("control", reference, baseline), ("centered", test, revised),
                                  ("matched", baseline, revised), ("best isolated", baseline, generous),
                                  ("fixed waits", baseline, fixed)):
            changes = [100*(1-y/x) for x, y in zip(paired(initial), paired(new), strict=True)]
            assert len(changes) == 352
            print(key, wait, sum(initial)-sum(new), round(100*(1-sum(new)/sum(initial)), 7),
                  round(min(changes), 7), round(max(changes), 7), sum(x<0 for x in changes))


def audit(one, four):
    controls()
    reports = []
    for key in ("control", "both"):
        a = one/(key+"_one")
        b = four/(key+"_four")
        gains, stats, plans = run(a)
        assert (gains, stats, plans) == run(b)
        old = counts(a)
        assert old == counts(b)
        reports.append((old, gains))
        print(key, {r: dict(row) for r, row in gains.items()}, sum(gains.values(), Counter()), dict(stats))
        for cuts in plans:
            print("Exchanges", len(cuts), cuts[:3])
    (base, control), (trial, experiment) = reports
    prices(base, trial, control, experiment)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("one", type=Path)
    cli.add_argument("four", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable schedule assertions")
    audit(args.one, args.four)
