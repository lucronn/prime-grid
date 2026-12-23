"""Check fixed separator-exchange witnesses against all external register delays."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import permutations, product
from pathlib import Path
from random import Random

from gfn_carry_mid_cost import MULTIPLY, ROLES, audit as counts, opcode
from gfn_carry_mid_delay import finish, producers
from gfn_carry_mid_exchange import PER_RUN, PREMIUM, TOTAL, legal, solve
from gfn_carry_mid_interleave import SEPARATORS, study
from gfn_carry_mid_match import witness
from gfn_carry_mid_order import registers
from gfn_skip_bank_issue import paired


def interface(regs, order):
    incoming, last = producers(regs, order)
    first = {}
    written = set()
    for i in order:
        dest, reads = regs[i]
        for reg in reads - written:
            first.setdefault(reg, i)
        written.add(dest)
    return incoming, first, last


def schedule(ops, order, edges, start=None, end=None, *, issues=None):
    parents, first, last = edges
    ready = [0]*len(ops)
    for reg, wait in (start or {}).items():
        i = first[reg]
        ready[i] = max(ready[i], wait)
    time = 0
    surcharge = 0
    for i in order:
        if ops[i] in MULTIPLY:
            time += surcharge
        time = max(time, ready[i])
        for j in parents[i]:
            time = max(time, ready[j]+4)
        ready[i] = time
        time += 1
        surcharge = 0
        if ops[i] in MULTIPLY:
            surcharge = 3 if ops[i] == "IMAD.HI" else 1
    if issues is not None:
        issues.extend(ready)
    for reg, extra in (end or {}).items():
        time = max(time, ready[last[reg]]+1+extra)
    return time


def guarantee(ops, regs, order, *, brute=False):
    prior = tuple(range(len(ops)))
    old, new = interface(regs, prior), interface(regs, order)
    assert old[0] == new[0] and old[2] == new[2] and old[1].keys() == new[1].keys()

    def saving(left, right):
        return schedule(ops, prior, old, left, right) - schedule(ops, order, new, left, right)

    entry = set(order[:3])
    exit_sites = set(order[-3:])
    starts = [{}] + [{reg: 3} for reg, i in new[1].items() if i in entry]
    ends = [{}] + [{reg: 3} for reg, i in new[2].items() if i in exit_sites]
    worst = min(saving(a, b) for a, b in product(starts, ends))
    tested = 0
    if brute:
        def inputs(sites):
            return [dict(zip(sites, v, strict=True)) for v in product(range(4), repeat=len(sites))]
        left, right = inputs(old[1]), inputs(old[2])
        tested = len(left)*len(right)
        assert worst == min(saving(a, b) for a, b in product(left, right))
    return worst, tested


def challenge(ops, regs, budget, *, brute=False):
    prior = tuple(range(len(ops)))
    old = interface(regs, prior)
    times = []
    original = schedule(ops, prior, old, issues=times)
    start = {reg: min(3, times[i]) for reg, i in old[1].items()}
    end = {reg: min(3, original-1-times[i]) for reg, i in old[2].items()}
    assert schedule(ops, prior, old, start, end) == original
    written = set()
    entry, tail = [], []
    for i, (dest, reads) in enumerate(regs):
        entry.append(max((start[reg] for reg in reads-written), default=0))
        tail.append(end[dest] if old[2][dest] == i else 0)
        written.add(dest)
    best, n, order = solve(ops, regs, 4, budget, entry=entry, tail=tail)
    if order is None:
        return None, n
    assert schedule(ops, order, interface(regs, order), start, end) == best
    if brute:
        assert best == min(schedule(ops, p, interface(regs, p), start, end)
                           for p in permutations(prior) if legal(ops, regs, p))
    return original-best, n


def controls():
    rng = Random(202612213)
    count = cases = losses = 0
    for n in range(2, 8):
        for _ in range(10):
            ops = [rng.choice(("IMAD", "IMAD.HI", "LEA", "IADD3")) for _ in range(n)]
            regs = [(rng.randrange(3), {rng.randrange(3)}) for _ in ops]
            best, _, order = solve(ops, regs, 4, PER_RUN)
            price = finish(ops, range(n), producers(regs, range(n))[0], 4)
            worst, tested = guarantee(ops, regs, order, brute=True)
            ceiling, _ = challenge(ops, regs, PER_RUN, brute=True)
            assert max(0, worst) <= ceiling <= price-best
            count += tested
            cases += 1
            losses += worst < price-best
    assert losses
    print("Cases, boundary settings, penalties", cases, count, losses)


def sensitivity(base, trial, rows):
    for arm in ("isolated", "robust"):
        for cost in (0, 4, 16, 64):
            original = tuple(base[r]["distance"]+cost*base[r]["wait"] for r in ROLES)
            proposal = tuple(trial[r]["distance"]+cost*trial[r]["wait"]-rows[r][arm] for r in ROLES)
            savings = [100*(1-y/x) for x, y in zip(paired(original), paired(proposal), strict=True)]
            assert len(savings) == 352
            print(arm, cost, sum(original)-sum(proposal), round(100*(1-sum(proposal)/sum(original)), 7),
                  round(min(savings), 7), round(max(savings), 7), sum(v < 0 for v in savings))


def audit(one, four):
    stats = Counter()

    @cache
    def evaluate(run):
        ops = list(map(opcode, run))
        regs = [registers(line, MULTIPLY+SEPARATORS) for line in run]
        parents, _ = producers(regs, range(len(run)))
        old = finish(ops, range(len(run)), parents, 4)
        lower = finish(ops, range(len(run)), parents, 1)-witness(run)[2]
        if old == lower or all(op in MULTIPLY for op in ops):
            return old, 0, 0, 0
        best, n, order = solve(ops, regs, 4, min(PER_RUN, TOTAL-stats["expanded"]))
        stats["expanded"] += n
        assert order is not None and lower <= best <= old
        if best == old:
            return old, 0, 0, 0
        assert len(run) >= 3
        worst, _ = guarantee(ops, regs, order)
        assert worst <= old-best
        stats["changed"] += 1
        stats["lost"] += worst < old-best
        stats["fallback"] += worst <= 0
        ceiling, n = challenge(ops, regs, min(PER_RUN, TOTAL-stats["challenge"]))
        stats["challenge"] += n
        if ceiling is None:
            stats["caps"] += 1
            ceiling = old-best
        assert max(0, worst) <= ceiling <= old-best
        return old, old-best, max(0, worst), ceiling

    def inspect(run):
        return evaluate(tuple(run))

    metrics = ("isolated", "robust", "ceiling")
    rows = study(one/"both_one", inspect, metrics)
    assert rows == study(four/"both_four", inspect, metrics)
    total = sum(rows.values(), Counter())
    assert total["isolated"] == 14_085_920
    base, trial = counts(one/"control_one"), counts(one/"both_one")
    assert base == counts(four/"control_four") and trial == counts(four/"both_four")
    assert sum(trial[r]["distance"]-base[r]["distance"] for r in ROLES) == PREMIUM
    print("Search", dict(stats))
    for role, row in (rows | {"total": total}).items():
        print(role, *(row[key] for key in metrics))
    print("Wait cost, aggregate savings, %, peak min %, max %, losses")
    sensitivity(base, trial, rows)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("one", type=Path)
    cli.add_argument("four", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable boundary comparisons")
    controls()
    audit(args.one, args.four)
