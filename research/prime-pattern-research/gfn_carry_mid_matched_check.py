"""Independent issue-time enumeration for matched interior exchanges."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import groupby, product
from pathlib import Path
import re

from gfn_carry_mid_cost import kernels, middle, opcode, pipeline, target


REG = re.compile(r"(?<![A-Z])R(\d+)")
CHARGE = {"IMAD": 1, "IMAD.HI": 3}
SITES = CHARGE.keys() | {"IADD3", "LEA", "SHF.L.U32", "SHF.R.S32.HI"}
TRIPLES = sorted(product(range(1, 5), repeat=3), key=sum)


def decode(line):
    op, dest, a, b, c = line.replace(",", "").split()
    written = int(REG.fullmatch(dest).group(1))
    reads = {int(r) for r in REG.findall(" ".join((a, b, c)))}
    if op == "IMAD.HI" and REG.fullmatch(c):
        low = int(c[1:])
        assert low % 2 == 0
        reads.add(low+1)
    return CHARGE.get(op, 0), written, tuple(sorted(reads))


def schedule(run, distances=None, source=None, sink=None):
    """Forward simulation via next readable time of each register."""
    ready = {} if source is None else {source: 3}
    previous = issue = encoded = 0
    for pc, (charge, dest, reads) in enumerate(run):
        if pc:
            issue += 1 + (previous if charge else 0)
        for reg in reads:
            issue = max(issue, ready.get(reg, 0))
        if distances is not None:
            if encoded < issue or not 1 <= distances[pc] <= 15:
                return None
            issue = encoded
            encoded += distances[pc]
        ready[dest] = issue+4
        previous = charge
    return max(issue+1, ready.get(sink, 0))


def certificate(old, new):
    # First/last three sites agree. Extra endpoint settings are harmless.
    sources = {r for _, _, reads in new[:3] for r in reads}
    sinks = {d for _, d, _ in new[-3:]}
    return min(schedule(old, source=s, sink=t)-schedule(new, source=s, sink=t)
               for s, t in product([None, *sources], [None, *sinks]))


def retime(run, gaps, i, amount=None):
    if amount is None:
        choices = TRIPLES
    else:
        width = sum(gaps[i-1:i+2])-amount
        choices = ((a, b, width-a-b) for a in range(1, 16) for b in range(1, 16)
                   if 1 <= width-a-b <= 15)
    for local in choices:
        if schedule(run, gaps[:i-1]+local+gaps[i+2:]) is not None:
            return local
    raise AssertionError("no feasible issue assignment")


def allowed(run, waits, i):
    a, x, u = run[i]
    b, y, v = run[i+1]
    return not (a and b or x == y or x in v or y in u or waits[i+1])


@cache
def check(lines, gaps, waits):
    run = tuple(map(decode, lines))
    assert schedule(run, gaps) is not None
    old = schedule(run)
    candidates = Counter()
    options = []
    for i in range(3, len(run)-4):
        if not allowed(run, waits, i):
            continue
        candidates["eligible"] += 1
        swapped = run[:i]+(run[i+1], run[i])+run[i+2:]
        if schedule(swapped) >= old:
            continue
        candidates["earlier"] += 1
        fixed = retime(run, gaps, i)
        before = sum(fixed)
        after = sum(retime(swapped, gaps, i))
        if after >= before:
            continue
        candidates["physical"] += 1
        saving = min(before-after, certificate(run, swapped))
        if saving <= 0:
            continue
        candidates["certified"] += 1
        slack = sum(gaps[i-1:i+2])-before
        revised = retime(swapped, gaps, i, saving)
        matched = retime(swapped, gaps, i, slack+saving)
        options.append((i, saving, revised, fixed, matched))

    # Exhaust the actual small subsets in mask order, preferring to omit the
    # latest position on ties. Verify the joint endpoint condition separately.
    assert len(options) <= 12
    single = max((row[1] for row in options), default=0)
    best = 0
    selected = []
    for mask in range(1, 1 << len(options)):
        choice = [row for j, row in enumerate(options) if mask & (1 << j)]
        if any(right[0]-left[0] < 5 for left, right in zip(choice, choice[1:])):
            continue
        candidates["spaced"] += 1
        amount = sum(row[1] for row in choice)
        if amount > best:
            best, selected = amount, choice
    return single, best, selected, candidates


def census(code, words, roles):
    def movable(pc):
        line = code[pc]
        return opcode(line) in SITES and not line.startswith("@") and line.count(",") == 3

    entries = {target(s) for s in code if opcode(s).startswith(("BRA", "CALL", "BSSY"))}
    totals = Counter()
    checks = Counter()
    plans = []
    for use, positions in groupby(range(len(code)), key=movable):
        if not use:
            continue
        sites = list(positions)
        if len(sites) < 8 or not any(counts[sites[0]] for counts, _ in roles.values()):
            continue
        if entries.intersection(sites[1:]):
            checks["skipped"] += 1
            continue
        checks["regions"] += 1
        raw = [words[j] for j in sites]
        assert all((w >> 46) & 63 == 63 for w in raw)
        gaps = tuple(w >> 41 & 15 for w in raw)
        waits = tuple(w >> 52 & 63 for w in raw)
        lines = tuple(code[j] for j in sites)
        single, best, chosen, trials = check(lines, gaps, waits)
        checks.update(trials)
        if not chosen:
            continue
        order = list(range(len(sites)))
        modified = raw.copy()
        fixed = list(gaps)
        matched = list(gaps)
        for i, credit, local, prior, updated in chosen:
            order[i], order[i+1] = order[i+1], order[i]
            for j, value in enumerate(local, i-1):
                modified[j] = (raw[j] & ~(15 << 41)) | (value << 41)
            fixed[i-1:i+2] = prior
            matched[i-1:i+2] = updated
            plans.append((sites[i], credit, gaps[i-1:i+2], local))
        revised = tuple(w >> 41 & 15 for w in modified)
        assert all((a ^ b) & ~(15 << 41) == 0 for a, b in zip(raw, modified, strict=True))
        assert all(not waits[j] or set(order[:j]) == set(range(j)) for j in order)
        assert sum(gaps)-sum(revised) == best
        assert gaps[:2] == revised[:2] and gaps[-3:] == revised[-3:]
        original = list(map(decode, lines))
        swapped = [original[j] for j in order]
        assert schedule(swapped, revised) is not None
        assert schedule(original, fixed) is not None
        assert schedule(swapped, matched) is not None
        assert sum(fixed)-sum(matched) == best
        assert certificate(original, swapped) >= best
        slack = sum(gaps)-sum(fixed)
        for role, (counts, multiple) in roles.items():
            assert all(counts[j] == counts[sites[0]] for j in sites)
            for key, amount in (("single", single), ("multiple", best), ("slack", slack)):
                totals[key, role] += multiple*counts[sites[0]]*amount
    return totals, checks, plans


def audit(folder):
    grids = []
    for name, code, words in kernels(folder):
        if "6middle" in name:
            center = census(code, words, {"middle": middle(code)})
        else:
            rows = {role: (counts, copies) for role, counts, copies in pipeline(code)}
            grids.append(census(code, words, rows))
    assert len(grids) == 2 and grids[0] == grids[1]
    gains, checks, plans = grids[0]
    return gains+center[0], checks+center[1], plans, center[2]


def controls():
    hi = decode("IMAD.HI R8, R6, R2, R4")
    assert hi[2] == (2, 4, 5, 6)
    source = (0, 5, ())
    other = (1, 7, ())
    assert schedule([source, hi], [3, 1]) is None
    assert schedule([hi, other], [3, 1]) is None
    assert not allowed([source, other], [0, 1], 0)
    assert not allowed([source, hi], [0, 0], 0)
    assert not allowed([hi, source], [0, 0], 0)
    assert not allowed([source, source], [0, 0], 0)
    assert allowed([source, other], [1, 0], 0)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("one", type=Path)
    parser.add_argument("four", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable issue checks")
    controls()
    gains = []
    for arm in ("control", "both"):
        rows = audit(args.one/(arm+"_one"))
        assert rows == audit(args.four/(arm+"_four"))
        savings, checks, pipeline_plans, middle_plans = rows
        print(arm, dict(checks))
        for kind in ("single", "multiple", "slack"):
            by_role = [savings[kind, role] for role in ("carry", "forward", "inverse", "middle")]
            print(kind, by_role, sum(by_role))
            if kind == "multiple":
                gains.append(sum(by_role))
        print("plans", len(pipeline_plans), len(middle_plans))
    print("Matched excess", 13_818_560+gains[0]-gains[1])
    print("Isolated centered excess", 13_818_560+gains[0]-14_085_920)
