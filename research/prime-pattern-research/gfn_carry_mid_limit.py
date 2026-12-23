"""A stable-merge lower bound from immediate register dependences."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from pathlib import Path
from random import Random

from gfn_carry_mid_cost import MULTIPLY, kernels, middle, opcode, pipeline
from gfn_carry_mid_free import MOVABLE, stretches
from gfn_carry_mid_order import registers


def constraints(run):
    """Return two chains, required opposite-chain prefixes, and true producers."""
    chains = [[], []]
    needs = []
    latest = {}
    uses = []
    for i, (weight, dest, reads) in enumerate(run):
        side = int(bool(weight))
        prior = chains[1-side]
        required = 0
        for j in reversed(range(len(prior))):
            _, old, inputs = run[prior[j]]
            if dest == old or dest in inputs or old in reads:
                required = j+1
                break
        needs.append(required)
        chains[side].append(i)
        uses.append({latest[r] for r in reads if r in latest})
        latest[dest] = i
    return chains, needs, uses


def edge(run, before, after):
    return 1+run[before][0] if run[after][0] else 1


def actual(run, uses, order, delay, span=None):
    """Take the longest weighted path in the original order, charging all edges."""
    issued, positions = {}, {}
    for k, i in enumerate(order):
        time = issued[order[k-1]]+edge(run, order[k-1], i) if k else 0
        for source in uses[i]:
            if span is None or k-positions[source] <= span:
                time = max(time, issued[source]+delay)
        issued[i] = time
        positions[i] = k
    return time+1


def relaxed(run, chains, needs, uses, delay, span):
    """Retain only producer constraints from the previous one or two sites."""
    reached = {(0, 0, None, None, 0): 0}
    for _ in run:
        expanded = {}
        for (a, b, previous, prior, distance), time in reached.items():
            for side, left, right in ((0, a, b), (1, b, a)):
                if left == len(chains[side]):
                    continue
                i = chains[side][left]
                if right < needs[i]:
                    continue
                gap = edge(run, previous, i) if previous is not None else 1
                if previous in uses[i]:
                    gap = max(gap, delay)
                if prior in uses[i]:
                    gap = max(gap, delay-distance)
                memory = (previous, gap) if span==2 else (None, 0)
                key = (a+1-side, b+side, i, *memory)
                expanded[key] = min(expanded.get(key, time+gap), time+gap)
        reached = expanded
    return min(reached.values())


def half_charge(run, chains, needs, uses):
    """Charge a triple deficit at half price, minimizing over incoming edges."""
    def price(x, y):
        if x is None:
            return 1
        return 4 if x in uses[y] else edge(run, x, y)

    reached = {(0, 0, None): (0, [None])}
    for _ in run:
        expanded = {}
        for (a, b, y), (cost, incoming) in reached.items():
            for side, left, right in ((0, a, b), (1, b, a)):
                if left == len(chains[side]):
                    continue
                z = chains[side][left]
                if right < needs[z]:
                    continue
                gap = price(y, z)
                deficit = min(max(0, 4-price(x, y)-gap) if x in uses[z] else 0
                              for x in incoming)
                candidate = cost+2*gap+deficit
                key = (a+1-side, b+side, z)
                old, sources = expanded.get(key, (candidate, []))
                # Both possible predecessor sites count, including costlier prefixes.
                expanded[key] = min(old, candidate), sources+[y]
        reached = expanded
    return (min(cost for cost, _ in reached.values())+1)//2


def controls():
    """Direct position enumeration independent of the two chain-prefix constraints."""
    rng = Random(20261221)
    tested = valid = rejected = strengthened = incomplete = 0
    for size in range(2, 10):
        for n in range(1, size):
            for _ in range(12):
                products = set(rng.sample(range(size), n))
                run = [(rng.choice((1, 3)) if i in products else 0, rng.randrange(7),
                        {rng.randrange(7), rng.randrange(7)}) for i in range(size)]
                chains, needs, uses = constraints(run)
                arcs = []
                for i, j in combinations(range(size), 2):
                    _, a, r = run[i]
                    _, b, s = run[j]
                    if a==b or a in s or b in r:
                        arcs.append((i, j))
                candidates = []
                for slots in combinations(range(size), n):
                    order = [None]*size
                    for pos, i in zip(slots, sorted(products), strict=True):
                        order[pos] = i
                    others = iter(i for i in range(size) if i not in products)
                    order = [next(others) if i is None else i for i in order]
                    if any(order.index(i)>order.index(j) for i, j in arcs):
                        rejected += 1
                        continue
                    candidates.append(tuple(actual(run, uses, order, 4, span) for span in (1, 2, None)))
                valid += len(candidates)
                best = tuple(map(min, zip(*candidates, strict=True)))
                assert best[0] == relaxed(run, chains, needs, uses, 4, 1)
                assert best[1] == relaxed(run, chains, needs, uses, 4, 2)
                fractional = half_charge(run, chains, needs, uses)
                assert best[0] <= fractional <= best[1] <= best[2]
                strengthened += fractional > best[0]
                incomplete += best[1] < best[2]
                tested += 1
    assert min(rejected, strengthened, incomplete) > 0
    print("Runs, legal, illegal, strengthened, missing distant edge",
          tested, valid, rejected, strengthened, incomplete)


KEYS = ("base", "extra", "one", "half", "two")


def prices(run):
    chains, needs, uses = constraints(run)
    if not all(chains):
        return (0,)*len(KEYS)
    old = [actual(run, uses, range(len(run)), d) for d in (1, 4)]
    lower = [relaxed(run, chains, needs, uses, d, s) for d, s in ((1, 1), (4, 1), (4, 2))]
    fractional = half_charge(run, chains, needs, uses)
    assert lower[0] <= lower[1] <= fractional <= lower[2] <= old[1]
    return old[0]-lower[0], old[1]-old[0], old[1]-lower[1], old[1]-fractional, old[1]-lower[2]


def estimate(code, counts, copies):
    total = Counter()
    for begin, end in stretches(code, counts):
        run = []
        for line in code[begin:end]:
            op = opcode(line)
            weight = 3 if op == "IMAD.HI" else int(op in MULTIPLY)
            run.append((weight, *registers(line, MOVABLE)))
        for key, value in zip(KEYS, prices(run), strict=True):
            total[key] += value*counts[begin]*copies
    return total


def analyze(folder):
    grids = []
    for name, code, _ in kernels(folder):
        if "6middle" in name:
            center = estimate(code, *middle(code))
        else:
            grids.append({role: estimate(code, counts, copies)
                          for role, counts, copies in pipeline(code)})
    assert len(grids)==2 and grids[0]==grids[1]
    return dict(grids[0], middle=center)


def audit(one, four):
    controls()
    rows = analyze(one/"both_one")
    assert rows == analyze(four/"both_four")
    total = sum(rows.values(), Counter())
    assert total["base"] == 13_070_464 and total["extra"] == 3_647_328
    print("Role, adjacency saving, old extra, one, half, two neighbor ceilings")
    for key, row in dict(rows, total=total).items():
        print(key, *(row[k] for k in KEYS))
    print("Target minus ceilings", *(13_818_560-total[k] for k in KEYS[2:]))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("one", type=Path)
    cli.add_argument("four", type=Path)
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable all checks")
    audit(args.one, args.four)
