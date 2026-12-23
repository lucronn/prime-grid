"""Minimum adjacency charge under free permutations of straight-line arithmetic."""

from argparse import ArgumentParser
from collections import Counter
from itertools import product
from pathlib import Path

from gfn_carry_mid_cost import kernels, middle, opcode, pipeline, target


WEIGHTS = {"IMAD": 1, "IMAD.HI": 3}
MOVABLE = WEIGHTS.keys() | {"IADD3", "LEA", "SHF.L.U32", "SHF.R.S32.HI"}


def optimum(low, high, separators, left=0, right=False):
    """Include the fixed left predecessor's charge and the last movable site's."""
    if low+high == 0:
        return left if not separators and right else 0

    def cost(capacity):
        return max(0, low+high-capacity) + 2*max(0, high-capacity)

    slots = separators + 1 - int(right)
    first_multiply = left + cost(slots)
    if not separators:
        return first_multiply
    return min(first_multiply, cost(slots-1))


def exhaustive():
    """Group all ternary words by their multiset and two outside conditions."""
    best = {}
    checked = 0
    for size in range(1, 10):
        for word in product((0, 1, 3), repeat=size):
            interior = sum(a for a, b in zip(word, word[1:]) if b)
            counts = word.count(1), word.count(3), word.count(0)
            for left, right in product((0, 1, 3), (False, True)):
                value = interior + left*bool(word[0]) + word[-1]*right
                key = (*counts, left, right)
                best[key] = min(best.get(key, value), value)
                checked += 1
    assert all(optimum(*key) == value for key, value in best.items())
    failures = sum(optimum(*key[:3]) != value for key, value in best.items())
    assert failures > 0
    print("Words with boundaries, minima, boundary-blind failures", checked, len(best), failures)


def stretches(code, counts):
    entries = {target(s) for s in code if opcode(s).startswith(("BRA", "BSSY", "CALL"))}
    begin = None
    for pc, line in enumerate(code):
        # The extra operands of the other IADD3 and LEA spellings write predicates.
        movable = (counts[pc] > 0 and opcode(line) in MOVABLE
                   and not line.startswith("@") and line.count(",") == 3)
        if begin is not None and (not movable or pc in entries or counts[pc] != counts[begin]):
            yield begin, pc
            begin = None
        if movable and begin is None:
            begin = pc
    assert begin is None


def census(code, counts, repeats):
    weights = [WEIGHTS.get(opcode(s), 0) for s in code]
    result = Counter()
    result["observed"] = sum(counts[pc]*repeats*value for pc, value in enumerate(weights[:-1])
                             if weights[pc+1])
    prior_end = -1
    for begin, end in stretches(code, counts):
        # Reject coupled stretches. A shared movable boundary requires a joint minimum.
        assert begin > prior_end
        prior_end = end
        assert not weights[end] and not (begin and counts[begin-1] and weights[begin-1])
        word = weights[begin:end]
        low, high, separators = word.count(1), word.count(3), word.count(0)
        result["stretches"] += 1
        result["mixed"] += bool((low+high) and separators)
        n = counts[begin]*repeats
        result["interior"] += n*sum(a for a, b in zip(word, word[1:]) if b)
        result["minimum"] += n*optimum(low, high, separators)
    assert result["observed"] == result["interior"]
    return result


def audit(folder):
    pipes = []
    centers = []
    for name, code, _ in kernels(folder):
        if "6middle" in name:
            centers.append(census(code, *middle(code)))
        else:
            pipes.append({role: census(code, counts, repeats)
                          for role, counts, repeats in pipeline(code)})
    assert len(pipes) == 2 and pipes[0] == pipes[1] and len(centers) == 1
    return dict(pipes[0], middle=centers[0])


def compare(one, four):
    rows = audit(one/"both_one")
    assert audit(four/"both_four") == rows
    total = sum(rows.values(), Counter())
    assert total["observed"] == 75_780_096
    print("Role, stretches, mixed, observed, minimum, reduction")
    for role, row in dict(rows, total=total).items():
        print(role, row["stretches"], row["mixed"], row["observed"], row["minimum"],
              row["observed"]-row["minimum"])
    for key in ("middle", "total"):
        row = rows["middle"] if key == "middle" else total
        print(key, "margin over gap", row["observed"]-row["minimum"]-13_818_560)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("one", type=Path)
    parser.add_argument("four", type=Path)
    args = parser.parse_args()
    exhaustive()
    compare(args.one, args.four)
