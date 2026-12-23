"""Check a six-call decoder using small unions of children on collisions."""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from math import comb

from quadratic_queries import LIVE, SMALL, codebook, reduced_rows

BRANCHES = 17
WEIGHTS = [0] + [pow(7, j, SMALL) for j in range(BRANCHES-1)]


def covering(subsets):
    possible = sorted({d for digits in subsets for d in digits})
    for width in (1, 2, 3):
        for choice in combinations(possible, width):
            if all(1 <= sum(d in choice for d in digits) <= 3 for digits in subsets):
                return choice
    raise AssertionError(("no admissible continuation", subsets))


def branches():
    by_value = {}
    duplicates = defaultdict(list)
    for digits in combinations_with_replacement(range(BRANCHES), 6):
        value = sum(WEIGHTS[d] for d in digits) % SMALL
        nonzero = tuple(d for d in digits if d)
        if value in by_value:
            if not duplicates[value]:
                duplicates[value].append(by_value[value])
            duplicates[value].append(nonzero)
        else:
            by_value[value] = nonzero
    assert not by_value[0] and 0 not in duplicates
    decisions = {value: (digits[0] if digits else 0,) for value, digits in by_value.items()}
    corrections = {value: covering(subsets) for value, subsets in duplicates.items()}
    decisions.update(corrections)
    # A second enumeration uses explicit lengths, exact integer weights and no padding.
    three = {}
    count = 0
    witnesses = []
    for h in range(7):
        for digits in combinations_with_replacement(range(1, BRANCHES), h):
            count += 1
            value = sum(7**(d-1) for d in digits) % SMALL
            if h <= 3:
                assert value not in three
                three[value] = (digits[0] if digits else 0,)
            if value in duplicates:
                assert digits in duplicates[value]
                choice = decisions[value]
                assert 1 <= sum(d in choice for d in digits) <= 3
                # Distinct real ranks with the prescribed lowest digits.
                witnesses.append([j*BRANCHES+d for j, d in enumerate(digits)])
            else:
                assert by_value[value] == digits
                assert decisions[value][0] in digits or not digits
    assert count == comb(22, 6)
    largest = max(len(choice) for choice in decisions.values())
    print("Inputs, responses, collision groups, affected, maximum width", count,
          len(decisions), len(corrections), len(witnesses), largest)
    first = min(corrections)
    print("First ambiguity", first, duplicates[first], corrections[first])
    return decisions, corrections, three, witnesses, largest


def select(hits, broad, corrections, three, final, prefix):
    domain = LIVE
    charged = 0
    narrow = False
    path = []
    for weights, table in prefix:
        radix = len(weights)
        value = sum(weights[i % radix] for i in hits) % SMALL
        digit = table[value]
        hits = [i//radix for i in hits if i % radix == digit]
        rows = (domain+radix-1)//radix
        charged += domain-rows
        domain = rows
        path.append((radix, (digit,)))
    for _ in range(5-len(prefix)):
        value = sum(WEIGHTS[i % BRANCHES] for i in hits) % SMALL
        choice = (three if narrow else broad)[value]
        if not narrow and value in corrections:
            narrow = True
        width = len(choice)
        step = (domain+BRANCHES-1)//BRANCHES
        charged += domain-step
        domain = width*step
        hits = [width*(i//BRANCHES) + choice.index(i % BRANCHES)
                for i in hits if i % BRANCHES in choice]
        assert hits and (not narrow or len(hits) <= 3)
        path.append((BRANCHES, choice))
    weights, table = final[narrow]
    assert domain <= len(weights)
    charged += domain-1
    picked = table[sum(weights[i] for i in hits) % SMALL]
    assert picked in hits
    for radix, choice in reversed(path):
        row, column = divmod(picked, len(choice))
        picked = radix*row + choice[column]
    return picked, charged


def verify(data, final, prefix):
    broad, corrections, three, witnesses, largest = data
    stride = 1
    for weights, _ in prefix:
        stride *= len(weights)
    first_split = stride*BRANCHES
    limit = LIVE-1+(largest-1)*((LIVE+first_split-1)//first_split)
    cases = [[0], [LIVE-1], [0, LIVE-1], [LIVE-1-17*j for j in range(6)]]
    # Zero digits delay the first ambiguous response until the chosen level.
    for power in range(5-len(prefix)):
        for ranks in witnesses:
            group = [i*stride*BRANCHES**power for i in ranks]
            assert max(group) < LIVE
            cases.append(group)
    rows = reduced_rows()
    for h in range(1, len(rows)+1):
        for subset in combinations(rows, h):
            ranks = [i % LIVE for i, _, d in subset if d == 0]
            if ranks:
                cases.append(ranks)
    maximum = 0
    for hits in cases:
        result, charged = select(hits, broad, corrections, three, final, prefix)
        assert result in hits and charged <= limit
        maximum = max(maximum, charged)
    print("Cases, largest charge, cap, seconds per term", len(cases), maximum,
          limit, 26_935_000/limit)


def main():
    data = branches()
    eleven = codebook(SMALL, 11, 6)
    fourteen = codebook(SMALL, 14, 6, [17])
    thirty = codebook(SMALL, 30, 3)
    assert eleven and fourteen and thirty
    verify(data, [eleven, thirty], [])
    verify(data, [fourteen, thirty], [fourteen, fourteen])


if __name__ == "__main__":
    main()
