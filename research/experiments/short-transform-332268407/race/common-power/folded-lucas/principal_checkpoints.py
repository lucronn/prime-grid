"""Check product bounds with exact finite-group searches and integer presentations."""

from itertools import combinations, combinations_with_replacement, product
from math import prod
from random import Random
from time import process_time

from flint import fmpz, fmpz_mat

from proth_eta import EXPONENT


def product_floor(offsets, supplied):
    """Arbitrary independent starting units. Free copies, inversion and signs."""
    gaps = sorted((b-a for a, b in zip(offsets, offsets[1:])), reverse=True)
    return sum(gaps[supplied-1:])


def exhaustive_cost(p, k, offsets, supplied, limit):
    """Compute exact minima by searching sets of actual residues, modulo inversion and sign."""
    def representative(x):
        inv = pow(x, -1, p)
        return min(x, inv, p-x, p-inv)

    classes = sorted({representative(x) for x in range(1, p)})
    mask = {x: 1 << i for i, x in enumerate(classes[1:])}
    mask[1] = 0
    active = classes[1:]
    targets = {representative(pow(3, k << j, p)) for j in offsets}
    assert 1 not in targets and len(targets) == len(offsets)
    needed = sum(mask[x] for x in targets)
    moves = {}
    for a, b in combinations_with_replacement(active, 2):
        outputs = (mask[representative(a*b % p)] |
                   mask[representative(a*pow(b, -1, p) % p)])
        moves[mask[a], mask[b]] = outputs

    # Preloading exactly the allowed number of classes subsumes all smaller supplies.
    level = {sum(bits) for bits in combinations((mask[x] for x in active), supplied)}
    checked = 0
    for cost in range(limit+1):
        checked += len(level)
        if any(state & needed == needed for state in level):
            return cost, checked
        if cost == limit:
            break
        following = set()
        for state in level:
            members = []
            rest = state
            while rest:
                bit = rest & -rest
                members.append(bit)
                rest -= bit
            for pair in combinations_with_replacement(members, 2):
                new = moves[pair] & ~state
                while new:
                    bit = new & -new
                    following.add(state | bit)
                    new -= bit
        level = following
    raise AssertionError("No feasible circuit in the search range")


def check_small_fields():
    count = checked = 0
    for p, k, offsets in (
        (17, 2, (0, 1)),
        (41, 5, (0, 1)),
        (353, 11, (0, 1, 3)),
        (353, 11, (0, 2, 3)),
        (257, 2, (0, 2, 4)),
        (257, 2, (0, 3, 4)),
    ):
        assert fmpz(p).is_prime()
        order = (p-1)//k
        assert order & (order-1) == 0 and pow(3, (p-1)//2, p) == p-1
        assert 2 << offsets[-1] < order
        costs = []
        for supplied in range(1, len(offsets)+1):
            bound = product_floor(offsets, supplied)
            got, size = exhaustive_cost(p, k, offsets, supplied, bound)
            assert got == bound
            costs.append(got)
            checked += size
            count += 1
        print("p, k, offsets, exact minima", p, k, offsets, costs)
    print("field cases, states across all BFS levels", count, checked)


def torsion_exponent(rows):
    """Largest nonzero Smith invariant, one for a free presentation."""
    mat = fmpz_mat(rows)
    rank = mat.rank()
    return int(mat.snf()[rank-1, rank-1]) if rank else 1


def small_presentations():
    # All three-column rows with at most three signed terms, up to reversing the row.
    rows = [r for r in product(range(-3, 4), repeat=3)
            if 0 < sum(map(abs, r)) <= 3 and next(x for x in r if x) > 0]
    checked = largest = 0
    for rules in combinations(rows, 3):
        exponent = torsion_exponent(rules)
        assert exponent <= 17*2**3
        checked += 1
        largest = max(exponent, largest)
    print("three-generator presentations and largest exponent", checked, largest)

    # Disjoint exceptional blocks, plus a common h whose coefficients need not agree.
    # Anchor length 1 is 3x. A longer directed cycle gives determinant 2^l+1 in magnitude.
    lengths = (1, 2, 3, 5)
    copies = 4
    size = sum(lengths)*copies
    block = []
    index = 0
    for length in lengths:
        for _ in range(copies):
            for i in range(length):
                row = [0]*(size+1)
                row[index+i] = 2
                sign = 1 if i+1 == length else -1
                row[index+(i+1) % length] += sign
                row[-1] = (index+i) % 5 - 2
                block.append(row)
            index += length
    block.append([0]*size+[7])
    det = abs(int(fmpz_mat(block).det()))
    assert det == 7*prod(((1 << ell)+1)**copies for ell in lengths)
    divisor = prod(((1 << ell)+1)**(copies-2) for ell in lengths)
    exponent = torsion_exponent(block)
    assert det % (divisor*exponent) == 0
    print("cyclic blocks, determinant, torsion exponent, common divisor", size, det,
          exponent, divisor)

    rng = Random(332192807)
    for _ in range(1000):
        dim = rng.randrange(2, 11)
        gates = rng.randrange(0, 11)
        # Coordinates 0 and 1 are the sign and the shift generator.
        rules = [[2]+[0]*(dim-1)]
        shift = 1
        for _ in range(rng.randrange(1, 14)):
            row = [0]*dim
            row[0] = rng.randrange(2)
            power = rng.randint(-30, 30)
            row[1] += power
            shift += abs(power)
            for _ in range(2):
                row[rng.randrange(dim)] += rng.choice((-1, 1))
            rules.append(row)
        for _ in range(gates):
            row = [0]*dim
            row[0] = rng.randrange(2)
            for _ in range(3):
                row[rng.randrange(dim)] += rng.choice((-1, 1))
            rules.append(row)
        exponent = torsion_exponent(rules)
        assert exponent <= 68*(gates+1)*15*shift*(1 << gates)
    print("random signed and shifted presentations", 1000)


def target_costs():
    offsets = list(range(0, EXPONENT-1, 110_000))
    print("m, checkpoints, last offset, baseline/110000 floor",
          EXPONENT, len(offsets), offsets[-1], (EXPONENT-1)//110_000)
    for supplied in (1, 2, 32, 512, 2048, 3018, 3019, 3020):
        cost = product_floor(offsets, supplied)
        print("supplied, minimum, lower bound with 1+S <= 2^107",
              supplied, cost, max(0, cost-107))
    assert len(offsets) == 3020
    # Verify loose bit bounds without constructing any candidate.
    assert 68*(1 << 30)*15*(1 << 107) < 1 << 148
    assert 30+4+107+2*((1 << 29)+2) < 1 << 31
    assert (1 << 78)*(1 << 31)+(1 << 29)+148+(1 << 78) < 1 << 110
    assert (1 << 120)//120 > 1 << 110
    print("formal order bits, conservative product floor")
    for bits in (83_048_202, 110_730_946, 136_279_840, EXPONENT):
        print(bits, bits-268)


if __name__ == "__main__":
    started = process_time()
    check_small_fields()
    small_presentations()
    target_costs()
    print("CPU seconds", round(process_time()-started, 4))
