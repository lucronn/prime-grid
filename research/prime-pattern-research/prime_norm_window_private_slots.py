"""Exact small-cycle checks and rational upper bounds for the slot price."""

from fractions import Fraction as F
from itertools import product
from math import isqrt, prod


PRICE = F(437, 1000)
S = F(17569, 10**6)


def upper_root(value):
    """Upper endpoint of a rational interval of width 10^-20."""
    assert value >= 0
    scale = 10**20
    return F(1 + isqrt(value.numerator * scale**2 // value.denominator), scale)


def display_upper(value):
    scaled = -(-value * 10**12 // 1)
    return f"{scaled // 10**12}.{scaled % 10**12:012d}"


def second_moment(count):
    """Upper bound for the squared fraction missed by a whole bundle."""
    floor = 1 - 2*S
    linear = count * floor**(count-1)
    remainder = (1-S)**count - floor**count - linear*S
    return floor**count + linear*S**2 + 15*S**2*remainder


def price_bound(count):
    others = count - 1
    outside = (1-S)**others
    floor = (1-2*S)**others
    increment = 13*(second_moment(others) - floor + F(1, 2**22))
    assert increment >= 2*(outside**2 - floor)
    variance = increment - (outside**2 - floor)
    excess = outside - PRICE
    upper_tail = (excess + upper_root(excess**2 + variance))/2
    multiple = 1 - (1-S)**count - count*S*outside
    return (multiple + count*S*upper_tail)/(1-PRICE)


def physical_bounds():
    budget = 32*S
    assert PRICE <= 1-budget
    print("large small mean_cap gross with_trim")
    for large in range(30, 36):
        small = 56 - large
        mean = price_bound(large)
        x = mean - budget/2
        y = 1 - (1-S)**small - budget/2
        variance = large*S**2/8 + second_moment(small) - (1-S)**(2*small)
        cross = upper_root(((x-y)**2 + variance)*((x+y)**2 + variance))
        gross = budget - budget**2/4 + (x*x + y*y + variance + cross)/2
        # H > 2^124 and 7,340,032 < 2^23.
        total = gross + F(1, 2**17) + F(1, 2**100)
        assert (total < F(1, 2)) == (large <= 34)
        print(large, small, *map(display_upper, (mean, gross, total)))


def packing_check():
    # At fixed y >= budget/2 all remaining bundles get one union bound.
    count = wrong_price = 0
    for budget_units in range(2, 29):
        budget = F(budget_units, 50)
        half = budget/2
        baseline = budget - half**2
        for used in range(budget_units + 1):
            x = F(used, 50)
            for hits in range((budget_units + 1)//2, used + 1):
                y = F(hits, 50)
                actual = y + (1-y)*(budget-x)
                cap = (y-PRICE*x)/(1-PRICE)
                assert actual <= baseline + max(0, cap-half)**2
                excessive = F(95, 100)
                wrong = (y-excessive*x)/(1-excessive)
                wrong_price += actual > baseline + max(0, wrong-half)**2
                count += 1
    assert wrong_price
    print("packing", count, "excessive price failures", wrong_price)


def small_cycles():
    size = 8
    slots = ((0, 1), (1, 2), (0, 3), (0, 3), (0,), ())
    slot_cap = 2
    quartets = range(3)
    indices = range(len(slots))
    base = [set(slots[2*i]) | set(slots[2*i+1]) for i in quartets]
    shifts = list(product(range(size), repeat=3))
    costs = [PRICE.numerator * slot_cap * mask.bit_count() for mask in range(64)]
    unit = PRICE.denominator
    # The padded complement takes values 0 or 4/(8-|union|).
    scale = 105
    complement = [[0 if x in group else 4*scale//(size-len(group))
                   for x in range(size)] for group in base]
    assert all(sum(row) == 4*scale for row in complement)
    scores = []
    moments = [[] for _ in slots]
    multiple_sum = 0
    wrong_count = 0
    for offsets in shifts:
        moved = [tuple((x+offsets[a//2]) % size for x in slots[a]) for a in indices]
        masks = [sum(1 << x for x in row) for row in moved]
        miss = [[row[(x-offsets[i]) % size] for x in range(size)]
                for i, row in enumerate(complement)]
        unique = [[prod(miss[j][x] for j in quartets if j != i)
                   for x in range(size)] for i in quartets]
        multiple = 0
        for x in range(size):
            none = prod(row[x] for row in miss)
            one = sum((scale-miss[i][x])*unique[i][x] for i in quartets)
            multiple += scale**3 - none - one
        multiple_sum += multiple
        bound = multiple * unit
        for a, row in enumerate(moved):
            exclusive = sum(unique[a//2][x] for x in row)
            moments[a].append(exclusive)
            bound += scale*max(0, exclusive*unit - PRICE.numerator*slot_cap*scale**2)
        unions = [0]
        for sites in masks:
            unions += [existing | sites for existing in unions]
        best = max(sites.bit_count()*unit - costs[mask]
                   for mask, sites in enumerate(unions))
        assert best*scale**3 <= bound
        scores.append(F(best, size*(unit-PRICE.numerator)))
        wrong_count += sum(map(len, moved)) != unions[-1].bit_count()
    assert wrong_count
    assert F(multiple_sum, len(shifts)*size*scale**3) == F(1, 2)
    mean = sum(scores)/len(scores)
    variance = sum((value-mean)**2 for value in scores)/len(scores)
    assert variance <= F(3, 8)*F(1, 2)**2
    for i in quartets:
        for value in range(size):
            fixed = [score for score, offset in zip(scores, shifts) if offset[i] == value]
            assert sum(fixed)/len(fixed) == mean
        for others in product(range(size), repeat=2):
            varying = [score for score, offset in zip(scores, shifts)
                       if offset[:i]+offset[i+1:] == others]
            assert max(varying)-min(varying) <= F(1, 2)
    missing_lag = 0
    for a, row in enumerate(slots):
        norm = slot_cap*scale**2
        first = F(sum(moments[a]), len(shifts)*norm)
        second = F(sum(v*v for v in moments[a]), len(shifts)*norm**2)
        assert first == F(len(row), 4*slot_cap)
        predicted = diagonal = F(0)
        for x, y in product(row, repeat=2):
            term = F(1, slot_cap**2)
            for i in quartets:
                if i != a//2:
                    q = complement[i]
                    corr = sum(q[z]*q[(z+y-x) % size] for z in range(size))
                    term *= F(corr, size*scale**2)
            predicted += term
            if x == y:
                diagonal += term
        assert second == predicted
        missing_lag += second != diagonal
    assert missing_lag
    print("shifts", len(shifts), "subsets", len(shifts)*64,
          "variance", variance, "duplicate failures", wrong_count,
          "missing lag failures", missing_lag)


if __name__ == "__main__":
    small_cycles()
    packing_check()
    physical_bounds()
