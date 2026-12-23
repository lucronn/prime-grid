"""Compare quadratic projection schedules with the shifted parity arithmetic."""

from collections import Counter
from dataclasses import dataclass
from functools import cache
from itertools import product
from math import gcd, log2, prod

from gfn_discovery_odd_189_cost import B, EARLY_YEARS, optimum, reference
from gfn_discovery_smooth_bound import cheapest, square
from gfn_discovery_smooth_maps import CONTROL, partitions
from gfn_discovery_smooth_quadratic import FIELDS, GROUP, check_counts, scales
from gfn_discovery_smooth_twist import ADOPTED, HALF, K, arithmetic, late_bill


R = prod(GROUP)
H = 4
WORDS = R*H*len(FIELDS)
WORK = float(arithmetic())
EXTRA = float(late_bill(4*HALF)-late_bill(HALF))
BASE = float(ADOPTED)-EARLY_YEARS-float(late_bill(HALF))
SCALE = (44+log2(HALF))/B
OLD, _ = optimum(BASE*SCALE, 1, 21)
PARTITIONS = tuple(partitions(GROUP))


@dataclass(frozen=True)
class Count:
    constants: int = 0
    sums: int = 0

    def __add__(self, other):
        return Count(self.constants+other.constants, self.sums+other.sums)

    def __mul__(self, copies):
        return Count(self.constants*copies, self.sums*copies)

    def cost(self, fee):
        return 3*self.constants+fee*self.sums


def choose(rows, fee):
    return min(rows, key=lambda counts: (counts.cost(fee), counts.constants))


@cache
def shapes(group):
    result = Counter()
    for signs in product((0, 1, -1), repeat=len(group)):
        sizes = [(q-1)//2 for q, s in zip(group, signs) if s]
        neg = sum(s < 0 and (q-1) % 4 == 0 for q, s in zip(group, signs))
        factors = tuple(sum(a % d == 0 for a in sizes) for d in (2, 3, 5))
        assert prod(sizes) == prod(d**n for d, n in zip((2, 3, 5), factors))
        result[*factors, neg] += 1
    return result


@cache
def scale_cost(values, fee, p):
    """Parity normalization is free in the central form. Only charge the ratios."""
    chains = {1: 0, 2: 1, 3: 2, 4: 2, 5: 3, 6: 3, 8: 3, 9: 4, 12: 4, 16: 4, 27: 6}
    options = []
    for scale in set(values):
        inv = pow(scale, -1, p)
        bill = Count()
        for value in values:
            x = value*inv % p
            length = chains.get(min(x, p-x))
            bill += Count(0, length) if length is not None and length*fee <= 3 else Count(1)
        options.append(bill)
    return choose(options, fee)


@cache
def merge(labels, fee):
    """One joint conjugate split of a tensor of k quadratic factors."""
    k = len(labels)
    if k <= 1:
        return Count()
    costs = set()
    for p in FIELDS:
        mus = scales(p)[2]
        fields = [[], []]
        for mask in product((0, 1), repeat=k):
            degree = sum(mask)
            v = (-3)**(degree//2)*prod(mus[label] for label, bit in zip(labels, mask) if bit)
            fields[degree % 2].append(v % p)
        costs.add(sum((scale_cost(tuple(row), fee, p) for row in fields), Count()))
    assert len(costs) == 1
    return costs.pop()+Count(0, (k-1)*(1 << k))


def core(k):
    """Tensor of (x,y,x+y) followed by one scalar per entry and a transpose."""
    return Count(3**k, 3*(3**k-2**k))


@cache
def middle(labels, negative, fee, mode):
    """Both directions of the inner projection plus the central block."""
    size = 1 << len(labels)
    if mode == "tensor":
        alternatives = [tuple((x,) for x in labels)]
    elif mode == "split":
        alternatives = [(labels,)] if labels else [()]
    else:
        alternatives = partitions(labels)
    bills = []
    for groups in alternatives:
        joins = Count()
        for group in groups:
            joins += merge(group, fee)*(size >> len(group))
        copies = size >> len(groups)
        center = core(len(groups))*copies
        if not negative:
            bills.append(joins*2+center)
            continue
        # Two copies. Apply one i multiplier per corresponding word and a butterfly.
        bills.append(joins*4+center*2+Count(size, 2*size)*2)
        if mode == "hybrid":
            # Leave the last formal I^2=-1 in the tensor of central forms.
            bills.append(joins*4+core(len(groups)+1)*copies)
    return choose(bills, fee)


def odd_inputs(d, n, lines):
    """One-way cost, output types and multiplicities per odd prime power."""
    if not n:
        return Count(), {(): 1}
    unit = Count(0, 5) if d == 3 else Count(2, 15)
    labels = (0,) if d == 3 else (1, 2)
    if lines:
        directions = (d**n-1)//(d-1)
        fibers = (d**n-d)*directions
        if d == 3 and n == 3:
            fibers = 4*18+13*6
        price = unit*directions+Count(0, fibers-directions+1)
        types = {(): 1}
        types.update({(i,): directions for i in labels})
        return price, types
    types = Counter(tuple(sorted(i for i in inputs if i >= 0))
                    for inputs in product((-1, *labels), repeat=n))
    return unit*(n*d**(n-1)), types


@cache
def sector(twos, threes, fives, negative, fee, mode):
    """The first negative binary factor can be kept in the central algebra."""
    size = 2**twos*3**threes*5**fives
    choices = []
    for lines3, lines5 in product((False, True), repeat=2):
        if (lines3 and threes < 2) or (lines5 and fives < 2):
            continue
        if mode != "hybrid" and (lines3 or lines5):
            continue
        trits, ttypes = odd_inputs(3, threes, lines3)
        quints, qtypes = odd_inputs(5, fives, lines5)
        # Two negative factors first split relative to one another with signed sums.
        prior = trits*(size//3**threes)+quints*(size//5**fives)
        prior += Count(0, (twos-bool(negative))*size)
        total = prior*2
        used = 0
        for (a, x), (b, y) in product(ttypes.items(), qtypes.items()):
            copies = x*y*(1 << (twos-bool(negative)))
            total += middle(a+b, bool(negative), fee, mode)*copies
            used += copies*(1 << (len(a+b)+bool(negative)))
        assert used == size
        choices.append(total)
    return choose(choices, fee)


@cache
def group_cost(group, fee, mode):
    g = prod(group)
    p = FIELDS[0]
    counts = check_counts(group, p)
    free = prod(3 if q == 3 else 2 for q in group)
    central = Count(counts[1]-free)+core(1)*counts[2]
    if mode == "free":
        return central
    if mode == "direct":
        # Weight each character by its sector length. Count exact projective
        # orders to charge the strongest support bound on each quadratic row.
        masses = {}
        support = 0
        for d in (1, 3, 5, 15):
            weight = prod(1+(q-1)//2*gcd((p-1)*d, q-1) for q in group)
            masses[d] = weight-sum(n for m, n in masses.items() if d % m == 0)
            assert masses[d] % d == 0
            support += masses[d] if d == 1 else masses[d]-masses[d]//d
        return central+Count(0, 2*(support-g))
    if mode in ("separate", "shared_i", "no_i"):
        assert fee == .5
        equivalent = 0
        for (twos, threes, fives, negative), copies in shapes(group).items():
            size = 2**twos*3**threes*5**fives
            charge = {"separate": negative, "shared_i": int(bool(negative)), "no_i": 0}[mode]
            equivalent += copies*(twos*size+3*charge*size
                                  +4*threes*size//3+19*fives*size//5)
        return central+Count(0, 2*equivalent)
    total = Count(-free)
    for shape, copies in shapes(group).items():
        total += sector(*shape, fee, mode)*copies
    return total


def plan(part, fee, mode):
    return sum((group_cost(group, fee, mode)*(R//prod(group)) for group in part), Count())


def campaign(wide, fee, amount):
    control = reference(wide)-11*CONTROL+fee*CONTROL*(88+36*11)
    dots = control+3.5*fee*11*CONTROL
    delta = WORK*(amount/control-1)
    optimized, bits = optimum((BASE+delta)*SCALE, 1, K)
    unfused, _ = optimum((BASE+WORK*(amount/dots-1))*SCALE, 1, K)
    return amount, delta+EXTRA, optimized-OLD, unfused-OLD, bits


def prices(wide, fee, count):
    base = square(GROUP, 2, FIELDS, fee, wide, "independent")[0]
    previous = cheapest(GROUP, fee, "independent", ())[0]
    amount = base+2*H*len(FIELDS)*(count.cost(fee)-previous)
    return campaign(wide, fee, amount)


def report():
    assert len(PARTITIONS) == 203
    for fee in (.25, .5, 1):
        modes = ["free", "direct", "tensor", "split", "hybrid"]
        if fee == .5:
            modes.extend(("separate", "shared_i", "no_i"))
        for mode in modes:
            rows = [(plan(part, fee, mode), part) for part in PARTITIONS]
            (count, part) = min(rows, key=lambda row: row[0].cost(fee))
            if mode == "free":
                assert count == Count(697_089, 695_160)
            if mode == "separate":
                assert prices(2, fee, count)[0] == 2_702_628_796
            for wide in (1, 2):
                amount, fixed, best, other, bits = prices(wide, fee, count)
                print("Plan", fee, wide, mode, part, count.constants, count.sums,
                      "fixed, optimized, unfused, depth", round(fixed, 3), round(best, 3),
                      round(other, 3), round(bits, 6))
                if fee == .5 and wide == 2:
                    fixed_pass = sum(prices(wide, fee, row)[1] < 0 for row, _ in rows)
                    opt_pass = sum(prices(wide, fee, row)[2] < 0 for row, _ in rows)
                    print("Winners, amount, explicit DC gap", fixed_pass, opt_pass, amount,
                          round(prices(wide, fee, count+Count(0, sum(R-R//p for p in GROUP)))[2], 3))
                    if mode == "free":
                        threshold = -fixed*(reference(wide)-11*CONTROL+fee*CONTROL*(88+36*11))
                        print("Allowed one-way sums/word", threshold/(WORK*4*fee*WORDS))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable count and price checks")
    report()
