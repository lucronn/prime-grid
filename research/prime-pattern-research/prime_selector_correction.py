"""Rational controls for a nonnegative correction to the prime-selection majorant."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, isqrt, prod

from primitive import divisors
from probe import EULER, HI, check_constants, exp_upper, log_error
from quadratic_check import ramanujan
from selector_checks import sieve_weights
from structure import primes_through


HALF = 83_048_426


def physical_bound(free, a, attempts):
    """Use endpoint convexity to certify every dyadic band, without forming large powers."""
    assert 84 <= a and 0 <= free <= 60_000_000
    messages = 4*a-192
    z = (HALF-free-2*a-64)*a//(2*(a+6))
    assert z >= 22*a and 2*z < HALF
    assert (HI+log_error(a))*(1+F(1, 2**84))**2 < F(72, 100)
    assert 30*F(72, 100) < 22
    assert F(2*free, 84*2**84) < F(1, 2**60)
    assert HALF-free-40 > 100

    def exponent(b):
        return 1-b*F(a-6, a)+max(0, 2*b+3+free-HALF)

    worst = max(exponent(2*a), exponent(2*z-1))
    assert worst+(2*z).bit_length()+messages//2+1 <= -54
    gain_bound = EULER*a*exp_upper(log_error(a)+F(1, 2**60))/z
    one = (F(31, 30)+F(1, 2**54))*gain_bound
    assert attempts*one < F(1, 2)
    print("lcm bits, a, z, transcript bits, attempts, cap",
          free, a, z, messages, attempts, float(attempts*one))
    return one


def pricing():
    check_constants()
    for free, a, attempts in ((0, 1_790_000, 6), (32_000_000, 1_100_000, 6),
                              (60_000_000, 490_000, 6), (0, 1_360_000, 8),
                              (32_000_000, 820_000, 8), (32_000_000, 250_048, 6)):
        physical_bound(free, a, attempts)
    one = physical_bound(32_000_000, 84, 6)
    tests = ceil(F(1, 2)/one)
    for linear in (F(0), F(1, 1000)):
        path = 498_291_255*F(66899224, 10**10)+830_488_157*linear
        fixed = 75*86400+7200
        yearly = (365*86400-fixed)//path-1
        free = (365*86400)//path-1
        years = ((tests+1)*path+fixed)/(86400*F(1461, 4))
        print("days per path, annual attempts, free attempts, low-message tests, years",
              float(path/86400), yearly, free, tests, float(years))


def rounded_law(marginals):
    """Enumerate both branches of every sum-preserving rounding step on small sets."""
    def visit(values, weight):
        fractional = [i for i, v in enumerate(values) if 0 < v < 1]
        if not fractional:
            yield tuple(i for i, v in enumerate(values) if v), weight
            return
        i = fractional[0]
        if len(fractional) == 1:
            for bit, chance in ((1, values[i]), (0, 1-values[i])):
                child = values.copy()
                child[i] = bit
                yield from visit(child, weight*chance)
            return
        j = fractional[1]
        up = min(1-values[i], values[j])
        down = min(values[i], 1-values[j])
        for delta, chance in ((up, down/(up+down)), (-down, up/(up+down))):
            child = values.copy()
            child[i] += delta
            child[j] -= delta
            yield from visit(child, weight*chance)

    assert all(0 <= p <= 1 for p in marginals)
    law = Counter()
    for indices, probability in visit(list(marginals), F(1)):
        law[indices] += probability
    assert sum(law.values()) == 1
    assert max(map(len, law)) <= ceil(sum(marginals))
    return law


def correction(x, z, budget, stats):
    _, gain, weights, old = sieve_weights(x, z)
    primes = [p for p in primes_through(x*x) if p > x]
    needs = [-gain*old[p] for p in primes]
    cost = max(max(needs), sum(needs)/budget)
    marginals = [v/cost for v in needs]
    law = rounded_law(marginals)
    assert max(map(len, law)) <= budget and x**(2*budget) <= z*z
    # A first-order-only correction pays for each singleton separately.
    assert sum(needs) >= cost
    stats["separate cost higher"] += sum(needs) > cost
    if sum(p > 0 for p in marginals) > budget:
        assert prod(p for p in marginals if p > 0) > 0
        stats["independent support failures"] += 1
    addition = Counter()
    for chosen, probability in law.items():
        modulus = prod(primes[i] for i in chosen)
        for q in divisors(modulus):
            addition[q] += probability*cost
    for size in range(len(primes)+1):
        for subset in combinations(range(len(primes)), size):
            q = prod(primes[i] for i in subset)
            upper = prod(marginals[i] for i in subset)
            assert addition[q] <= cost*upper
            if size == 1:
                assert addition[q] == cost*upper
            stats["cylinders"] += 1
    new = {q: gain*old.get(q, 0)+addition[q] for q in set(old) | set(addition)}
    assert new[1] == 1+cost
    assert all(value == 0 for q, value in new.items() if 1 < q <= x*x)
    assert all(q <= z*z for q, value in new.items() if value)
    assert all(old[p] < 0 for p in primes)
    stats["singletons removed"] += len(primes)
    stats["rounding atoms"] += len(law)
    for n in sorted(set(range(1, 130)) | {prod(primes[i] for i in chosen) for chosen in law}):
        direct = sum(v for d, v in weights.items() if n % d == 0)
        extra = sum(chance*prod(primes[i] for i in chosen) for chosen, chance in law.items()
                    if all(n % primes[i] == 0 for i in chosen))
        value = gain*direct**2+cost*extra
        assert value >= 0
        assert value == sum(c*ramanujan(q, n) for q, c in new.items() if c)
        if n > z and all(n % p for p in primes_through(isqrt(n))):
            assert value >= gain
            stats["prime inequalities"] += 1
        stats["pointwise"] += 1


def partition(cells, predicate):
    return tuple([v for v in cells if predicate(v) == key] for key in (0, 1))


def adaptive_cells(side):
    """Split by public remainders even when inconsistent with a private message."""
    pairs = list(product(range(side), repeat=2))
    for low in range(2):
        initial = [x for x in pairs if x[0] % 2 == low]
        for bit, left in enumerate(partition(initial, lambda x: int(x[0]*x[1] % 5 < 2))):
            modulus = 4 if bit else 6
            for residue in range(low, modulus, 2):
                restricted = [x for x in left if x[0] % modulus == residue]
                other = 3 if residue % 3 else 5
                for high in range(other):
                    right = [y for y in pairs if y[1] % other == high]
                    split = partition(right, lambda y: int((y[0]+high)*(y[1]+1) % 7 < 3))
                    for reply, final in enumerate(split):
                        extra = 3 if reply else 5
                        for value in range(extra):
                            last = [x for x in restricted if x[1] % extra == value]
                            first = (low+bit+residue+high+reply+value) % 2
                            slot = (residue+2*high+value) % 4
                            yield last, final, modulus*other*extra, (first, slot), (1-first, reply)


def adaptive_control():
    side = 12

    def candidate(anchor, slot, x, y):
        return 1+30*(83+228*anchor+slot*(slot+1)+x[anchor]+side*y[anchor])

    primes = set(primes_through(1+30*(83+228+12+side**2)))
    seen = set()
    stats = Counter()
    mass = F(0)
    for left, right, index, first, backup in adaptive_cells(side):
        mass += F(1, index)
        stats["leaves"] += 1
        stats["empty"] += not left or not right
        for x, y in product(left, right):
            assert (x, y) not in seen
            seen.add((x, y))
            initial = candidate(*first, x, y) in primes
            later = candidate(*backup, x, y) in primes
            stats["first prime"] += initial
            stats["second prime"] += later
            stats["after failure"] += not initial and later
            stats["either"] += initial or later
            stats["overlap"] += initial and later
    assert mass == 4 and len(seen) == side**4 and stats["empty"]
    assert stats["either"] == stats["first prime"]+stats["after failure"]
    assert stats["either"]+stats["overlap"] == stats["first prime"]+stats["second prime"]
    assert stats["overlap"] and stats["after failure"]
    print("adaptive controls", len(seen), "reference mass", mass, dict(stats))


if __name__ == "__main__":
    pricing()
    stats = Counter()
    for x, z, budget in ((3, 11, 1), (5, 29, 2), (7, 53, 2)):
        correction(x, z, budget, stats)
    assert stats["independent support failures"] and stats["separate cost higher"]
    print("correction controls", dict(stats))
    adaptive_control()

