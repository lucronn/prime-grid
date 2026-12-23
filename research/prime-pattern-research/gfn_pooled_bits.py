"""Price one-sided screening with adaptive XOR queries on arbitrary rows."""

from decimal import localcontext
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, prod

from flint import arb, ctx

from gfn_single_tag import HEIGHT, INVENTORY, LIMIT, LOSS, TARGET, exact_retries, nominal, proof_prices


NOISE_CALLS = 6_450_000
YEAR = 31_557_600


def serial_miss(rows, slots, steps, p):
    q = 1-p
    return sum(comb(steps, ones)*q**min(rows, slots+ones) for ones in range(steps+1))/2**steps


def finite_pool(rows, width, depth, slots):
    """Find the best adaptive query tree using every possible binary question."""
    # Plant a prime at each row with probability 1/32. In units 1/(32*size),
    # a specified composite word weighs 31 and a prime zero weighs size.
    size = 1 << width
    count = size**rows
    words = [tuple((key >> (width*i)) % size for i in range(rows)) for key in range(count)]
    answers = [sum(1 << key for key in range(count) if (key & mask).bit_count() % 2)
               for mask in range(1, count)]
    scale = (32*size)**rows
    leaves = mixed = questions = 0

    @cache
    def best(domain, remaining):
        nonlocal leaves, mixed, questions
        if remaining:
            cuts = set()
            for ones in answers:
                left = domain & ones
                right = domain ^ left
                if left and left < right:
                    cuts.add((left, right))
                elif right and right < left:
                    cuts.add((right, left))
            assert cuts
            questions += len(cuts)
            return min(best(left, remaining-1)+best(right, remaining-1) for left, right in cuts)

        leaves += 1
        samples = [words[key] for key in range(count) if domain & (1 << key)]
        projections = [set(col) for col in zip(*samples)]
        assert len(samples) == count >> depth
        assert all(len(col).bit_count() == 1 for col in projections)
        pure = sum(width-(len(col).bit_length()-1) for col in projections)
        excluded = sum(0 not in col for col in projections)
        residual = depth-pure
        assert 0 <= excluded <= pure <= depth
        mixed += residual > 0
        costs = []
        for paid in range(1 << rows):
            if paid.bit_count() == slots:
                costs.append(sum(prod(31 if word or paid & (1 << row) else 31+size
                                      for row, word in enumerate(sample)) for sample in samples))
        cost = min(costs)
        likelihood = Fraction(cost << depth, scale)
        assert likelihood**2 >= Fraction(31, 32)**(2*(slots+excluded)+residual)
        return cost

    miss = Fraction(best((1 << count)-1, depth), scale)
    serial = serial_miss(rows, slots, depth, Fraction(1, 32))
    assert miss**2 >= Fraction(31, 32)**(depth+2*slots)
    if width >= depth:
        assert miss <= serial
    print("Rows, width, depth, slots, leaves, mixed, splits, best and serial miss",
          rows, width, depth, slots, leaves, mixed, questions, miss, serial)
    return leaves, mixed, questions


def controls():
    totals = [finite_pool(*case) for case in
              ((2, 3, 3, 1), (3, 2, 2, 1), (3, 2, 2, 2), (4, 1, 3, 1))]
    print("Total leaves, mixed leaves, splits", *map(sum, zip(*totals)))
    # x XOR y = 1 prohibits two planted rows but neither singleton.
    pairs = [(x, y) for x, y in product(range(2), repeat=2) if x ^ y]
    assert {x for x, _ in pairs} == {y for _, y in pairs} == {0, 1}
    assert (0, 0) not in pairs
    # Asking x next reveals exactly one excluded row on either branch.
    assert all(x+y == 1 for x, y in pairs)

    cases = 0
    for rows in range(1, 6):
        for steps, slots in product(range(7), range(1, rows+1)):
            hits = 0
            for flags, tape in product(range(1 << rows), range(1 << steps)):
                at = 0
                for j in range(steps):
                    if at == rows or flags & (1 << at):
                        break
                    at += (tape >> j) & 1
                found = bool((flags >> at) & ((1 << slots)-1))
                limit = min(rows, slots+tape.bit_count())
                assert found == bool(flags & ((1 << limit)-1))
                hits += found
                cases += 1
            assert 1-Fraction(hits, 1 << (rows+steps)) == serial_miss(rows, slots, steps, Fraction(1, 2))
    print("Serial path checks", cases)


def mask_error():
    bound = HEIGHT//44
    bad = comb(bound, 2)*(HEIGHT//2)+2*bound-1
    error = arb(bad)/2**127
    assert error < arb(2)**-54
    return error


def truncation(t, slots):
    distance = INVENTORY-slots+1-arb(t)/2
    assert distance > 0
    return (-2*distance**2/t).exp()


def sufficient(p, t, slots, error):
    """Couple advances to fresh Bernoulli draws with the minimum success rate."""
    return 1-(1-p)**slots*(1-(1-error)*p/2)**t-truncation(t, slots)


def markov(p, a, t):
    move = p/2+a*(1-p)
    steady = (p/2)/move
    return steady+(p-steady)*(1-move)**t


def noise_controls():
    # Sum over flags, composite coin, and prime error separately via a
    # finite path recursion. Include a final partial run and list exhaustion.
    p, a = Fraction(1, 3), Fraction(1, 8)
    cases = 0
    for rows, steps, cap in product(range(1, 5), range(6), (2, 4, 6)):
        probability = Fraction(0)
        for flags in product((False, True), repeat=rows):
            def visit(at, time, streak):
                if at == rows:
                    return 0
                if time == steps or streak == cap:
                    return int(flags[at])
                reject = a if flags[at] else Fraction(1, 2)
                return (reject*visit(at+1, time+1, 0)
                        +(1-reject)*visit(at, time+1, streak+1))

            probability += p**sum(flags)*(1-p)**(rows-sum(flags))*visit(0, 0, 0)
        ideal = 1-serial_miss(rows, 1, steps, p)
        assert probability >= (1-a)**cap*(ideal-Fraction(rows, 2**cap))
        if cap > steps:
            assert probability <= markov(p, a, steps)
            if rows > steps:
                assert probability == markov(p, a, steps)
        cases += 1
    print("Noisy finite trees", cases)


def noise(p, target, error):
    t = NOISE_CALLS
    fair = sufficient(p, t, 1, error)
    pass_rate = (1+error)/2
    limits = []
    for run in range(20, 65):
        good = fair-INVENTORY*pass_rate**run
        if good > target:
            limits.append((1-(target/good)**(arb(1)/run), run))
    safe, run = max(limits)
    assert all(safe > v for v, r in limits if r != run)
    # Narrow the necessary threshold for the uncapped implementation.
    lo, hi = 0, 10**9
    while hi-lo > 1:
        mid = (lo+hi)//2
        if markov(p, arb(mid)/10**15, t) > target:
            lo = mid
        else:
            hi = mid
    assert markov(p, arb(lo)/10**15, t)-truncation(t, 1) > target
    assert markov(p, arb(hi)/10**15, t) < target
    assert safe > arb(hi)/10**15
    print("Uncapped a in units of 1e-15, capped run, sufficient a, tolerance ratio",
          lo, hi, run, safe.str(14), (safe*10**15/hi).str(12))


def study():
    target = arb(str(TARGET))
    error = mask_error()
    assert INVENTORY == 3_271_642 and HEIGHT == 333_192_839
    assert target-arb(str(LOSS)) > arb(1)/2
    prices = list(proof_prices())
    for multiplier in (100, 99):
        p = nominal(HEIGHT, 44)*multiplier/100
        q = 1-p
        assert p < arb("0.001") and INVENTORY*p < arb("0.8")
        assert p/(1+INVENTORY*p) > -q.log()/2
        print("Density %, prime marginal, chance of at least one",
              multiplier, p.str(16), (1-q**INVENTORY).str(16))
        for slots in (1, 11):
            threshold = 2*((1-target).log()/q.log()-slots)
            needed = int(threshold.ceil().unique_fmpz())
            lower = 1-q**(slots+arb(needed-1)/2)
            upper = 1-q**(slots+arb(needed)/2)
            assert lower < target < upper
            real = ((1-target).log()-slots*q.log())/(1-p/2).log()
            budget = int(real.ceil().unique_fmpz())
            previous = 1-q**slots*(1-p/2)**(budget-1)
            guaranteed = sufficient(p, budget, slots, error)
            capped = guaranteed-INVENTORY*((1+error)/2)**48
            assert previous < target < capped and budget == needed+1
            assert truncation(budget, slots) < arb(-22000).exp()
            print("Slots, pooled minimum bound, serial count", slots, needed, budget)
            print("Upper below converse, serial upper at predecessor, guaranteed, capped lower",
                  *(x.str(16) for x in (lower, previous, guaranteed, capped)))
            attempts = exact_retries(slots)
            for primary, retry, base in prices:
                subtotal = base+(slots-1)*primary+(attempts-8)*retry
                left = YEAR-subtotal
                assert left > 0
                print("Retries, subtotal s, sufficient and necessary s/query, ten-year s/query",
                      attempts, *(round(x, 10) for x in
                                  (subtotal, left/budget, left/needed, (10*YEAR-subtotal)/budget)))
            if slots == 1:
                print("Reduction from original cap %, ratio", 100*(1-budget/LIMIT), LIMIT/budget)
        noise(p, target, error)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    controls()
    noise_controls()
    with ctx.workprec(192), localcontext() as context:
        context.prec = 60
        study()
