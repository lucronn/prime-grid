"""Unweighted rectangle arms, sign-model replacement losses and 24-call limits."""

from decimal import Decimal as D, localcontext
from itertools import combinations_with_replacement, product
from math import gcd, prod

from structure import progression_primes


SIDE = 2766
SURVIVORS = 6664809
TOTAL = SIDE*SIDE
CAP = D("1.2")
YEAR = 31557600
RISK = D(".0040042001")
TARGET = D(".500087571661")
UNIT = D(".000154190")


def rectangle(rows, cols):
    return sum(cols << (3*i) for i in range(3) if rows >> i & 1)


def odd(mask):
    return mask.bit_count() % 2


def extract(marks, rows, cols):
    if not rows or not cols:
        return False
    while rows.bit_count() > 1:
        first = rows & -rows
        rows = first if odd(marks & rectangle(first, cols)) else rows ^ first
    while cols.bit_count() > 1:
        first = cols & -cols
        cols = first if odd(marks & rectangle(rows, first)) else cols ^ first
    return bool(marks & rectangle(rows, cols))


def arm_controls():
    samples = correct = backups = wrong = empty = 0
    rank_min = even_min = 64
    for marks in range(1, 512):
        success = probes = 0
        for a, b in product(range(8), repeat=2):
            samples += 1
            probes += odd(marks & rectangle(a, b))
            arms = ((a, 7), (7 ^ a, b), (7 ^ a, 7 ^ b))
            flags = [odd(marks & rectangle(*pair)) for pair in arms]
            assert sum(flags) % 2 == odd(marks)
            use = 0 if flags[0] else 1 if flags[1] else 2
            if any(flags):
                success += 1
                assert extract(marks, *arms[use])
                correct += 1
                backups += use == 2
            else:
                wrong += not extract(marks, *arms[use])
                empty += not all(arms[use])
        if odd(marks):
            assert success == 64
        else:
            even_min = min(even_min, success)
        rank_min = min(rank_min, probes)
    assert rank_min == even_min == 16 and backups and wrong and empty
    cycle = rectangle(3, 3)
    assert sum(odd(cycle & rectangle(a, b)) for a, b in product(range(8), repeat=2)) == 16
    print("Arm cases, guaranteed recoveries, last arm, failed even fallback, empty",
          samples, correct, backups, wrong, empty)


def outer_controls():
    queries = list(product(range(1, 4), repeat=2))
    maximum = []
    for n in range(1, 5):
        best = 0
        for masks in combinations_with_replacement(queries, n):
            found = 0
            for x, y in product(range(4), repeat=2):
                hit = any(odd(x & a) and odd(y & b) for a, b in masks)
                assert not hit or x and y
                found += hit
            assert (16-found)*4**n >= 16*3**n
            best = max(best, found)
        maximum.append(best)
    print("Best among all four-by-four inputs and nine nonzero outer products", maximum)


def gate_controls():
    tests = failed = 0
    for k in range(2, 9):
        for shifts in product(range(k), repeat=3):
            # Primitive exponent rows, with one exceptional pair of index two.
            strikes = [sum((x+c*y-b) % k == 0 for c, b in enumerate(shifts))
                       for x, y in product(range(k), repeat=2)]
            actual = sum(odd(s) for s in strikes)*k
            independent = 3*(k-1)**2+1
            assert sum(strikes) == 3*k
            assert all(0 <= (-1)**s-1+2*s <= 2*s*(s-1) for s in strikes)
            assert abs(actual-independent) <= 4*3*k
            failed += actual != independent
            tests += 1
    assert failed
    print("Translated gate controls, failures ignoring joint strikes", tests, failed)


def bounds():
    step = 1 << 23
    start = 1 << 17
    positions = [q//step for q in progression_primes(step, 1 << 40) if q > 1 << 32]
    scale = 10**25
    total = sum(-(-scale//(k-1)**2) for k in positions)
    total += -(-scale//(start-1)**2)-(-scale//(start-1))
    assert len(positions) == 9704 and D(total)/scale < UNIT
    # At a common x a perfect d-th ratio y/y' can only have d=2.
    assert 48**3 > 104803 and 47**3*96509 > 45**3*104803
    assert len([y for y in range(96509, 104804) if gcd(y, 6) == 1]) == SIDE
    print("Unit sum and max odd replacement loss", D(total)/scale, 2*UNIT*CAP**2/(1-2*UNIT))
    assert (CAP-1)**2 < (-2*CAP).exp()
    # A highly concentrated set at mean two defeats the odd comparison.
    assert prod(1-2*p for p in (1, 1)) > (-D(4)).exp()
    for a in range(21):
        for b in range(21):
            for c in range(21):
                mass = D(a+b+c)/20
                if mass <= CAP:
                    assert prod(1-D(p)/10 for p in (a, b, c)) <= (-2*mass).exp()


def fees(plain=(44 << 22)-1, bits=333192839):
    span = (1 << 20)
    mixed = bits-2-plain
    for m, t in ((".006450033048", ".006313053088"), (".007252794350", ".007198244317")):
        primary = mixed*D(m)+plain*D(t)+D("51851.492421711598")
        retry = 4625+D("1.05")*(span*D(m)+D("58.055971")+D("21.21948519")+3*D("32.161051"))
        yield primary+8*retry+10800+D("2911279.907665")+60


def projection():
    # Either direction can produce an oversized half. Use at most ten draws.
    overflow = 20*(-D(2)*(2048-SIDE//2)**2/SIDE).exp()
    assert overflow < D("1e-130")
    square = SURVIVORS*D("1.919270195e-11")
    debit = RISK+overflow+square
    any_error = 2*UNIT
    odd_error = 2*UNIT*CAP**2/(1-2*UNIT)
    print("Fixed seconds, 24-call seconds, 26-call seconds", *[
        tuple(round(v, 6) for v in (fee, (YEAR-fee)/24, (YEAR-fee)/26)) for fee in fees()])
    for density in (D(1), D(".99")):
        mass = SURVIVORS*D("1.781072417990197")*32*density/333192839
        assert 1 < mass < CAP
        any_hit = 1-(-mass).exp()-any_error
        odd_hit = (1-(-2*mass).exp())/2-odd_error
        three = (any_hit+3*odd_hit)/4-debit
        five = (1-D(".75")**5)*any_hit-debit
        four = (1-D(".75")**4)*any_hit-debit
        assert four < TARGET < three < five
        print("Density, mass, hit and odd", density, *(round(x, 14) for x in (mass, any_hit, odd_hit)))
        print("Net, 24 / 26 / four-probe bound", *(round(x, 14) for x in (three, five, four)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with localcontext() as context:
        context.prec = 54
        arm_controls()
        outer_controls()
        gate_controls()
        bounds()
        projection()
