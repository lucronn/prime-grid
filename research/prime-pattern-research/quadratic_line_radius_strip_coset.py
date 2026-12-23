"""Certified cost and probability bounds for strike-free signed cosets."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, gcd, isqrt, prod

import numpy as np


LOW, HIGH = F(".76788"), F(".77061")
W = 1 << 23
EPS = F(1, 1 << 100)
X_MIN = (1-F(1, 1 << 27))*F(".87")/(W*HIGH) - EPS
SLOT = (F(".0004")/W + F(1, 1 << 45))/LOW
WIDTHS = tuple(1 << b for b in range(12, 18))
CALLS = (49, 50, 64, 88, 128, 166, 256, 323, 512, 638, 1024, 1267)
CAPS = {16_895_000: F("2.75e-6"), 17_292_300: F("2.684e-6")}
RANDOM_BYTES = 14_623_581


def prime(v):
    return v >= 2 and all(v % d for d in range(2, isqrt(v)+1))


def constants():
    lower, upper = 2**20, 2**26
    factors = (67, 751, 3301)
    assert all(map(prime, factors)) and prod(factors) == 166_096_417
    trials = 0
    for length in range(1, 4):
        for subset in combinations(factors, length):
            d = prod(subset)
            first = 1 + (lower // (2*d) + 1)*2*d
            for q in range(first, upper+1, 2*d):
                if q % 8 in (1, 7):
                    assert pow(2, d, q) != 1
                    trials += 1
    print("order candidates", trials)

    log2 = 2*sum(F(1, (2*i+1)*3**(2*i+1)) for i in range(12))
    l, h = F(".693147"), F(".693148")
    assert l < log2 < log2+F(3, 3**25) < h
    theta = F("2.072")
    center = (upper-lower)//2
    radius = 2*theta*(isqrt(upper)+isqrt(lower))
    assert (center-radius)/h > 47_597_000
    assert (center+radius)/l < 47_708_000
    err = 12*theta/(isqrt(lower)*20*l)
    low = F(10, 13)*(1-(err+F(3, 5*lower))/(1-F(2, lower)))
    high = F(10, 13)/(1-err)
    assert LOW < low < high < HIGH
    print("log P bits, survival", float((center-radius)/h), float((center+radius)/l),
          float(low), float(high))
    y_floor, q_ceiling = 82_292_758, 82_292_760
    assert 47_708_000 + 2**21 + 200 < y_floor
    h_floor = y_floor-47_708_000
    for level, cap in CAPS.items():
        assert 1+level*h < 2**24 and 2*level+48+100 < h_floor
        bound = F("7.696031554")/(LOW*F(".31161166")*(level-20)*l) + EPS
        assert bound < cap
        print("level, conditional ceiling", level, float(bound))
    entropy_low = 2*y_floor-47_708_000-1
    entropy_high = 2*q_ceiling-47_597_000
    assert entropy_high+128 == RANDOM_BYTES*8
    assert F(max(CALLS), 2**128) < EPS
    print("entropy bits, random bytes per word", entropy_low, entropy_high, RANDOM_BYTES)


def per_word(width, cap):
    pairs = comb(width, 2)*cap
    good = (width-pairs)*X_MIN
    fail = pairs*X_MIN/3
    assert 0 < good < 1-fail and (width-pairs+pairs/3)*cap < 1
    return good, 1-good-fail


def score(widths, cap):
    # Downward rounding costs less than three units per affine update.
    scale = 10**24
    value = 0
    for width, count in sorted(widths.items(), reverse=True):
        good, carry = per_word(width, cap)
        first, step = int(scale*good), int(scale*carry)
        for _ in range(count):
            value = first + step*value//scale
    slots = sum(n*m for n, m in widths.items())
    return F(value, scale) - EPS - slots*SLOT


def price(slots, calls):
    k, square = 83_048_208, F(".0066899224")
    spare = 290*86400 - F(slots, 1000) - 2*(4*k-1)*square
    return ((spare-4*k*square)//calls, spare//calls, calls*RANDOM_BYTES)


def direct_prices():
    old = 7_340_032
    print("untouched three-word expected survivors", float(old*LOW), float(old*HIGH))
    log2 = 2*sum(F(1, (2*i+1)*3**(2*i+1)) for i in range(16))
    log2_hi = log2 + F(3, 3**33)
    failure_low = X_MIN + X_MIN**2/2
    failure_high = X_MIN + X_MIN**2/(2*(1-X_MIN))
    trials = ceil(log2_hi/failure_low)
    assert (trials-1)*failure_high < log2
    k, square = 83_048_208, F(".0066899224")
    for doubling in (0, square):
        path = (4*k-1)*square+2*k*doubling
        seconds = (trials+1)*path + 75*86400 + F(trials, 1000)
        print("independent tests, years", trials, float(seconds/(365*86400)))
        for slots in (6_422_528, 6_127_616, 5_189_632):
            print("slots, allowed s/tap", slots,
                  float((290*86400-2*path-F(slots, 1000))/slots))


def homogeneous(cap):
    scale = 10**24
    for n in WIDTHS:
        good, carry = per_word(n, cap)
        first, step = int(scale*good), int(scale*carry)
        value = 0
        for calls in range(1, max(CALLS)+1):
            value = first + step*value//scale
            lower = F(value, scale) - EPS - calls*n*SLOT
            if lower >= F(1, 2):
                break
            assert lower + F(3*calls, scale) < F(1, 2)
        assert lower >= F(1, 2)
        print("uniform", n, calls, n*calls, f"{float(lower):.12f}", price(n*calls, calls))
    assert score({WIDTHS[-1]: 48}, cap) + 48*WIDTHS[-1]*SLOT + EPS < F(".4999")


def mixed(cap):
    # Optimize a pre-debit floor over at most m calls and at most t units.
    scale = 1 << 31
    lengths = [n//WIDTHS[0] for n in WIDTHS]
    actions = []
    for n, d in zip(WIDTHS, lengths):
        good, carry = per_word(n, cap)
        actions.append((d, int(scale*good), int(scale*carry)))
    size = 1601
    target = np.array([ceil(scale*(F(1, 2) + EPS + t*WIDTHS[0]*SLOT))
                       for t in range(size)], dtype=np.int64)
    best = np.zeros(size, dtype=np.int64)
    choice = np.zeros((max(CALLS)+1, size), dtype=np.uint8)
    for m in range(1, max(CALLS)+1):
        prev = best
        best = prev.copy()
        for d, first, step in actions:
            option = first + (step*prev[:-d] >> 31)
            better = option > best[d:]
            choice[m, d:][better] = d
            np.maximum(best[d:], option, out=best[d:])
        if m not in CALLS:
            continue
        passed = np.flatnonzero(best >= target)
        if not len(passed):
            assert np.all(best+3*m < target)
            print("no crossing through 1600 units", m)
            continue
        units = int(passed[0])
        assert np.all(best[:units]+3*m < target[:units])
        plan = Counter()
        tail = units
        for j in range(m, 0, -1):
            d = int(choice[j, tail])
            if d:
                plan[d*WIDTHS[0]] += 1
                tail -= d
        assert tail == 0
        slots, calls = units*WIDTHS[0], sum(plan.values())
        lower = score(plan, cap)
        assert lower >= F(1, 2)
        print("mixed", m, calls, [plan[n] for n in WIDTHS], slots,
              f"{float(lower):.12f}", price(slots, calls))


def digital_residues(factors, x):
    """Unrank digits by skipping the sorted forbidden pair at each prime."""
    period = prod(factors)
    roots = {}
    for q in factors:
        hits = [j for j in range(q) if ((x-1)**2 - x*(1+2*j)**2) % q == 0]
        assert len(hits) == 2
        roots[q] = hits
    for index in range(prod(q-2 for q in factors)):
        residue = 0
        for q in factors:
            index, digit = divmod(index, q-2)
            for hit in roots[q]:
                if digit >= hit:
                    digit += 1
            cofactor = period//q
            residue += digit*cofactor*pow(cofactor, -1, q)
        yield residue % period


def miniature(exponent, factors):
    x = 1 << exponent
    period = prod(factors)
    height = isqrt((x-1)**2//(x*period**2)) + 1
    height += (1-height) % 6
    q = period*height
    assert all(gcd(d, height) == 1 for d in range(1, 4))
    survivors = sorted(digital_residues(factors, x))
    eligible = [j for j in range(period) if gcd((x-1)**2-x*(1+2*j)**2, period) == 1]
    assert survivors == eligible
    hits = pairs = words = checks = 0
    coset_sizes = []
    for r in survivors:
        tape = []
        for t in range(height):
            y = (1+2*(r+period*t)+q) % (2*q) - q
            label = (x-1)**2 - x*y*y
            assert gcd(label, period) == 1
            bit = label > 0 and pow(2, (label-1)//4, label) == label-1
            if exponent <= 13:
                assert bit == prime(label)
                checks += 1
            tape.append(int(bit))
        count = sum(tape)
        coset_sizes.append(count)
        joint = Counter()
        for b in range(height):
            # Multiply the cyclic tape by the two geometric mask factors.
            half = [tape[a] ^ (tape[(a+b) % height] << 1) for a in range(height)]
            cyclic = [half[a] ^ (half[(a+2*b) % height] << 2) for a in range(height)]
            for a in range(height):
                positions = [(a+b*i) % height for i in range(4)]
                word = sum(tape[t] << i for i, t in enumerate(positions))
                assert cyclic[a] == word
                words += 1
                hits += word.bit_count()
                pairs += comb(word.bit_count(), 2)
                for i, j in combinations(range(4), 2):
                    joint[i, j, positions[i], positions[j]] += 1
        assert len(joint) == 6*height*height and set(joint.values()) == {1}
    mean = F(sum(coset_sizes), len(survivors)*height)
    second = F(sum(c*c for c in coset_sizes), words)
    assert F(hits, 4*words) == mean and F(pairs, 6*words) == second
    assert mean**2 <= second <= F(max(coset_sizes), height)*mean
    print("toy exponent, P, H, residues, arrays, checks, variance", exponent,
          period, height, len(survivors), words, checks, float(second-mean**2))
    return second > mean**2, gcd(period, height) > 1


if __name__ == "__main__":
    constants()
    direct_prices()
    for ceiling in CAPS.values():
        homogeneous(ceiling)
        mixed(ceiling)
    tests = ((11, (7,)), (13, (7,)), (13, (17,)), (15, (17,)),
             (17, (17,)), (19, (7, 17)))
    results = [miniature(a, q) for a, q in tests]
    assert all(any(column) for column in zip(*results))
