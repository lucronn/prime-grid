"""Finite interval-count searches on fixed marks and adaptive linear lower bounds."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from time import process_time

from flint import ctx

from quadratic_line_deep import MEANS, NARROW, SIEVE_DAYS, forward, strike_loss
from quadratic_line_masks import budget
from quadratic_line_rank import ball
from quadratic_line_stride import sample
from quadratic_line_window import RAW, WINDOW


LOW = Q(".09034256")
HIGH = Q(".092728")
LENGTHS = (22_213_033, 11_022_630, 11_022_630)
CAPS = (2**21, 2**20, 2**20)


def count_descent(indices, marked):
    """A nonzero list count modulo three certifies the final guess."""
    calls = 0
    while len(indices) > 1:
        middle = len(indices)//2
        if len(marked.intersection(indices[:middle])) % 3:
            indices = indices[:middle]
        else:
            indices = indices[middle:]
        calls += 1
    return indices[0], calls


def populations():
    counts = triples = 0
    for length in range(1, 9):
        indices = list(range(length))
        for mask in range(1 << length):
            marked = {i for i in indices if mask >> i & 1}
            answer, cost = count_descent(indices, marked)
            assert cost <= (length-1).bit_length()
            assert not len(marked) % 3 or answer in marked
            assert not 1 <= len(marked) <= 2 or answer == min(marked)
            triples += len(marked) == 3
            counts += 1
    print("Unweighted descent inputs, triples invisible at root", counts, triples)

    placements = []
    for colors in product(range(3), repeat=8):
        true = sum(1 << i for i, c in enumerate(colors) if c == 1)
        marked = sum(1 << i for i, c in enumerate(colors) if c)
        placements.append((true, marked))
    checked = 0
    for length in (1, 2, 4, 8):
        scans = []
        for a, d in product(range(8), range(1, 8, 2)):
            indices = sample(8, a, d, length)
            answers = []
            for mask in range(256):
                marked = {i for i in indices if mask >> i & 1}
                if len(marked) % 3:
                    guess, _ = count_descent(indices, marked)
                    answers.append(1 << guess)
                else:
                    answers.append(0)
            scans.append(answers)
        for true, marked in placements:
            wins = sum(bool(row[marked] & true) for row in scans)
            tx, mx = length*true.bit_count(), length*marked.bit_count()
            assert 128*wins >= len(scans)*tx*(16-mx)
            checked += len(scans)
    print("Three-state placements times scans", checked)
    for steps in ((1,), (1, 3, 5, 7)):
        wins = 0
        for a, d in product(range(8), steps):
            marked = {1, (1-d) % 8}
            indices = sample(8, a, d, 4)
            if marked.intersection(indices):
                wins += count_descent(indices, marked)[0] == 1
        assert Q(wins, 8*len(steps)) == Q(1, 8) < Q(1, 4)
        print("Fixed or adaptive false predecessor, wins, scans", wins, 8*len(steps))


def locate(indices, marked):
    """One signed call per ternary partition, with +1, -1 and zero thirds."""
    calls = 0
    while len(indices) > 1:
        cut = (len(indices)+2)//3
        plus, minus = indices[:cut], indices[cut:2*cut]
        digit = (len(marked.intersection(plus))-len(marked.intersection(minus))) % 3
        indices = (indices[2*cut:], plus, minus)[digit]
        calls += 1
    return next(iter(indices), None), calls


def signed_search(parts, marked, height):
    """The first two pieces form one block. Count ordinary and signed calls separately."""
    left, right, second, third, last = parts
    size = 3**height
    ordinary = 0
    if max(len(left), len(right)) <= size:
        root = len(marked.intersection(left+right)) % 3
        ordinary += 1
        if root:
            split = len(marked.intersection(left)) % 3
            ordinary += 1
            if root == 2 and split != 1:
                return None, ordinary, 0
            guess, signed = locate(left if split else right, marked)
            return guess, ordinary, signed
    for piece, capacity, implicit in ((second, size, False), (third, size//3, False),
                                      (last, size//3, True)):
        if not piece or len(piece) > capacity:
            continue
        if not implicit:
            ordinary += 1
            if len(marked.intersection(piece)) % 3 != 1:
                continue
        guess, signed = locate(piece, marked)
        return guess, ordinary, signed
    return None, ordinary, 0


def signed_checks():
    singleton = 0
    for n in range(1, 28):
        for position in range(n):
            guess, calls = locate(list(range(n)), {position})
            assert guess == position and (calls == 0 or 3**(calls-1) < n)
            singleton += 1
    pieces = [list(range(i, j)) for i, j in ((0, 3), (3, 6), (6, 9), (9, 10), (10, 11))]
    max_calls = max_plain = wins = 0
    for mask in range(2**11):
        marked = {i for i in range(11) if mask >> i & 1}
        guess, ordinary, signed = signed_search(pieces, marked, 1)
        max_calls = max(max_calls, ordinary+signed)
        max_plain = max(max_plain, ordinary+2*signed)
        left, right, second, third, last = [len(marked.intersection(s)) for s in pieces]
        if left+right == 1 or left == right == 1:
            assert guess in marked
        if left+right == 0 and (second == 1 or (third+last and second != 1)):
            assert guess in marked
        wins += guess in marked
    assert (max_calls, max_plain) == (3, 4)
    print("Singleton splits, tiny schedule inputs, hits, max calls, unweighted",
          singleton, 2**11, wins, max_calls, max_plain)
    for v in (Q(), Q(8, 9)):
        for n in range(33):
            payoff = 1 if n == 1 else v if n % 3 != 1 else 0
            assert v+(1-v)*n*(2-n) <= payoff
            for left in range(n+1):
                right = n-left
                bound = v+(1-v)*(n-comb(n, 2))-comb(left, 2)-comb(right, 2)
                guaranteed = 1 if n == 1 or left == right == 1 else v if n % 3 == 0 else 0
                assert bound <= guaranteed


def overflow(length, cap):
    gap = cap-length*HIGH
    variance = length*HIGH*(1-HIGH)
    assert gap > 0
    return variance/(variance+gap**2)


def plain_floor(mu, phi):
    failure = Q(1)
    risk = strike_loss(sum(LENGTHS), 145_000_000)
    for length, cap in reversed(list(zip(LENGTHS, CAPS))):
        x, y = mu*length/WINDOW, phi*length/WINDOW
        hit = x*(1-(x+y)/2)-overflow(length, cap)
        assert 1-x-y/2 > 0 and 0 < hit < 1-y
        failure = y+(1-hit-y)*failure
    score = 1-failure-risk
    assert score == forward(mu, phi, True, LENGTHS, CAPS, HIGH, risk)
    return score


def signed_floor(band, a, b):
    v = Q()
    for length, cap in ((b, 3**12), (b, 3**12), (a, 3**13)):
        x = band[0]*length/WINDOW
        assert x <= band[1]*length/WINDOW < Q(1, 2)
        v += (1-v)*(x-x*x-overflow(length, cap))
        assert 0 <= v < Q(8, 9)
    scores = []
    for mu in band:
        x = mu*2*a/WINDOW
        assert 0 < x < 1
        scores.append(v+(1-v)*(x-x*x/2)-x*x/4)
    return min(scores)-2*overflow(a, 3**13)-strike_loss(3*a+2*b, 165_000_000)


def schedules():
    size = sum(LENGTHS)
    days = budget(size)-SIEVE_DAYS
    print("Plain draws, strike risk, days, days/call",
          size, float(strike_loss(size, 145_000_000)), float(days), float(days/22))
    for band, recall in product((MEANS, NARROW), (Q(1), Q(".95"))):
        floors = []
        for phi in (Q(), Q(".04"), Q(".05")):
            scores = [plain_floor(mu*recall, phi) for mu in band]
            assert min(scores) == scores[0]
            floors.append(float(min(scores)))
        print("Plain band start, recall, floors", float(band[0]), float(recall), *floors)
    for fraction in (95, 97, 98, 99):
        a, b = [int(Q(fraction, 100)*3**k/HIGH) for k in (13, 12)]
        size = 3*a+2*b
        days = budget(size)-SIEVE_DAYS
        print("Signed %, a, b, size, strike loss, days, per signed, per unweighted",
              fraction, a, b, size, float(strike_loss(size, 165_000_000)),
              float(days), float(days/15), float(days/28))
        for band in (MEANS, NARROW):
            value = signed_floor(band, a, b)
            print("Band start, signed floors", float(band[0]),
                  *[float(value-phi*size/WINDOW) for phi in (Q(), Q(".005"), Q(".01"))])


def collisions(n):
    m = n//3
    pairs = (n-1)**2//4
    triples = 2*(comb(m, 2)*m+comb(m, 3))
    return pairs, triples


def obstruction():
    for leaves in (2**21, 3**13):
        cap = leaves*MEANS[1]/(WINDOW*LOW-MEANS[1])
        assert cap < Q(1, 2)
        print("Planting leaves and upper", leaves, float(cap))
    n = 3**14
    m = n//3
    pairs, triples = collisions(n)
    assert pairs == sum(comb(2*n//3**j, 2) for j in range(1, 15))
    for band, mean in ((MEANS, Q("1.111")), (NARROW, Q("1.149"))):
        q = mean/(LOW*WINDOW)
        margin = min(mean-band[0], band[1]-mean*HIGH/LOW)
        assert margin > 0
        outside = band[1]*WINDOW/(margin**2*RAW)
        u = q/(1-q)
        z = ball(1-q)
        assert n*u+m*m*u*u < 1
        half = (1-z**n*ball(1+pairs*u**2+comb(m, 2)*m*u**3))/(1-ball(outside))
        print("Prior np, upper raw mean, outside, leaf and half-triple caps",
              float(n*q), float(mean*HIGH/LOW), float(outside), float(1-z**n), float(half))
        assert 2*m*u+Q(3, 2)*m*m*u*u < 1
        for r in (Q(), Q(2*triples, 5*m*m), Q(pairs, n)):
            pair_loss = max(0, pairs-n*r)
            triple_loss = max(0, triples-Q(5, 2)*m*m*r)
            miss = (z.log()*ball(n-r)).exp()*ball(1+pair_loss*u*u+triple_loss*u**3)
            cap = (1-miss)/(1-ball(outside))
            assert 2*cap < 1
            print("Duplicate fraction, conditioned upper", float(r/n), float(cap))


def tiny_trees():
    """All one-trit trees and depth-two perturbations including duplicated outputs."""
    for n in (3, 9):
        m = n//3
        pairs, triples = collisions(n)
        if n == 3:
            masks = [(root, None) for root in product(range(3), repeat=3)]
            maps = list(product(range(n), repeat=n))
        else:
            root = [i//3 for i in range(n)]
            masks = []
            for mode in range(3):
                second = [[i % 3 if root[i] == branch or mode == 0 else
                           0 if mode == 1 else (i+2*branch+1) % 3
                           for i in range(n)] for branch in range(3)]
                masks.append((root, second))
            maps = set()
            for i, j in combinations(range(n), 2):
                for x, y in product(range(n), repeat=2):
                    leaves = list(range(n))
                    leaves[i], leaves[j] = x, y
                    maps.add(tuple(leaves))
        tested = negative = 0
        for root, second in masks:
            def run(flags):
                branch = sum(root[i] for i in flags) % 3
                if second is None:
                    return branch
                return 3*branch+sum(second[branch][i] for i in flags) % 3

            runs = [(flags, run(flags)) for k in range(1, 4)
                    for flags in combinations(range(n), k)]
            for outputs in maps:
                active = set(outputs)
                r = n-len(active)
                failures = [0]*4
                for flags, leaf in runs:
                    if outputs[leaf] not in flags and active.issuperset(flags):
                        failures[len(flags)] += 1
                _, s, bad_pairs, bad_triples = failures
                assert bad_pairs+2*m*s+3*m*r >= pairs
                assert 2*bad_triples+(3*s+5*r)*m*m >= 2*triples
                negative += bad_pairs+2*m*s < pairs
                tested += 1
        assert negative
        print("Labels, tested trees, violations ignoring duplicate cost", n, tested, negative)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 112
    start = process_time()
    populations()
    signed_checks()
    schedules()
    obstruction()
    tiny_trees()
    print("CPU excluding imports", process_time()-start)
