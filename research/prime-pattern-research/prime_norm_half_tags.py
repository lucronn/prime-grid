"""Finite recurrence minima and geometric power tags for a two-word prime selector."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, permutations, product
from math import comb, isqrt
from operator import xor

from overlap_check import factor
from primitive import divide, multiply
from prime_norm_half_rounds import L, PAIR, U, V
from prime_norm_half_words import SLOTS, TINY, budget, hit_bounds
from structure import primes_through


def power(exponent, modulus):
    value, term = 1, 2
    while exponent:
        if exponent % 2:
            value = divide(multiply(value, term), modulus)[1]
        term = divide(multiply(term, term), modulus)[1]
        exponent //= 2
    return value


def polynomial(w):
    order = 2**w-1
    divisors = [p for p, _ in factor(order, primes_through(isqrt(order)))]
    for low in range(3, 2**w, 2):
        modulus = 2**w+low
        if power(order, modulus) == 1 and all(power(order//p, modulus) != 1 for p in divisors):
            return modulus
    raise AssertionError("No full-period polynomial")


def terms(w):
    modulus = polynomial(w)
    words = [0]+[power(i, modulus) for i in range(2**w-1)]
    assert sorted(words) == list(range(2**w))
    return words


def recurrence(words, order):
    """Solve for common binary coefficients by eliminating shifted word columns."""
    bits = max(words).bit_length()
    packed = sum(value << (bits*i) for i, value in enumerate(words))
    limit = (1 << (bits*(len(words)-order)))-1
    basis = {}
    for j in range(order+1):
        v = (packed >> (bits*j)) & limit
        while v and v.bit_length() in basis:
            v ^= basis[v.bit_length()]
        if j == order:
            return v == 0
        if v:
            basis[v.bit_length()] = v


def minima():
    for w in (1, 2, 3):
        n = 2**w
        for prefix in (0, n):
            minimum = n
            for seq in permutations(range(n)):
                words = [prefix+x for x in seq]
                while minimum > 1 and recurrence(words, minimum-1):
                    minimum -= 1
            print("bits, prefix, permutation minimum", w, prefix, minimum)
            if w >= 2+bool(prefix):
                assert minimum == w+1+bool(prefix)
    for w in range(3, 9):
        n = 2**w
        for prefix in (0, n):
            for ordering, degree in ((terms(w), w+1+bool(prefix)), (reversed(range(n)), n//2+1)):
                words = [prefix+x for x in ordering]
                assert recurrence(words, degree) and not recurrence(words, degree-1)
                for step in (2, 5):
                    spaced = [0]*(step*(n-1)+1)
                    spaced[::step] = words
                    assert not recurrence(spaced, step*(degree-1))
                    if degree < n//2:
                        assert recurrence(spaced, step*(degree-1)+1)
    for w in range(17, 23):
        print("bits, modulus, natural and prefix orders", w, polynomial(w), 2**(w-1)+1, w+2)


def good_fraction(h, k):
    return max(F(0), 1-F(k, h-k+1))


def paths():
    tags = terms(4)
    for stride in (1, 4):
        rows = [[tags[(r*4+i) if stride == 1 else (4*i+r)] for i in range(4)]
                for r in range(4)]
        owner = {value: r for r, row in enumerate(rows) for value in row}
        stats = Counter()
        for k in range(1, 5):
            for selected in combinations(range(4), k):
                for choice in product(*(rows[r] for r in selected)):
                    target = owner[reduce(xor, choice)]
                    stats[k, target not in selected] += 1
            if k > 1:
                assert stats[k, True] >= good_fraction(4, k)*comb(4, k)*4**k
        assert stats[2, False] and stats[2, True]
        for mask in range(2**16):
            value = reduce(xor, (rows[i//4][i % 4] for i in range(16) if mask >> i & 1), 0)
            row = owner[value]
            index = 4*row+rows[row].index(value)
            if mask.bit_count() == 1:
                assert (1 << index) == mask
            if mask.bit_count() == 2:
                stats["pair wrong"] += not (mask >> index & 1)
        print("4 by 4 layout", stride, dict(stats))


def scores():
    for h in (4, 8, 16, 32):
        n = SLOTS//h
        p = n*U/L-n*(n-1)*PAIR/L**2
        v = n*V/L
        base, parity = budget(h, 0)
        # Once selected slots matter, use only the unconditional lower bound on emptiness.
        total = sum(comb(h, k)*good_fraction(h, k)*p**k*(1-v)**(h-k-1)
                    for k in range(2, h))
        results = []
        for b in range(26, 33):
            hit, mass = hit_bounds(b)
            empty_strike = max(0, hit-(n-1)*V/L*mass-TINY)
            gain = h*p*(1-v)**(h-1)*total*empty_strike
            results.append(base+gain)
        print("groups, parity, no sieve, TF26 through TF32", h,
              *(round(float(x), 10) for x in (parity, base, *results)))


def geometric():
    high = 127+480*(15+15*24)
    limit = (high-7)//24
    triangular = sum(1 << (i*(i+1)//2) for i in range(isqrt(2*limit)+1))
    euler = reduce(xor, (triangular << (2*j*(3*j-1))
                         for j in range(-isqrt(limit), isqrt(limit)+1)), 0)
    norms = Counter(4*x*x+3*y*y for x in range(1, isqrt(high//4)+1)
                    for y in range(1, isqrt((high-4*x*x)//3)+1))
    stats = Counter()
    for w in (4, 7):
        modulus = polynomial(w)
        tags = terms(w)
        for a in range(16):
            anchor, step = 127+480*a, 480*(9+a)
            row = a % 8
            first = row*16 if w == 7 else 0
            expected = answer = parity = 0
            # Coefficients of E^7/(1+gamma*T) evaluated along the target progression.
            for i in range(16):
                label = anchor+step*i
                bit = (euler >> ((label-7)//24)) & 1
                assert norms[label] % 2 == bit
                position = first+15-i
                if bit:
                    expected ^= tags[position] | (row << 4 if w == 4 else 0)
                if first or i < 15:
                    answer = divide(answer << 1, modulus)[1] ^ bit
                parity ^= bit
            if first:
                answer = divide(multiply(answer, power(first-1, modulus)), modulus)[1]
            if w == 4 and parity:
                answer ^= row << 4
            assert answer == expected
            stats["rows"] += 1
            stats["removed terminal bit"] += not first and bit
    assert stats["removed terminal bit"]
    print("geometric", dict(stats))


if __name__ == "__main__":
    minima()
    paths()
    scores()
    geometric()
