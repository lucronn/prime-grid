"""Complete-word section rank via prime-level residues and random lifts."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, isqrt, prod
from random import Random

from flint import arb, ctx

from cubic_orientation import crt
from quadratic_theta_block import theta
from smooth import row_rank


WIDTH = 8192
GROUPS = 185
SIDE_BITS = 41_146_361
PRIMES = (7, 23, 31, 47, 71, 79)
SLOPES = (1, 3)


def bounds():
    lo, hi = arb(9*2**21), arb(2**27)
    error = arb("2.072")
    available = ((hi-lo)/4-error*(lo.sqrt()+hi.sqrt()))/hi.log()
    available -= hi*arb(".00003714")
    mass = (hi.log()/lo.log()).log()/4+3*error/(lo.sqrt()*lo.log())
    assert available > GROUPS*WIDTH and mass < arb(".028")
    gap = SIDE_BITS-27*GROUPS*(WIDTH+1)
    assert gap > 1000
    diagonal = Q(".87")/1024-comb(WIDTH, 2)*Q("4.75e-12")-Q(".0004")/1024
    # For S=.028, sum S^d/d! over even d>=2 by a geometric majorant.
    square = Q(".028")**2
    cost = (1+Q(1, 2**100))*square/4/(1-square/12)
    lower = diagonal*(1-Q(1, 2**100))-cost-Q(1, 2**20)
    assert lower > Q(1, 2**11)
    print("Available, mass, lift gap, diagonal, crossing charge, retained",
          available.str(12), mass.str(12), gap, float(diagonal), float(cost), float(lower))
    for size, diameter in [(2**184, 184), (comb(GROUPS, 4), 8), (comb(GROUPS, 16), 32)]:
        count_bits = (size-1).bit_length()
        excess = Q(3*diameter*2**26, GROUPS*WIDTH)
        bits = (excess.numerator//excess.denominator+1).bit_length()
        assert 1+excess <= 2**bits
        error_bits = diameter*WIDTH*bits+2*count_bits+50
        print("Code size, diameter, moment bits per prime, error exponent, rank exceeds",
              size, diameter, bits, error_bits, int(size*lower))


def label(k, start, i, t):
    width = 2*4**k
    return (width-1)**2-width*((start+2*i)*t)**2


def simple(n, p):
    return n % p == 0 and n % (p*p) != 0


def positive_points():
    stats = Counter()
    for k in range(3, 7):
        width = 2*4**k
        for slope in range(1, isqrt(width)+1, 2):
            n = label(k, 1, 0, slope)
            if n <= 0:
                continue
            points = theta(n)
            for p in PRIMES:
                if simple(n, p):
                    assert not points
                    stats["zero labels with a simple factor"] += 1
                if n % (p*p) == 0 and points:
                    assert all(x % p == y % p == 0 for x, y in points)
                    stats["nonempty square lifts"] += 1
            stats["labels"] += 1
    assert stats["zero labels with a simple factor"] and stats["nonempty square lifts"]
    print("Positive points", dict(stats))


def roots(k, start, stats):
    table = {}
    for p in PRIMES:
        for t in SLOPES:
            choices = [i for i in range(p) if label(k, start, i, t) % p == 0]
            assert len(choices) == 2
            for i in choices:
                bad = [j for j in range(p) if not simple(label(k, start, i+j*p, t), p)]
                assert len(bad) == 1
                stats["bad square lifts"] += 1
            table[p, t] = choices
        assert set(table[p, 1]).isdisjoint(table[p, 3])
    return table


def lifted(residues, moduli, side, rng):
    value, step = 0, 1
    for r, p in zip(residues, moduli):
        value = crt(value, step, r, p)
        step *= p
    return value+step*rng.randrange(1+(side-1-value)//step)


def samples():
    # k=125, wheel=1, two slopes and a 112-bit index.
    k = 125
    side = 2**56
    width = 2*4**k
    floor = isqrt(width//16)
    start = floor+1+floor % 2
    assert label(k, start, 0, 5) < 0 < label(k, start, side*side-1, 3)
    stats = Counter()
    table = roots(k, start, stats)
    rng = Random(20261218)
    code = [v for v in range(8) if v.bit_count() % 2 == 0]
    for _ in range(128):
        primes = rng.sample(PRIMES, len(PRIMES))
        moduli, targets, pairs = [], [], []
        for p, q in zip(primes[::2], primes[1::2]):
            moduli.append(p*q)
            targets.append(crt(rng.choice(table[p, 1]), p, rng.choice(table[q, 3]), q))
            pairs.append((rng.randrange(p*q), rng.randrange(p*q)))
        cells = {}
        for v in code:
            rows, cols = [], []
            for j, modulus in enumerate(moduli):
                bit = v >> j & 1
                rows.append(pairs[j][bit])
                cols.append((targets[j]-pairs[j][1-bit])*pow(side, -1, modulus) % modulus)
            cells[v] = lifted(rows, moduli, side, rng), lifted(cols, moduli, side, rng)
        gate = {}
        for v, w in product(code, repeat=2):
            i = cells[v][0]+side*cells[w][1]
            values = [label(k, start, i, t) for t in SLOPES]
            gate[v, w] = any(all(not simple(n, p) for p in primes) for n in values)
            if v != w:
                for j, modulus in enumerate(moduli):
                    if (v ^ w) >> j & 1:
                        assert i % modulus == targets[j]
                        p, q = primes[2*j:2*j+2]
                        assert values[0] % p == values[1] % q == 0
                        bad = values[0] % (p*p) == 0 or values[1] % (q*q) == 0
                        assert not gate[v, w] or bad
                        stats["bad packet lifts"] += bad
                        stats["reversed packets"] += 1
        kept = [v for v in code if gate[v, v] and not any(gate[v, w] for w in code if v < w)]
        matrix = [sum(int(gate[v, w]) << j for j, w in enumerate(kept)) for v in kept]
        assert row_rank(matrix) == len(kept)
        stats["retained pivots"] += len(kept)
        stats["upper crossings"] += sum(gate[v, w] for v, w in combinations(code, 2))
        stats["samples"] += 1
    assert stats["retained pivots"] and stats["bad packet lifts"]
    print("Complete slope gates", dict(stats))
    return table


def second_moment(table):
    primes = PRIMES[:3]
    assignments = list(permutations(primes, 2))
    period = prod(primes)
    weights = [0]*period
    for p, q in assignments:
        for r, s in product(table[p, 1], table[q, 3]):
            for i in range(crt(r, p, s, q), period, p*q):
                weights[i] += p*q
    assert sum(weights) == period*4*len(assignments)
    actual = Q(sum(x*x for x in weights), period*(4*len(assignments))**2)
    crossed = Q()
    for first, second in product(assignments, repeat=2):
        if first[0] == second[1] or first[1] == second[0]:
            continue
        crossed += prod(Q(p, 2) for p, q in zip(first, second) if p == q)
    assert actual == crossed/len(assignments)**2
    assert actual > 1
    print("Root likelihood period, second moment", period, actual)


if __name__ == "__main__":
    ctx.threads = 1
    with ctx.workprec(128):
        bounds()
    positive_points()
    second_moment(samples())
