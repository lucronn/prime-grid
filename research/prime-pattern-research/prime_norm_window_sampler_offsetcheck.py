"""Frozen inverse-hit ranking check on disjoint depth-twelve toy rows."""

from fractions import Fraction
from itertools import combinations
from math import comb, isqrt, prod, sqrt
from random import Random
from time import process_time

import numpy as np
from flint import fmpz

DEPTH = 12
BITS = 13
ROWS = 720
WIDTH = 64
SEED = 20_261_220
EARLY = (11, 13, 17, 19)
STRIDE = prod(EARLY)
LATE = tuple(p for p in range(23, 252) if all(p % d for d in range(2, isqrt(p)+1)))
SCALE = prod(p-2 for p in LATE)


def layout():
    # Reconstruct progression(12, 5, 1) directly by CRT.
    d = 3**DEPTH
    step = 280*d
    residue, = (i for i in range(280) if i % 8 == 5 and i % 7 == 2 and i % 5 == 1)
    root = 1+d*((residue-1)*pow(d, -1, 280) % 280)
    lower = d**3//2
    origin = lower+(root-lower) % step
    assert origin % d == 1 and origin % 280 == residue
    assert ROWS*WIDTH <= STRIDE and origin+step*(STRIDE << BITS) < d**3
    return origin, step


def struck(base, step, p):
    start = -base*pow(step, -1, p) % p
    return range(start, WIDTH, p)


def nominate():
    origin, step = layout()
    print('origin, step, stride, late primes', origin, step, STRIDE, len(LATE))
    rng = Random(SEED)
    plans = []
    for i in range(ROWS):
        quotient = rng.randrange(1 << BITS)
        start = origin+step*(i*WIDTH+quotient*STRIDE)
        early = set()
        for p in EARLY:
            early.update(struck(start, step, p))
        order = [j for j in range(WIDTH) if j not in early]
        rng.shuffle(order)
        assert len(order) >= 2
        scores = [SCALE]*WIDTH
        for p in LATE:
            for j in struck(start, step, p):
                scores[j] = scores[j]//(p-2)*(p-1)
        selected = sorted(order, key=scores.__getitem__, reverse=True)[:2]
        plans.append((start, quotient, order, selected))
    return step, plans


def miss(total, positives):
    return Fraction(comb(total-positives, 2), comb(total, 2))


def check():
    t0 = process_time()
    step, plans = nominate()
    t1 = process_time()
    eligible = clear = hits = direct = possible = 0
    ranked = random_pair = 0
    expected = variance = direct_mean = Fraction(0)
    conditional = np.ones(1)
    pairs = 0
    differences = []
    for source, quotient, order, selected in plans:
        eligible += len(order)
        outcomes = [0]*WIDTH
        marginal_mean = Fraction(0)
        for bit in range(BITS):
            delta = 1 << bit
            if quotient & delta:
                delta = -delta
            base = source+step*STRIDE*delta
            removed = set()
            for p in LATE:
                removed.update(struck(base, step, p))
            keep = [j for j in order if j not in removed]
            assert len(keep) >= 2
            clear += len(keep)
            winners = 0
            for j in keep:
                if fmpz(base+step*j).is_prime():
                    outcomes[j] |= 1 << bit
                    winners += 1
            hits += winners
            direct += int(bool((outcomes[keep[0]] | outcomes[keep[1]]) & (1 << bit)))
            possible += int(winners > 0)
            marginal_mean += 1-miss(len(order), winners)
            direct_mean += 1-miss(len(keep), winners)

        # A random pair is chosen only once for this entire vector of neighbors.
        hist = [0]*(BITS+1)
        for a, b in combinations(order, 2):
            hist[(outcomes[a] | outcomes[b]).bit_count()] += 1
        m = sum(hist)
        pairs += m
        mean = Fraction(sum(k*n for k, n in enumerate(hist)), m)
        second = Fraction(sum(k*k*n for k, n in enumerate(hist)), m)
        assert mean == marginal_mean and m == comb(len(order), 2)
        expected += mean
        variance += second-mean**2
        conditional = np.convolve(conditional, np.asarray(hist)/m)
        wins = (outcomes[selected[0]] | outcomes[selected[1]]).bit_count()
        ranked += wins
        random_pair += (outcomes[order[0]] | outcomes[order[1]]).bit_count()
        differences.append(wins-float(mean))

    # Validate the floating convolution against exact rational first moments.
    grid = np.arange(len(conditional))-float(expected)
    assert abs(conditional.sum()-1) < 1e-10
    assert abs(grid @ conditional) < 1e-9
    assert abs(grid**2 @ conditional-float(variance)) < 1e-8
    sd = sqrt(variance)
    z = (ranked-float(expected))/sd
    print('rows, targets, eligible targets, direct survivors, primes',
          ROWS, ROWS*WIDTH*BITS, eligible*BITS, clear, hits)
    print('comparisons, ranked, random, own, possible', ROWS*BITS, ranked, random_pair, direct, possible)
    print('eligible pairs, expected, SD, z, relative wins, conditional upper tail',
          pairs, float(expected), sd, z, float(ranked/expected), float(conditional[ranked:].sum()))
    print('expected own, paired mean gain, paired empirical standard error',
          float(direct_mean), float(np.mean(differences)/BITS),
          float(np.std(differences, ddof=1)/(sqrt(ROWS)*BITS)))
    print('CPU seconds ranking, controls', t1-t0, process_time()-t1)


if __name__ == '__main__':
    check()
