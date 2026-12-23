"""Phase-weighted neighboring strike counts with a matched random shortlist."""

from cmath import exp
from math import cos, log, pi
from time import process_time

import numpy as np
from flint import fmpz

from prime_norm_window_sampler_occupancy import BLOCKS, WIDTH


def scores(hits, turns):
    left = np.zeros_like(hits)
    right = np.zeros_like(hits)
    left[1:] = hits[:-1]
    right[:-1] = hits[1:]
    return left+right+(left-right)*np.cos(2*pi*turns)


def choose(eligible, order, values, take):
    live = order[eligible[order]]
    # Stable sort preserves the preassigned order within equal scores.
    ranks = np.argsort(-values[live], kind='stable')
    return live[ranks[:take]], live


def packet_check():
    count = 0
    for p in (5, 7, 11, 13, 31):
        for x in range(p):
            for y in (0, 1, p-1):
                labels = [1+6*(x+i*y) for i in range(9)]
                turns = np.array([(x+i*y) % 32 for i in range(9)])/32
                hits = np.array([int(n % p == 0) for n in labels])
                values = scores(hits, turns)
                for i, phase in enumerate(turns):
                    direct = 0
                    for j, sign in ((i-1, 1), (i+1, -1)):
                        if 0 <= j < len(labels):
                            for a in range(p):
                                angle = (a*labels[j] % p)/p
                                direct += cos(2*pi*angle)/p
                                direct += sign*exp(2j*pi*(angle+phase)).real/p
                    assert abs(values[i]-direct) < 1e-12
                    count += 1
    print('direct numerator sums compared', count)


def toy():
    rng = np.random.Generator(np.random.PCG64(332192840))
    size = 1023
    modulus = 2**17
    limit = 32
    early = [p for p in range(11, 32) if fmpz(p).is_prime()]
    late = [p for p in range(37, 252) if fmpz(p).is_prime()]
    totals = np.zeros(6, dtype=np.int64)
    mean = variance = 0
    short = 0
    for x, y in rng.integers(0, modulus, size=(256, 2)):
        z = x+y*np.arange(size)
        labels = 1+210*(2**35+z)
        pre = sum(labels % p == 0 for p in early)
        hits = sum(labels % p == 0 for p in late)
        values = scores(hits, (z % modulus)/modulus)
        chosen, live = choose((pre == 0) & (hits == 0), rng.permutation(size),
                              values, limit)
        take = min(len(live), limit)
        assert len(chosen) == take
        short += take < limit
        if take == 0:
            continue
        truth = np.zeros(size, dtype=bool)
        truth[live] = [fmpz(int(labels[i])).is_prime() for i in live]
        rate = truth[live].mean()
        mean += take*rate
        if take < len(live):
            variance += take*rate*(1-rate)*(len(live)-take)/(len(live)-1)
        permuted = truth.copy()
        permuted[live] = rng.permutation(truth[live])
        totals += [len(live), truth.sum(), len(chosen), truth[chosen].sum(),
                   truth[live[:limit]].sum(), permuted[chosen].sum()]
    print('live, prime, kept, ranked, random, shuffled', totals, 'short rows', short)
    print('shuffle mean, sd, ranked recall, enrichment',
          mean, variance**.5, totals[3]/totals[1], totals[3]/mean)


def grid():
    rng = np.random.Generator(np.random.PCG64(109499900))
    positions = np.arange(WIDTH)
    seconds = 0
    checksum = 0
    start = process_time()
    for _ in range(BLOCKS):
        x, y = rng.integers(0, 2**32, size=2)
        live = rng.random(WIDTH) < .625
        hits = rng.poisson(log(52/32), WIDTH)
        order = rng.permutation(WIDTH)
        t = process_time()
        turns = ((x+positions*y) % 2**32)/2**32
        selected, _ = choose(live & (hits == 0), order, scores(hits, turns), 1024)
        seconds += process_time()-t
        assert len(selected) == 1024
        checksum += int(selected.sum())
    print('synthetic grid, ranking CPU, total CPU, checksum',
          BLOCKS*WIDTH, seconds, process_time()-start, checksum)


if __name__ == '__main__':
    packet_check()
    toy()
    grid()
