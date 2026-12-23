"""Compare polynomial overlap forecasts with a direct sieve and exact Proth tests."""
from collections import Counter
from gzip import open as gzip_open
from hashlib import sha256
from itertools import combinations
from json import loads
from math import comb, gcd, prod, sqrt
from pathlib import Path
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_poly

ARCHIVE = Path(__file__).resolve().parents[2] / 'quartets'
SHIFTS = [h for h in range(-64, 65, 2) if h]
PRIMES = [q for q in range(17, 4097, 16) if fmpz(q).is_prime()]
EARLY = [q for q in range(17, 258, 8) if fmpz(q).is_prime()]
DEGREE = 1 << 22
LOCAL = prod(q/(q-1) for q in range(2,4097) if fmpz(q).is_prime())


def scale():
    cutoff = 1 << 44
    best = arb.const_euler().exp() * arb(cutoff).log() / (100048064*arb(10).log())
    print("Baseline probability", best)
    for degree in (0, 4, 16, 256):
        bits = 64*(7*degree + 1 + 84*degree + 1) if degree else 0
        upper = (arb(bits)*DEGREE / (44*(cutoff-DEGREE))).exp()
        attempts = (-arb(2).log() / (1-best*upper).log()).ceil().unique_fmpz()
        print("Degree, multiplier, independent attempts, 13-draw percent",
              degree, upper, attempts, best*upper*1300)


def helper_score(bases):
    """Count neighboring fourth powers plus one surviving primes through 257."""
    alive = np.ones((len(bases), len(SHIFTS)), dtype=bool)
    for q in EARLY:
        table = np.array([pow(x, 4, q) != q-1 for x in range(q)])
        offsets = np.array([x % q for x in bases], dtype=np.int32)
        alive &= table[(offsets[:, None] + np.array(SHIFTS, dtype=np.int32)) % q]
    wheel = prod(EARLY)
    for i in range(0, len(bases), 107):
        assert all(alive[i,j] == (gcd((bases[i]+h)**4 + 1, wheel) == 1)
                   for j,h in enumerate(SHIFTS))
    return alive.sum(axis=1)


def matched_score(bases):
    """Posterior survival from entire shift patterns at each new eligible prime."""
    expected = 1.0
    predicted = np.ones(len(bases))
    actual = np.ones(len(bases), dtype=bool)
    x = fmpz_poly([0,1])
    target = x**8 + 1
    resultants = {h: abs(int(target.resultant((x+h)**4 + 1))) for h in SHIFTS}
    common = 0
    for q in PRIMES:
        if q <= 257:
            continue
        tags = [0]*q
        roots = [r for r in range(q) if pow(r, 4, q) == q-1]
        bad = {r for r in range(q) if pow(r, 8, q) == q-1}
        assert len(bad) == 8 and len(roots) == 4
        for j,h in enumerate(SHIFTS):
            collisions = 0
            for r in roots:
                location = (r-h) % q
                tags[location] |= 1 << j
                collisions += location in bad
            assert resultants[h] % q**collisions == 0
            assert bool(collisions) == (resultants[h] % q == 0)
            common += collisions
        size = Counter(tags)
        failures = Counter(tags[r] for r in bad)
        survival = np.array([1-failures[t]/size[t] for t in tags])
        assert abs(survival.sum() - (q-8)) < 1e-8
        rows = bases % q
        predicted *= survival[rows]
        actual &= np.array([r not in bad for r in range(q)])[rows]
        expected *= 1-8/q
    print("Collision incidences, expected sieve rate", common, expected)
    return predicted, actual


def compare(name, score, outcome, predicted=None):
    # Break ties by a fixed permutation independent of the outcomes.
    size = len(score)
    count = size//10
    chosen = np.lexsort((np.random.default_rng(1729).permutation(size), -score))[:count]
    hits = int(outcome[chosen].sum())
    total = int(outcome.sum())
    expected = total*count/size
    sd = sqrt(expected*(1-total/size)*(size-count)/(size-1))
    print(name, "all, hits, picks, selected hits, uniform mean, SD, ratio",
          size, total, count, hits, expected, sd, hits/expected)
    if predicted is not None:
        print("Predicted hits overall and selected", predicted.sum(), predicted[chosen].sum())


def controls(bits):
    k = [j for j in range(1, 1<<bits, 2) if j % 3]
    wheel = prod(q for q in PRIMES if q <= 257)
    bases = [j << bits for j in k if gcd((j<<bits)**8 + 1, wheel) == 1]
    neighbors = helper_score(bases)
    x = np.array(bases, dtype=np.int64)
    score, later = matched_score(x)
    density = LOCAL / (8*np.log(x))
    extended = prod(PRIMES)
    proven = np.zeros(len(bases), dtype=bool)
    for i,b in enumerate(bases):
        n = fmpz(b**8 + 1)
        assert later[i] == (gcd(int(n), extended) == 1)
        if later[i]:
            proven[i] = pow(fmpz(3), (n-1)//2, n) == n-1
            assert proven[i] == n.is_probable_prime()
    print("Distinct before screen", len(k))
    split = 1 << (2*bits-1)
    for side in (x < split, x >= split):
        compare("Shared sieve", score[side], later[side], score[side])
        compare("Shared prime", score[side], proven[side], density[side]*score[side])
        live = side & later
        compare("Shared after direct sieve", score[live], proven[live], density[live])
        compare("Early neighbors", neighbors[side], proven[side])


def archive():
    data = loads((ARCHIVE/'through44-summary.json').read_bytes())['result']
    with gzip_open(ARCHIVE/'through44-factors.u32le.gz','rb') as stream:
        raw = stream.read()
    assert sha256(raw).hexdigest() == data['factor_sha256']
    ledger = np.frombuffer(raw, dtype='<u4')
    assert len(ledger) == 8214570 and np.count_nonzero(ledger == 0) == 5262410
    axes = data['axes']
    assert len(axes) == 120 and prod(axes[-4:]) < 2**83
    odd = [a//(a & -a) for a in axes]
    assert len(set(odd)) == len(axes)
    assert all(fmpz(m).is_prime() and 3 < m < a//m for m,a in zip(odd, axes))
    log10 = arb(prod(axes[:4])).log()*DEGREE/arb(10).log()
    assert 100048064 < log10 < 100048065
    bases, live = [], []
    for i,j,k,l in combinations(range(40),4):
        rank = comb(l,4)+comb(k,3)+comb(j,2)+i
        b = axes[i]*axes[j]*axes[k]*axes[l]
        value = int(ledger[rank])
        if value:
            q = value*2*DEGREE + 1
            assert q < 2**44 and pow(b, DEGREE, q) == q-1
            if q < 2**40:
                continue
        bases.append(b)
        live.append(value == 0)
    compare("Prize sieve", helper_score(bases), np.array(live))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.threads = 1
    ctx.prec = 128
    scale()
    controls(17)
    controls(19)
    controls(20)
    archive()
    print("CPU seconds", process_time()-start)
