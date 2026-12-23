"""Exact ternary windows and noisy sampling on the determinant-58 list."""

from fractions import Fraction
from hashlib import sha256
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from proth_cm58wrapcollision import FIRST, M, N, SIZE, mask
from proth_cm58wrapsigns import (
    K, LIMIT, choose, deeper_mask, eligible, evaluate, forms, prime_table, report, truth,
)

WIDTH = 12
SIDE = 3**6
WORDS = SIDE**2
TRAIN = range(79, 95), 13_840_061
TESTS = (("Test", range(157, 181), 34_128_121),
         ("Replication", range(235, 259), 55_380_203))
SEED = 2_026_121_961


def multiplier(i):
    return 29*(FIRST+6*int(i))**2


def constants(m):
    """Prove both quotients by interval arithmetic for the full range of k."""
    log2, log3 = arb(2).log(), arb(3).log()
    j = int(((m+63)*log2/log3).floor().unique_fmpz())
    values = []
    for t in (j, j+60):
        x = (t*log3-m*log2).exp()
        a = int(x.floor().unique_fmpz())
        # The floor survives replacing k by k+2^-m even when a is a multiple of k.
        assert x-a > arb(2)**-16
        assert (a//multiplier(0)).bit_length() <= m-16
        values.append(a)
    return j, *values


def parity_table():
    """Parity of the number of nonzero trits in eight positions."""
    table = np.zeros(3**8, dtype=np.uint8)
    for i in range(1, len(table)):
        table[i] = table[i//3] ^ int(i % 3 != 0)
    return table


def prefix(live, j, a, table):
    flags = bytearray()
    start = runs = used = 0
    first = None
    while start < SIZE:
        q = a//multiplier(start)
        last = SIZE-1 if q == 0 else min(SIZE-1, (isqrt(a//(29*q))-FIRST)//6)
        assert start <= last and a//multiplier(last) == q
        runs += 1
        count = live.count(1, start, last+1)
        if count:
            if first is None:
                first = (q, count)
            final = q, count
            used += 1
            bit = j & 1
            while q:
                q, low = divmod(q, len(table))
                bit ^= int(table[low])
            flags.extend(bytes([bit])*count)
        start = last+1
    assert len(flags) == N
    print("Quotient runs, occupied, first and last (q, count)", runs, used, first, final)
    return flags


def backward(m, group):
    """Sixteen trits of -1/n by lifting the inverse at doubling precision."""
    modulus = 3**16
    s = (FIRST+6*group) % modulus
    coef = 29*pow(2, m, modulus) % modulus
    n = (1+(s*s % modulus)*coef) % modulus
    inv = 2
    for mod in (9, 81, 6561, modulus):
        inv = inv*(2-n*inv % mod) % mod
    return modulus-inv


def features(a60, group, back):
    fw = np.fromiter((a60//multiplier(i) % SIDE for i in group.tolist()),
                     dtype=np.int64, count=len(group))
    return fw+SIDE*(back//3 % SIDE)


def diffuse(counts, diagonal=4):
    """Apply the ternary kernel with unit off-diagonal weights on twelve axes."""
    out = np.array(counts, dtype=np.int64, copy=True)
    assert out.shape[-1] == WORDS
    assert int(out.max())*(diagonal+2)**WIDTH < 2**63
    for j in range(WIDTH):
        a = out.reshape(-1, 3, 3**j)
        a[:] = (diagonal-1)*a+a.sum(axis=1, keepdims=True)
    if diagonal == 4:
        assert np.array_equal(out.sum(axis=-1), counts.sum(axis=-1)*6**WIDTH)
    return out


def ceiling(mass):
    """Mass in units of the weight of the heaviest individual label."""
    for hits in (1, 8):
        failure = Fraction(1)
        for attempt in range(12):
            failure *= 1-hits/(mass-attempt)
        print("Hits, adaptive upper probability", hits, float(1-failure))


def ratio_ceiling(hist):
    # Rounding down the square roots preserves the lower bound on total mass.
    scale = 10000
    roots = np.array([isqrt(i*scale**2) for i in range(int(hist.max())+1)])
    sums = diffuse(roots[hist], diagonal=10)
    center = int(sums.argmin())
    minimum = int(sums[center])
    mass = Fraction(minimum, scale*10**WIDTH)**2/Fraction(6, 5)**WIDTH
    print("Ratio bound center, sum, mass, peak factor", center, minimum,
          float(mass), float(N/mass))
    ceiling(mass)


def population():
    start = process_time()
    live = mask()
    loaded = process_time()
    j, a, a60 = constants(M)
    print("J, A, A60", j, a, a60)
    table = parity_table()
    front = prefix(live, j, a, table)
    print("Prefix count, digest", front.count(1), sha256(front).hexdigest())
    front_time = process_time()
    flags = np.frombuffer(live, dtype=np.uint8)
    hist = np.zeros(WORDS, dtype=np.int64)
    digest = sha256()
    back_time = 0.
    ones = 0
    word_hash = sha256()
    for first in range(0, SIZE, 1 << 20):
        t = process_time()
        group = first+np.flatnonzero(flags[first:first+(1 << 20)])
        back = backward(M, group)
        bits = table[back//len(table)] ^ table[back % len(table)]
        digest.update(bits.tobytes())
        ones += int(bits.sum())
        for r in (0, len(group)//2, -1):
            n = 1+multiplier(group[r])*pow(2, M, 3**16)
            assert back[r] == -pow(n, -1, 3**16) % 3**16
        back_time += process_time()-t
        words = features(a60, group, back)
        hist += np.bincount(words, minlength=WORDS)
        word_hash.update(words.astype("<u4").tobytes())
    print("Backward count, digest", ones, digest.hexdigest())
    print("Forward and backward words SHA-256", word_hash.hexdigest())
    assert hist.sum() == N
    mass = diffuse(hist)
    least = int(mass.argmin())
    assert hist[least] and N*6**WIDTH < 2**63
    peak = int(4**WIDTH)
    print("Word occupancy min, max, nonempty", hist.min(), hist.max(), np.count_nonzero(hist))
    print("Min center, min mass, max mass, peak factor", least, mass[least],
          mass.max(), N*peak/int(mass[least]))
    ceiling(Fraction(int(mass[least]), peak))
    ratio_ceiling(hist)
    print("Mask, prefix, backward, remaining, total CPU", loaded-start, front_time-loaded,
          back_time, process_time()-front_time-back_time, process_time()-start)


def prepare(u, offset, sieve, primorial):
    group = eligible(u, offset, sieve, primorial)
    m = 2*u+1
    start = process_time()
    j, a, a60 = constants(m)
    back = backward(m, group)
    words = features(a60, group, back)
    for r in range(0, len(group), 113):
        k = multiplier(group[r])
        n = 1+(k << m)
        assert 3**j//n == a//k
        assert 3**(j+60)//n == a60//k
        assert back[r] == -pow(n, -1, 3**16) % 3**16
    return group, words, process_time()-start


def planted(words):
    return words % 3 == (words//SIDE) % 3


def train(sieve, primorial, rng):
    counts = np.zeros((4, WORDS), dtype=np.int64)
    for u in TRAIN[0]:
        group, words, _ = prepare(u, TRAIN[1], sieve, primorial)
        target = truth(u, group)
        for row, selected in zip(counts, (words, words[target], words[rng.permutation(target)],
                                           words[planted(words)]), strict=True):
            row += np.bincount(selected, minlength=WORDS)
    start = process_time()
    mass = diffuse(counts)
    for query in (0, 2026, WORDS-1):
        indices = np.arange(WORDS)
        weight = np.ones(WORDS, dtype=np.int64)
        for j in range(WIDTH):
            weight[indices % 3 == query//3**j % 3] *= 4
            indices //= 3
        assert np.array_equal(mass[:, query], counts @ weight)
    total, hits = map(int, counts[:2].sum(axis=1))
    peak = max(Fraction(int(h)*(total-hits), int(a-h)*hits)
               for a, h in zip(mass[0], mass[1], strict=True))
    print("Training, primes, fit with controls CPU, peak ratio", total, hits,
          process_time()-start, peak, float(peak))
    return mass


def freeze(split, mass, sieve, extra, primorial, rng):
    name, exponents, offset = split
    groups = []
    preparation = ranking = 0.
    digest = sha256()
    for u in exponents:
        group, words, seconds = prepare(u, offset, sieve, primorial)
        preparation += seconds
        start = process_time()
        primary, shuffled, control = choose(group, words, mass)
        ranking += process_time()-start
        digest.update(primary.astype("<u4").tobytes())
        random = rng.permutation(group)
        deeper = random[deeper_mask(u, offset, extra)[random-offset]]
        planted_hits = planted(words[np.searchsorted(group, control)]).sum()
        picks = np.stack((primary, shuffled, random[:K], deeper[:K]))
        groups.append((u, group, picks, deeper, planted_hits))
    print(name, "feature, ranks CPU, primary SHA-256", preparation, ranking,
          digest.hexdigest(), flush=True)
    return groups


def prediction():
    start = process_time()
    rng = np.random.default_rng(SEED)
    table = prime_table(2*LIMIT)
    rows = [row for row in forms(2*LIMIT) if table[row[0]] == row[0]]
    sieve = [row for row in rows if row[0] <= LIMIT]
    extra = [row for row in rows if row[0] > LIMIT]
    primorial = fmpz.primorial_ui(LIMIT)
    mass = train(sieve, primorial, rng)
    frozen = [freeze(split, mass, sieve, extra, primorial, rng) for split in TESTS]
    total = np.ones(1)
    hits = 0
    for (name, _, _), groups in zip(TESTS, frozen, strict=True):
        pmf, selected = evaluate(name, groups)
        total = np.convolve(total, pmf)
        hits += selected
    report("Combined", total, hits)
    print("Prediction CPU", process_time()-start)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 256
    population()
    prediction()

