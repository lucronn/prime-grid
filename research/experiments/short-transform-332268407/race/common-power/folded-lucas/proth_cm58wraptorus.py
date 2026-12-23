"""Denoise six projected Euler quotients with exact walks on a product of cycles."""

from fractions import Fraction
from hashlib import sha256
from math import ceil, comb, log, log1p
from pathlib import Path
from sys import argv
from time import process_time

from proth_cm58wrapsigns import (
    K, LIMIT, candidate, ctx, deeper_mask, eligible, evaluate, fmpz, forms, np,
    prime_table, report, truth,
)
from proth_cm58wrappartition import FIRST, M, SIZE, pairs, read_archive, store, verify
from proth_cm58wrapprefixrank import HIGH as LOW, N as OLD_N, mask as prior_mask

FIELDS = (263, 347, 359, 383, 467, 479)
CELLS = 8**len(FIELDS)
TRAIN = range(61, 85), 5_485_109
TESTS = (("Holdout", range(112, 144), 23_817_211),
         ("Replication", range(202, 234), 45_521_107))
SEED = 2_026_122_013
START = LOW+(1 << 23)
HIGH = START+2*SIZE
N = 11_187_444
ARCHIVE = Path(__file__).with_suffix(".bits")
PAIR_HASH = "c23b0cf0d5939e9d5c4d678f261095d2e50bf91a3aaa91717d9185d2091c2191"
MASK_HASH = "f169fcd8f6cd8befcf7b6211beceae953c3af4171ec67ed4d58b2e88920a429e"


def project(m, indices):
    """Bin each rational projection. Reduce before squaring to avoid int64 overflow."""
    s = FIRST+6*indices.astype(np.int64)
    words = np.zeros(len(s), dtype=np.int32)
    for p in FIELDS:
        base = pow(3, 29*pow(2, m-1, p-1), p)
        powers = np.array([pow(base, j, p) for j in range(p-1)])
        inverses = np.array([0]+[pow(j, -1, p) for j in range(1, p)])
        num = powers[(s % (p-1))**2 % (p-1)]+1
        den = (1+29*pow(2, m, p)*(s % p)**2) % p
        assert np.all(den)
        x = num*inverses[den] % p
        words *= 8
        words += (8*x//p).astype(np.int32)
    return words


def diffuse(counts):
    data = counts.reshape((len(counts),)+(8,)*len(FIELDS))
    for _ in range(3):
        for axis in range(1, data.ndim):
            data = 2*data+np.roll(data, 1, axis)+np.roll(data, -1, axis)
    mass = data.reshape(counts.shape)
    assert np.array_equal(mass.sum(axis=1), counts.sum(axis=1)*4**(3*len(FIELDS)))
    assert np.all(mass[0] > 0)
    return mass


def planted(words):
    return (words//8**5 < 2) & (words//8**4 % 8 < 2)


def train(sieve, primorial, rng):
    start = process_time()
    counts = np.zeros((4, CELLS), dtype=np.int64)
    for u in TRAIN[0]:
        group = eligible(u, TRAIN[1], sieve, primorial)
        words = project(2*u+1, group)
        prime = truth(u, group)
        for row, sample in zip(counts, (words, words[prime], words[rng.permutation(prime)],
                                        words[planted(words)]), strict=True):
            row += np.bincount(sample, minlength=CELLS)
    before = process_time()
    mass = diffuse(counts)
    size, primes = map(int, counts[:2].sum(axis=1))
    assert np.all(mass[1] < mass[0])
    peak = max(Fraction(int(a)*(size-primes), int(b-a)*primes)
               for a, b in zip(mass[1], mass[0], strict=True))
    print("Training, primes, data CPU, diffusion and peak CPU", size, primes,
          before-start, process_time()-before)
    print("Maximum likelihood ratio", peak, float(peak))
    return mass


def choose(group, words, mass):
    totals, *rows = mass[:, words].tolist()
    for row in rows:
        ratios = [Fraction(a, b) for a, b in zip(row, totals, strict=True)]
        order = sorted(range(len(group)), key=ratios.__getitem__, reverse=True)
        yield group[order[:K]]


def freeze(split, mass, sieve, extra, primorial, rng):
    name, exponents, offset = split
    groups = []
    digest = sha256()
    features = ranking = additional = 0.
    for u in exponents:
        group = eligible(u, offset, sieve, primorial)
        start = process_time()
        words = project(2*u+1, group)
        ready = process_time()
        primary, shuffled, positive = choose(group, words, mass)
        done = process_time()
        features += ready-start
        ranking += done-ready
        for i, word in zip(group[::257], words[::257], strict=True):
            n = candidate(u, i)
            literal = 0
            for p in FIELDS:
                x = (pow(3, (n-1)//2, p)+1)*pow(n, -1, p) % p
                literal = 8*literal+8*x//p
            assert word == literal
        digest.update(primary.astype("<u4").tobytes())
        random = rng.permutation(group)
        start = process_time()
        deeper = random[deeper_mask(u, offset, extra)[random-offset]]
        additional += process_time()-start
        planted_hits = planted(words[np.searchsorted(group, positive)]).sum()
        picks = np.stack((primary, shuffled, random[:K], deeper[:K]))
        groups.append((u, group, picks, deeper, planted_hits))
    print(name, "feature, three rankings, extra sieve CPU", features, ranking, additional)
    print(name, "picks SHA-256", digest.hexdigest(), flush=True)
    return groups


def paired_comparison(mass, sieve, primorial):
    """Check the fixed ranking on new indices with one matched random control per pick."""
    rng = np.random.default_rng(SEED+1)
    digest = sha256()
    frozen = []
    begin = process_time()
    for j in range(8):
        offset = 62_900_000+4096*j
        for u in range(128, 192):
            group = eligible(u, offset, sieve, primorial)
            words = project(2*u+1, group)
            primary, = choose(group, words, mass[:2])
            pool = np.setdiff1d(group, primary, assume_unique=True)
            matched = rng.choice(pool, size=K, replace=False)
            picks = np.stack((primary, matched))
            digest.update(picks.astype("<u4").tobytes())
            frozen.append((u, picks))
    print("Paired SHA-256", digest.hexdigest(), flush=True)
    ready = process_time()
    counts = np.zeros(4, dtype=np.int64)
    for u, picks in frozen:
        actual = truth(u, picks.ravel()).reshape(picks.shape)
        for i, value in zip(picks.flat, actual.flat, strict=True):
            assert bool(fmpz(candidate(u, i)).is_prime()) == value
        counts += np.bincount(2*actual[0]+actual[1], minlength=4)
    neither, losses, wins, both = map(int, counts)
    different = wins+losses
    tail = sum(comb(different, j) for j in range(wins, different+1))/2**different
    print("Pairs neither, control only, model only, both", neither, losses, wins, both)
    print("Model hits, matched hits, paired tail", wins+both, losses+both, tail)
    print("Pairs selection, paired tests and FLINT CPU", ready-begin, process_time()-ready)


def reduced():
    assert LIMIT == 131072 and K == 12 and all(fmpz(p).is_prime() for p in FIELDS)
    rng = np.random.default_rng(SEED)
    table = prime_table(2*LIMIT)
    rows = [row for row in forms(2*LIMIT) if table[row[0]] == row[0]]
    sieve = [row for row in rows if row[0] <= LIMIT]
    extra = [row for row in rows if row[0] > LIMIT]
    primorial = fmpz.primorial_ui(LIMIT)
    mass = train(sieve, primorial, rng)
    batches = [freeze(split, mass, sieve, extra, primorial, rng) for split in TESTS]
    distribution = np.ones(1)
    hits = 0
    for (name, _, _), groups in zip(TESTS, batches, strict=True):
        pmf, found = evaluate(name, groups)
        distribution = np.convolve(distribution, pmf)
        hits += found
    report("Combined", distribution, hits)
    paired_comparison(mass, sieve, primorial)
    return mass


def top_tenth(flags, mass):
    """Use the order statistic on cells, then check its cutoff with integer products."""
    counts = np.zeros(CELLS, dtype=np.int64)
    words = np.empty(int(flags.sum()), dtype=np.int32)
    pos = 0
    for start in range(0, SIZE, 1 << 18):
        ids = start+np.flatnonzero(flags[start:start+(1 << 18)])
        block = project(M, ids)
        words[pos:pos+len(ids)] = block
        pos += len(ids)
        np.add.at(counts, block, 1)
    assert pos == len(words)
    k = pos//10
    denominator, numerator = mass[:2]
    order = np.argsort(-numerator/denominator)
    boundary = order[np.searchsorted(counts[order].cumsum(), k)]
    a, b = int(numerator[boundary]), int(denominator[boundary])
    signs = np.fromiter((int(x)*b-int(y)*a for x, y in zip(numerator, denominator, strict=True)),
                        dtype=object, count=CELLS)
    above, tied = signs > 0, signs == 0
    needed = k-int(counts[above].sum())
    assert 0 < needed <= counts[tied].sum()
    keep = above[words]
    keep[np.flatnonzero(tied[words])[:needed]] = True
    selected = np.zeros(len(flags), dtype=bool)
    pos = 0
    for start in range(0, SIZE, 1 << 18):
        block = flags[start:start+(1 << 18)].view(bool)
        end = pos+int(block.sum())
        selected[start:start+len(block)][block] = keep[pos:end]
        pos = end
    assert selected.sum() == k
    print("Full-size cells occupied, top size, SHA-256", np.count_nonzero(counts),
          k, sha256(selected).hexdigest())
    return selected


def holdout(flags, data, mass):
    before = process_time()
    selected = top_tenth(flags, mass)
    total, k = int(flags.sum()), int(selected.sum())
    print("Initial pool, ranking CPU", total, process_time()-before)
    primes, ids = data.T
    for lower in (START, START+SIZE):
        hit = np.unique(ids[(primes > lower) & (primes <= lower+SIZE)])
        hit = hit[flags[hit] == 1]
        observed = int(selected[hit].sum())
        expected = k*len(hit)/total
        variance = expected*(1-k/total)*(total-len(hit))/(total-1)
        print("Lower bound, exclusions, selected, expected, z", lower, len(hit),
              observed, expected, (observed-expected)/variance**0.5)


def extend(mass=None):
    live = prior_mask()
    assert live.count(1) == OLD_N
    flags = np.frombuffer(live, dtype=np.uint8)
    data = pairs(live, extension=True)
    verify(data, flags, extension=True)
    assert sha256(data.astype("<u4", copy=False)).hexdigest() == PAIR_HASH
    flags[data[data[:, 0] <= START, 1]] = 0
    if mass is not None:
        holdout(flags, data, mass)
    flags[data[:, 1]] = 0
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    print("Added exclusions, total excluded, survivors, SHA-256", OLD_N-N, SIZE-N, N, MASK_HASH)
    return live


def mask():
    return read_archive(ARCHIVE, MASK_HASH) or extend()


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    model = reduced()
    live = extend(model)
    if "--mask" in argv:
        store(live, ARCHIVE, MASK_HASH)
        assert mask() == live
    for expected in (1.78825, 1.5):
        trials = ceil(log(0.5)/log1p(-expected/N))
        print("Mean, trials, T4-years, required marginal lift", expected, trials,
              ((trials+1)*2300000+1000)/31536000, (1-0.5**(1/K))*N/expected)
    print("Total CPU", process_time()-begin)
