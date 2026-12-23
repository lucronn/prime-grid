"""Short two-base Proth chains, exact Jacobi symbols and binary diffusion."""

from fractions import Fraction
from hashlib import sha256
from time import process_time

from proth_diffusion_discrete import diffuse
from proth_diffusion_fareyheat import (
    K, LIMIT, candidate, ctx, deeper_mask, eligible, fmpz, forms, np, prime_table,
    truth, uniform_pmf,
)

TRAIN = range(72, 88), 11_608_173
TESTS = (("Test", range(150, 174), 31_419_043),
         ("Replication", range(244, 268), 60_174_117))
SEED = 2_026_121_843
WIDTH = 16


def observe(u, index):
    n = fmpz(candidate(u, index))
    k = (n-1) >> (2*u+1)
    word = 0
    for base, shift in ((3, 0), (2, 8)):
        x = pow(fmpz(base), k, n)
        for j in range(8):
            if j:
                x = (x*x) % n
            sign = (1+x).jacobi(n)
            if not sign:
                factor = (1+x).gcd(n)
                assert 1 < factor < n and n % factor == 0
                return -1
            if sign == 1:
                word |= 1 << (shift+j)
    return word


def prepare(u, offset, sieve, primorial):
    group = eligible(u, offset, sieve, primorial)
    start = process_time()
    words = np.fromiter((observe(u, i) for i in group), np.int32, count=len(group))
    valid = words >= 0
    return group[valid], words[valid], int((~valid).sum()), process_time()-start


def planted(words):
    return ((words ^ (words >> 8)) & 1) == 0


def train(sieve, primorial, rng):
    counts = np.zeros((4, 1 << WIDTH), dtype=np.int64)
    zeros = 0
    start = process_time()
    for u in TRAIN[0]:
        group, words, removed, _ = prepare(u, TRAIN[1], sieve, primorial)
        zeros += removed
        labels = truth(u, group)
        for row, sample in zip(counts, (words, words[labels], words[rng.permutation(labels)],
                                        words[planted(words)]), strict=True):
            row += np.bincount(sample, minlength=len(row))
    trained = process_time()
    mass = diffuse(counts, WIDTH)
    size, primes, _, _ = map(int, counts.sum(axis=1))
    assert np.array_equal(mass.sum(axis=1), counts.sum(axis=1)*4**WIDTH)
    for query in (0, 2026, 65535):
        dist = np.bitwise_count(np.arange(1 << WIDTH, dtype=np.uint32) ^ query)
        assert np.array_equal(mass[:, query], counts @ (3**(WIDTH-dist.astype(np.int64))))
    likelihood = [Fraction(int(good)*(size-primes), int(total-good)*primes)
                  for total, good in zip(mass[0], mass[1], strict=True)]
    peak = max(likelihood)
    print("Training total, primes, zeros, prep CPU, fit and diagnostics CPU", size, primes,
          zeros, trained-start, process_time()-trained)
    print("Peak word, likelihood ratio exact and rounded", likelihood.index(peak), peak, float(peak))
    return mass


def choose(group, words, mass):
    weights = mass[:, words].tolist()
    for numerators in weights[1:]:
        values = [Fraction(a, b) for a, b in zip(numerators, weights[0], strict=True)]
        # Stable sort with the initial group in increasing index order.
        order = sorted(range(len(values)), key=values.__getitem__, reverse=True)
        yield group[order[:K]]


def freeze(split, mass, sieve, extra, primorial, rng):
    name, exponents, offset = split
    groups = []
    features = ranking = additional = 0.
    zeros = 0
    digest = sha256()
    for u in exponents:
        group, words, removed, seconds = prepare(u, offset, sieve, primorial)
        zeros += removed
        features += seconds
        start = process_time()
        primary, shuffled, positive = choose(group, words, mass)
        ranking += process_time()-start
        digest.update(primary.astype("<u4").tobytes())
        random = rng.permutation(group)
        start = process_time()
        deeper = random[deeper_mask(u, offset, extra)[random-offset]]
        additional += process_time()-start
        planted_hits = planted(words[np.searchsorted(group, positive)]).sum()
        picks = np.stack((primary, shuffled, random[:K], deeper[:K]))
        groups.append((u, group, picks, deeper, planted_hits))
    print(name, "zeros, feature CPU, three rankings CPU, extra sieve CPU", zeros,
          features, ranking, additional)
    print(name, "primary picks SHA-256", digest.hexdigest(), flush=True)
    return groups


def report(name, pmf, hits):
    expected = pmf @ np.arange(len(pmf))
    assert abs(pmf.sum()-1) < 1e-10
    print(name, "hits, mean, lift, tail, central interval", hits, expected, hits/expected,
          pmf[hits:].sum(), np.searchsorted(pmf.cumsum(), [0.025, 0.975]))


def evaluate(name, groups):
    pmf = np.ones(1)
    totals = np.zeros(4, dtype=np.int64)
    size = primes = planted_hits = 0
    extra_mean = reference = 0.
    lengths = []
    for u, group, picks, deeper, control in groups:
        start = process_time()
        targets = truth(u, group)
        reference += process_time()-start
        selected = targets[np.searchsorted(group, picks)]
        for i, label in zip(picks.flat, selected.flat, strict=True):
            assert bool(fmpz(candidate(u, i)).is_prime()) == label
        count = int(targets.sum())
        assert targets[np.searchsorted(group, deeper)].sum() == count
        size += len(group)
        primes += count
        planted_hits += control
        totals += selected.sum(axis=1)
        extra_mean += K*count/len(deeper)
        pmf = np.convolve(pmf, uniform_pmf(len(group), count, K))
        lengths.extend(candidate(u, i).bit_length() for i in (group[0], group[-1]))
    print(name, "bits, survivors, primes, reference CPU", min(lengths), max(lengths),
          size, primes, reference)
    print("Picks per method, primary, shuffled, random, extra, extra mean, planted",
          len(groups)*K, totals.tolist(), extra_mean, planted_hits)
    report(name, pmf, totals[0])
    return pmf, int(totals[0])


def main():
    ctx.threads = 1
    assert LIMIT == 131072 and K == 12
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
    print("Total CPU", process_time()-start)


if __name__ == "__main__":
    main()
