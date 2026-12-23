"""Predict a codeword from trial factors, then score its nearest surviving labels."""

from hashlib import sha256
from time import process_time

from proth_cm58wrappartition import N, OLD_N, SIZE, mask, prior_mask
from proth_cm58wrapsigns import (
    K, deeper_mask, eligible, forms, prime_table, report, truth,
)
from proth_diffusion_fareylearn import candidate, ctx, fmpz, np
from proth_diffusion_model import uniform_pmf

SEED = 2_026_121_799
TESTS = (("Test", range(136, 168), 19_173_376),
         ("Replication", range(230, 262), 48_525_312))


def walsh(data):
    """In-place, integer, unnormalized transform."""
    half = 1
    while half < len(data):
        blocks = data.reshape(-1, 2, half)
        left, right = blocks[:, 0], blocks[:, 1]
        left += right
        right *= -2
        right += left
        half *= 2


def choose(scores, bits):
    """Greedy maximum-weight linear basis, in a fixed order."""
    basis = {}
    rows = []
    for b, a in sorted(scores, key=lambda row: (-abs(row[1]), row[0])):
        x = b
        while x:
            bit = x.bit_length()-1
            if bit not in basis:
                basis[bit] = x
                rows.append((b, a))
                break
            x ^= basis[bit]
        if len(rows) == bits:
            return rows
    raise ValueError("increase the number of retained scores to reach full rank")


def distances(labels, rows):
    dist = np.zeros(len(labels), dtype=np.uint8)
    for b, a in rows:
        parity = np.bitwise_count(labels & b) & 1
        dist += parity ^ int(a < 0)
    return dist


def scores_at_size():
    """Split off the three high frequency bits to bound peak working memory."""
    start = process_time()
    earlier = np.frombuffer(prior_mask(), dtype=np.uint8)
    current = np.frombuffer(mask(), dtype=np.uint8)
    assert np.all(current <= earlier)
    width = SIZE//8
    rows = []
    singles = []
    # At most SIZE·OLD_N in any partial sum, including intermediate doubling.
    assert 2*SIZE*OLD_N < 2**63
    total_square = 0
    for prefix in range(8):
        counts = np.zeros(width, dtype=np.int8)
        old_counts = np.zeros_like(counts)
        for h in range(8):
            section = slice(width*h, width*(h+1))
            update = np.subtract if (h & prefix).bit_count() % 2 else np.add
            update(counts, current[section].view(np.int8), out=counts)
            update(old_counts, earlier[section].view(np.int8), out=old_counts)
        data = counts.astype(np.int64)
        data *= OLD_N
        for j in range(0, width, 65536):
            data[j:j+65536] -= old_counts[j:j+65536].astype(np.int64)*N
        walsh(data)
        if prefix == 0:
            assert data[0] == 0
            singles.extend((1 << j, int(data[1 << j])) for j in range(23))
        elif prefix.bit_count() == 1:
            singles.append((prefix*width, int(data[0])))
        # Combine all maxima above the 128th tied cutoff in each section.
        magnitudes = np.abs(data)
        magnitudes.partition(width-128)
        cutoff = int(magnitudes[width-128])
        del magnitudes
        selected = np.flatnonzero((data >= cutoff) | (data <= -cutoff))
        rows.extend((prefix*width+int(b), int(data[b])) for b in selected)
        # Parseval over a prime field avoids overflowing 64-bit integer squares.
        for j in range(0, width, 65536):
            residue = data[j:j+65536] % 1_000_003
            total_square += int(residue @ residue)
        del data
    assert (total_square-SIZE*N*OLD_N*(OLD_N-N)) % 1_000_003 == 0
    chosen = choose(rows, 26)
    print("Strongest single bit and strongest combinations",
          max(singles, key=lambda row: abs(row[1])), chosen[:4])
    print("Basis rows in hexadecimal", [format(b, "x") for b, _ in chosen])
    print("Max probability shift", abs(chosen[0][1])/(2*N*OLD_N))
    print("Mean agreement shift", sum(abs(a) for _, a in chosen)/(52*N*OLD_N))
    hist = np.zeros(27, dtype=np.int64)
    sums = np.zeros((2, 26), dtype=np.int64)
    for start_i in range(0, SIZE, 1 << 20):
        section = slice(start_i, start_i+(1 << 20))
        ids = np.flatnonzero(earlier[section]).astype(np.uint32)+start_i
        kept = current[ids]
        d = np.zeros(len(ids), dtype=np.uint8)
        for j, (b, a) in enumerate(chosen):
            wrong = (np.bitwise_count(ids & b) & 1) ^ int(a < 0)
            sums[0, j] += int(wrong.sum())
            sums[1, j] += int((wrong & kept).sum())
            d += wrong
        hist += np.bincount(d[kept.astype(bool)], minlength=27)
    assert hist.sum() == N
    assert all(2*(N*sums[0, j]-OLD_N*sums[1, j]) == abs(a)
               for j, (_, a) in enumerate(chosen))
    print("Direct agreements, old and new", 1-sums[0].sum()/(26*OLD_N),
          1-sums[1].sum()/(26*N))
    print("Survivors by Hamming distance", hist.tolist())
    print("Full-size CPU", process_time()-start)
    return chosen, hist


def freeze(split, rows, extra, primorial, rng):
    name, exponents, offset = split
    groups = []
    digest = sha256()
    for u in exponents:
        earlier = eligible(u, offset, rows[0], primorial[0])
        current = eligible(u, offset, rows[1], primorial[1])
        data = np.zeros(4096, dtype=np.int64)
        data[current-offset] = len(earlier)
        data[earlier-offset] -= len(current)
        walsh(data)
        assert data[0] == 0
        chosen = choose(enumerate(data.tolist()), 12)
        d = distances(current-offset, chosen)
        primary = current[np.argsort(d, kind="stable")[:K]]
        random = rng.permutation(current)
        deep = random[deeper_mask(u, offset, extra)[random-offset]]
        picks = np.stack((primary, random[:K], deep[:K]))
        digest.update(picks.astype("<u4").tobytes())
        groups.append((u, current, picks, deep, d))
    print(name, "picks SHA-256", digest.hexdigest(), flush=True)
    return groups


def evaluate(name, groups):
    observed = expected = total = 0
    variance = 0.
    pmf = np.ones(1)
    hits = np.zeros(3, dtype=np.int64)
    size = 0
    deep_expected = 0.
    for u, current, picks, deep, d in groups:
        actual = truth(u, current)
        count = int(actual.sum())
        selected = actual[np.searchsorted(current, picks)]
        for i, value in zip(picks.flat, selected.flat, strict=True):
            assert bool(fmpz(candidate(u, i)).is_prime()) == value
        assert int(actual[np.searchsorted(current, deep)].sum()) == count
        hits += selected.sum(axis=1)
        size += len(current)
        deep_expected += K*count/len(deep)
        pmf = np.convolve(pmf, uniform_pmf(len(current), count, K))
        observed += int(d[actual].sum())
        expected += count*d.mean()
        total += 12*count
        variance += count*(len(d)-count)/(len(d)-1)*d.var()
    print("Prime bit agreement, matched, standardized difference",
          1-observed/total, 1-expected/total, (expected-observed)/variance**0.5)
    print("Survivors, primes, primary/random/deeper, deeper mean",
          size, total//12, hits.tolist(), deep_expected)
    report(name, pmf, hits[0])
    return pmf, int(hits[0])


def reduced():
    limit = 1 << 12
    table = prime_table(12*limit)
    sieve = [row for row in forms(12*limit) if table[row[0]] == row[0]]
    bounds = [limit, 6*limit]
    rows = [[row for row in sieve if row[0] <= cutoff] for cutoff in bounds]
    primorial = [fmpz.primorial_ui(cutoff) for cutoff in bounds]
    extra = [row for row in sieve if row[0] > 6*limit]
    rng = np.random.default_rng(SEED)
    batches = [freeze(split, rows, extra, primorial, rng) for split in TESTS]
    total = np.ones(1)
    hits = 0
    for (name, _, _), groups in zip(TESTS, batches, strict=True):
        pmf, selected = evaluate(name, groups)
        total = np.convolve(total, pmf)
        hits += selected
    report("Combined", total, hits)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    reduced()
    scores_at_size()
    print("Total CPU", process_time()-start)
