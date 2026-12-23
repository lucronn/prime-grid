"""Exact end coefficients of a cyclic subset product via short periodic tables."""

from functools import lru_cache
from hashlib import sha256
from math import isqrt
from time import process_time

from proth_diffusion_fareyboxneural import WIDTH, fit, planted, score
from proth_diffusion_fareyheat import (
    K, LIMIT, candidate, ctx, deeper_mask, eligible, fmpz, forms, np, prime_table,
    report, truth,
)

CUT = 14
TRAIN = range(51, 67), 6_196_981
SPLITS = (
    ("Test", range(123, 143), 16_314_311),
    ("Replication", range(211, 231), 41_315_303),
)
SEED = 2_026_121_803


def pentagonal(j):
    return j*(3*j-1)//2


def partitions(b, length):
    values = bytearray(length)
    values[0] = 1
    for j in range(1, b+1):
        for t in range(j, length):
            values[t] ^= values[t-j]
    return values


def split_periods(b):
    """Write restricted partition parity as an XOR of short periodic rows."""
    periods = []
    for d in range(1, b+1, 2):
        order = sum(j & -j for j in range(d, b+1, d))
        periods.append(d << (order-1).bit_length())
    periods = [p for p in periods if not any(q != p and q % p == 0 for q in periods)]
    length = sum(periods)
    target = partitions(b, length)
    residual = sum(v << j for j, v in enumerate(target))
    basis = {}
    locations = []
    for period in periods:
        for residue in range(period):
            word = sum(1 << j for j in range(residue, length, period))
            mask = 1 << len(locations)
            locations.append((period, residue))
            while word:
                pivot = word.bit_length()-1
                if pivot not in basis:
                    basis[pivot] = word, mask
                    break
                row, tags = basis[pivot]
                word ^= row
                mask ^= tags
    solution = 0
    while residual:
        row, tags = basis[residual.bit_length()-1]
        residual ^= row
        solution ^= tags
    rows = {p: np.zeros(p, dtype=np.uint8) for p in periods}
    for j, (p, r) in enumerate(locations):
        rows[p][r] = (solution >> j) & 1
    return [row for row in rows.values() if row.any()]


@lru_cache(None)
def tables(b):
    result = []
    for row in split_periods(b):
        p = len(row)
        offsets = np.arange(p)[:, None]
        j = np.arange(1, 4*p+1)
        prefixes = []
        for sign in (1, -1):
            terms = row[(offsets-pentagonal(sign*j)) % p]
            prefix = np.bitwise_xor.accumulate(terms, axis=1)
            assert not prefix[:, -1].any()
            prefixes.append(np.roll(prefix, 1, axis=1))
        result.append((row, *prefixes))
    return result


def strip(number, steps):
    """Admissible positive and negative pentagonal indices near steps*number."""
    endpoint = steps*number
    root = isqrt(24*endpoint+1)
    left, right = (root+1)//6, (root-1)//6
    gap = min(pentagonal(left+1), pentagonal(-right-1))-endpoint
    return left, right, gap


def term(b, t):
    """Single coefficient [X^t] of the Euler product over j>b."""
    root = isqrt(24*t+1)
    if b == 0:
        return int(root*root == 24*t+1)
    left, right = (root+1)//6, (root-1)//6
    value = 0
    for row, plus, minus in tables(b):
        p = len(row)
        value ^= int(row[t % p] ^ plus[t % p, left % (4*p)] ^ minus[t % p, right % (4*p)])
    return value


def scalar(n, w, r):
    assert n > 3*(w+1)+r
    answer = 0
    for a in range(w+1):
        for b in range(w+1-a):
            answer ^= term(b, (w-a-b)*n+3*a+r)
    return answer


def edges(numbers):
    """All candidates at once. Only pentagonal crossings need individual handling."""
    assert min(numbers) > 3*(CUT+1)+2
    size = len(numbers)
    result = np.zeros((size, CUT+1, 2), dtype=np.uint8)
    for w in range(CUT+1):
        for a in range(w+1):
            for r in (1, 2):
                result[:, w, r-1] ^= term(w-a, 3*a+r)
    reduced = {}
    exceptional = np.zeros(size, dtype=bool)
    for m in range(1, CUT+1):
        bounds = [strip(n, m) for n in numbers]
        exceptional |= np.array([gap <= 3*(CUT-m)+2 for _, _, gap in bounds])
        # For b=0 a positive offset can contribute only at a pentagonal crossing.
        for b in range(1, CUT-m+1):
            for row, plus, minus in tables(b):
                p = len(row)
                if p not in reduced:
                    reduced[p] = np.array([n % p for n in numbers])
                low = np.array([left % (4*p) for left, _, _ in bounds])
                high = np.array([right % (4*p) for _, right, _ in bounds])
                base = m*reduced[p]
                for a in range(CUT-m-b+1):
                    for r in (1, 2):
                        t = (base+3*a+r) % p
                        result[:, m+b+a, r-1] ^= row[t] ^ plus[t, low] ^ minus[t, high]
    for index in np.flatnonzero(exceptional):
        for w in range(CUT+1):
            for r in (1, 2):
                result[index, w, r-1] = scalar(numbers[index], w, r)
    return result


def controls():
    lengths = []
    for b in range(1, CUT+1):
        check = np.zeros(4096, dtype=np.uint8)
        for row, _, _ in tables(b):
            check ^= row[np.arange(len(check)) % len(row)]
            lengths.append(len(row))
        assert check.tobytes() == partitions(b, len(check))
    print("Number of component periods, total and maximum", len(lengths), sum(lengths), max(lengths))
    inputs = list(range(65, 1201, 24))
    values = edges(inputs)
    full = partial = primes = 0
    for n, block in zip(inputs, values, strict=True):
        poly = 1
        for j in range(1, n):
            if j != n-3:
                poly ^= poly << j
        count = (n-1)//4
        assert poly.bit_length()-1 == n*(2*count-1)+3
        direct = 0
        folded = 0
        for w in range(count):
            for r in (1, 2):
                bit = (poly >> (w*n+r)) & 1
                assert bit == (poly >> ((2*count-1-w)*n+3-r)) & 1
                if w <= CUT:
                    assert bit == block[w, r-1] == scalar(n, w, r)
                    partial += 1
                direct ^= bit
            folded ^= (poly >> (w*n+1)) & 1
            folded ^= (poly >> ((w+count)*n+1)) & 1
        assert direct == folded == int(len(fmpz(n).factor()) == 1)
        primes += direct
        full += 1
    print("Full decisions, prime powers, partial coefficients", full, primes, partial)


def prepare(u, offset, rows, primorial):
    group = eligible(u, offset, rows, primorial)
    numbers = [candidate(u, i) for i in group]
    block = edges(numbers)
    for index in (0, len(group)-1):
        for r in (1, 2):
            assert block[index, CUT, r-1] == scalar(numbers[index], CUT, r)
    signs = 2.*block[:, 3:].reshape(len(group), WIDTH)-1
    parity = np.bitwise_xor.reduce(block, axis=(1, 2))
    return group, signs, parity


def freeze(split, rows, extra, primorial, models, paths, rng):
    name, exponents, offset = split
    digest = sha256()
    batch = []
    seconds = np.zeros(3)
    for u in exponents:
        start = process_time()
        group, signs, parity = prepare(u, offset, rows, primorial)
        ready = process_time()
        orders = []
        for model in models:
            scores = score(model, signs, paths)
            assert np.isfinite(scores).all()
            orders.append(group[np.argsort(-scores, kind="stable")])
        ranked = process_time()
        random = rng.permutation(group)
        deep = random[deeper_mask(u, offset, extra)[random-offset]]
        assert len(deep) >= K
        seconds += (ready-start, ranked-ready, process_time()-ranked)
        for order in (group, parity, *orders, random, deep):
            digest.update(np.asarray([u, len(order), *order], dtype="<u4").tobytes())
        control = planted(signs)
        expected = control.mean()*K
        hits = control[np.searchsorted(group, orders[1][:K])].sum()
        batch.append(((u, group, orders[0], random, deep), parity, hits, expected))
    print(name, "inputs, scores, sieve extension CPU", seconds)
    print(name, "ranking digest", digest.hexdigest(), flush=True)
    return batch


def evaluate(name, batch, rng):
    counts = np.zeros((2, 2), dtype=int)
    for (u, group, *_), parity, _, _ in batch:
        actual = truth(u, group)
        counts += np.bincount(2*parity+actual, minlength=4).reshape(2, 2)
    print("Truncated parity by truth", counts.tolist())
    print("Planted hits, expected", sum(row[2] for row in batch), sum(row[3] for row in batch))
    report(name, [row[0] for row in batch], rng)


def main():
    ctx.threads = 1
    start = process_time()
    controls()
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(7)]
    paths = np.stack([streams[0].permutation(WIDTH).reshape(6, 4) for _ in range(4)])
    table = prime_table(2*LIMIT)
    sieve = [row for row in forms(2*LIMIT) if table[row[0]] == row[0]]
    rows = [row for row in sieve if row[0] <= LIMIT]
    extra = [row for row in sieve if row[0] > LIMIT]
    primorial = fmpz.primorial_ui(LIMIT)
    inputs, labels = [], []
    for u in TRAIN[0]:
        group, signs, _ = prepare(u, TRAIN[1], rows, primorial)
        inputs.append(signs)
        labels.append(truth(u, group))
    data = np.vstack(inputs)
    target = np.concatenate(labels)
    print("Training size, positives, positive counts by sign", len(data), int(target.sum()),
          (data > 0).sum(axis=0), flush=True)
    models = [fit(data, y, paths, stream)
              for y, stream in zip((target, planted(data)), streams[1:3], strict=True)]
    print("Total setup and training CPU", process_time()-start, flush=True)
    batches = [freeze(split, rows, extra, primorial, models, paths, streams[3+i])
               for i, split in enumerate(SPLITS)]
    for i, batch in enumerate(batches):
        evaluate(SPLITS[i][0], batch, streams[5+i])
    print("Internal CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
