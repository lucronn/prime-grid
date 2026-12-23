"""Two masked diffusion channels on shifts of the degree-sixteen polynomial."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import gcd, prod
from time import process_time

from flint import fmpz_poly

from proth_cm58combine import compress
from proth_cm58octic import local, prepare as small_block
from proth_diffusion_fareyboxsign import jac, parameters
from proth_diffusion_fareyboxwalk import (
    FIRST, LIMIT, SIZE, U, candidate, ctx, deeper_mask, diffuse, eligible, fmpz,
    forms, K, np, prime_table, report, signs, truth, words,
)
from proth_diffusion_fareygenus import odd_part

TRAIN = range(43, 59), 4_969_033
SPLITS = (("Test", range(94, 110), 11_711_831),
          ("Replication", range(165, 181), 45_001_913))
BITS = 16
H = compress(2)[2]
W = fmpz_poly([0, 1])


def probes():
    """H(c + w) = a + b*w and w = 58*S modulo the candidate."""
    result = []
    for c in range(1, BITS+1):
        val = H(c+W) % (W**2+58)
        a, b = int(val[0]), 58*int(val[1])
        content = gcd(a, b)
        result.append((a//content, b//content, odd_part(content)))
    return result


PROBES = probes()


def shifted(u, indices):
    """Return the plus and minus channels, checking raw symbols on reduced labels."""
    data = np.empty((len(indices), 2, BITS), dtype=np.int8)
    for j, (a, b, content) in enumerate(PROBES):
        lookup = np.array([jac(1+58*t*t, content) for t in range(content)], dtype=np.int8)
        scalar = lookup[(FIRST+6*indices)*pow(2, u, content) % content]
        for k, sign in enumerate((1, -1)):
            direction, c, m = parameters(a, sign*b, u, FIRST)
            data[:, k, j] = direction*scalar*[jac(c+int(i), m) for i in indices]
    valid = (data != 0).all(axis=(1, 2))
    if u != U:
        sample = np.union1d(np.arange(0, len(indices), 113), np.flatnonzero(~valid))
        for pos in sample:
            n = candidate(u, indices[pos])
            w = 58*((FIRST+6*int(indices[pos])) << u)
            direct = [[jac(H(c+sign*w), n) for c in range(1, BITS+1)] for sign in (1, -1)]
            assert data[pos].tolist() == direct
            if not valid[pos]:
                assert any(1 < gcd(n, int(H(c+sign*w))) < n
                           for c in range(1, BITS+1) for sign in (1, -1))
    return valid, (data < 0) @ (1 << np.arange(BITS))


def prepare(u, offset, rows, primorial):
    group = eligible(u, offset, rows, primorial)
    old = signs(u, group)
    keep, x = shifted(u, group)
    keep &= (old != 0).all(axis=1)
    return group[keep], words(old[keep]), x[keep], int((~keep).sum())


def plant(x):
    return (x[:, 0] & 1) == (x[:, 0] >> (BITS-1))


def fit(rows, primorial, rng):
    counts = np.zeros((2, 4, 1 << BITS), dtype=np.int64)
    removed = 0
    for u in TRAIN[0]:
        group, _, x, zeros = prepare(u, TRAIN[1], rows, primorial)
        removed += zeros
        y = truth(u, group)
        for j, values in enumerate([x, x[y], x[rng.permutation(y)], x[plant(x)]]):
            for side in range(2):
                counts[side, j] += np.bincount(values[:, side], minlength=1 << BITS)
    mass = diffuse(counts, BITS)
    assert np.array_equal(mass.sum(axis=2), counts.sum(axis=2)*4**BITS)
    for center in (0, 317, 57381, 65535):
        weights = np.array([3**(BITS-(center ^ i).bit_count()) for i in range(1 << BITS)])
        assert np.array_equal(counts @ weights, mass[:, :, center])
    print("Training counts and zeros", counts[0].sum(axis=1), removed)
    return mass


def scores(x, mass):
    table = mass[0, :, x[:, 0]]+mass[1, :, x[:, 1]]
    return [Fraction(int(positive), int(total)) for total, positive in table[:, :2]]


def freeze(split, rows, extra, primorial, model, rng):
    name, exponents, offset = split
    batch = []
    digest = sha256()
    seconds = np.zeros(4)
    removed = 0
    for u in exponents:
        start = process_time()
        group, old, x, zeros = prepare(u, offset, rows, primorial)
        removed += zeros
        ready = process_time()
        primary = scores(x, model)
        order = group[sorted(range(len(group)), key=primary.__getitem__, reverse=True)]
        ranked = process_time()
        controls = []
        for column in (2, 3):
            values = scores(x, model[:, [0, column], :])
            controls.append(group[sorted(range(len(group)), key=values.__getitem__, reverse=True)])
        checked = process_time()
        random = rng.permutation(group)
        deep = random[deeper_mask(u, offset, extra)[random-offset]]
        seconds += np.diff([start, ready, ranked, checked, process_time()])
        for indices in (group, order, *controls, random, deep):
            digest.update(np.asarray([u, len(indices), *indices], dtype="<u4").tobytes())
        batch.append((u, group, old, x, primary, order, *controls, random, deep))
    print(name, "zeros and CPU for setup, score, controls, deeper", removed, seconds)
    print(name, "ranking SHA-256", digest.hexdigest(), flush=True)
    return batch


def pairs(old, primary, flags):
    """Wins, ties and losses among unlike within-group pairs."""
    positive = defaultdict(list)
    results = np.zeros(3, dtype=int)
    for code, score, flag in zip(old, primary, flags, strict=True):
        if flag:
            positive[code].append(score)
    for code, score, flag in zip(old, primary, flags, strict=True):
        if not flag:
            for other in positive[code]:
                results[0 if other > score else 1 if other == score else 2] += 1
    return results


def evaluate(name, batch, rng):
    groups = []
    stats = []
    totals = np.zeros(3, dtype=int)
    for u, group, old, x, primary, order, shuffled, planted, random, deep in batch:
        groups.append((u, group, order, random, deep))
        y = truth(u, group)
        totals += pairs(old, primary, y)
        checks = y[np.searchsorted(group, shuffled[:K])]
        for i, flag in zip(shuffled[:K], checks, strict=True):
            assert bool(fmpz(candidate(u, i)).is_prime()) == flag
        target = plant(x)
        stats.append([checks.sum(), target[np.searchsorted(group, planted[:K])].sum(),
                      K*target.mean()])
    print(name, "shuffled hits, plant hits, plant expectation", np.sum(stats, axis=0))
    print(name, "like-code unlike-label wins, ties, losses", totals)
    report(name, groups, rng)


def diagnostic(model):
    for u, offset in [(18, 0), (23, 72_233)]:
        group, old, _ = small_block(u, offset)
        valid, x = shifted(u, group)
        composites = valid & ~truth(u, group)
        codes = old[composites]
        multiple = np.bincount(codes)[codes] > 1
        flags = []
        for i in group[composites][multiple]:
            n = candidate(u, i)
            factors = fmpz(n).factor()
            assert n == prod(p**e for p, e in factors) and all(p.is_prime() for p, _ in factors)
            flags.append(all(local(int(p)) for p, _ in factors))
        primary = scores(x[composites][multiple], model)
        print("Small u, zeros, compared composites, CM passes and CM wins/ties/losses",
              u, int((~valid).sum()), len(flags), sum(flags), pairs(codes[multiple], primary, flags))


def main():
    ctx.threads = 1
    start = process_time()
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(2026121741).spawn(5)]
    table = prime_table(2*LIMIT)
    sieve = [r for r in forms(2*LIMIT) if table[r[0]] == r[0]]
    rows = [r for r in sieve if r[0] <= LIMIT]
    extra = [r for r in sieve if r[0] > LIMIT]
    primorial = fmpz.primorial_ui(LIMIT)
    model = fit(rows, primorial, streams[0])
    print("Training and setup CPU", process_time()-start)
    batches = [freeze(split, rows, extra, primorial, model, streams[j+1])
               for j, split in enumerate(SPLITS)]
    for j, batch in enumerate(batches):
        evaluate(SPLITS[j][0], batch, streams[j+3])
    begin = process_time()
    diagnostic(model)
    measured = process_time()
    valid, raw = shifted(U, np.arange(SIZE))
    ready = process_time()
    sorted(scores(raw[valid], model), reverse=True)
    print("Diagnostic CPU and prize nonzero, setup, rank CPU", measured-begin,
          int(valid.sum()), ready-measured, process_time()-ready)
    print("Internal CPU", process_time()-start)


if __name__ == "__main__":
    main()
