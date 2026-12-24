"""Check the bare 13-row center and replay the two published discovery panels."""
from hashlib import sha256
from math import prod
from pathlib import Path
from time import process_time

from flint import fmpz
import gmpy2
import numpy as np
from sympy.ntheory.primetest import MERSENNE_PRIME_EXPONENTS

import gfn_discovery_history as history
from prime_thirteen_directions import STEP
from prime_thirteen_exponents import EXAMPLE, WIDTH, segment, summarize
from prime_thirteen_predict import block_interval, matched, upper_tail
from structure import primes_through, progression_primes

ROWS = [r for r in range(-6, 7) if r]
OFFSETS = [r * STEP for r in ROWS]
PRIMES = primes_through(719)


def center_rule():
    compatible = [c for c in range(1, 17) if all((c + z) % 17 for z in OFFSETS)]
    assert compatible == [4, 5, 12, 13]
    assert pow(2, 4, 17) == 16 and pow(2, 8, 17) == 1
    mersenne = [pow(2, p, 17) - 1 for p in (1, 3, 5, 7)]
    fermat = sorted({1 + pow(b, 16, 17) for b in range(17)})
    for values in (mersenne, fermat):
        for c in values:
            hits = [r for r in ROWS if (c + r * STEP) % 17 == 0]
            assert hits == [(2 * c + 8) % 17 - 8]
            print("Residue and blocked row", c, hits[0])
    assert (pow(2, EXAMPLE, 17) - 1 - STEP) % 17 == 0


def select(scores, indices, seed):
    """Rank one reported discovery per row and average over boundary ties."""
    quota = scores.shape[1] // 4
    ties = np.random.default_rng(seed).random(scores.shape)
    order = np.lexsort((ties, -scores.astype(np.int16)))
    selected = (order[:, :quota] == indices[:, None]).any(axis=1)
    rows = np.arange(len(scores))
    target = scores[rows, indices, None]
    above = (scores > target).sum(axis=1)
    equal = scores == target
    earlier = (equal & (ties < ties[rows, indices, None])).sum(axis=1)
    assert np.array_equal(selected, above + earlier < quota)
    shares = np.clip((quota - above) / equal.sum(axis=1), 0, 1)
    return selected, quota / scores.shape[1], shares


def exponent_panel(p):
    start = p // WIDTH * WIDTH
    low = start - 6 * STEP
    labels = segment(low, start + WIDTH + 6 * STEP)
    pool = np.arange(start + p % 4, start + WIDTH, 4)
    assert labels[pool - low].tolist() == [bool(fmpz(int(x)).is_prime()) for x in pool]
    choices = pool[labels[pool - low] != 0]
    index, = np.flatnonzero(choices == p)
    neighbors = choices[:, None] + OFFSETS
    marks = labels[neighbors - low]
    assert marks.ravel().tolist() == [bool(fmpz(int(x)).is_prime()) for x in neighbors.ravel()]
    scores = marks.sum(axis=1)
    chosen, fraction, shares = select(scores[None, :], np.array([index]), 202612231600 + p)
    if p == EXAMPLE:
        print("Example neighbors", neighbors[index, marks[index] != 0].tolist())
        print("Higher, tied, total", int(sum(scores > scores[index])),
              int(sum(scores == scores[index])), len(scores))
    sites = set(choices.tolist()) | set(neighbors.ravel().tolist())
    return (bool(chosen[0]), fraction, float(shares[0])), sites, len(choices)


def sensitivity(entries, sizes):
    hits, expected, _, _, tie_average = summarize(entries)
    by_label = np.array([1.0])
    by_tie = np.array([1.0])
    for _, probability, share in entries:
        by_label = np.convolve(by_label, [1 - probability, probability])
        by_tie = np.convolve(by_tie, [1 - share, share])
    counts = np.arange(len(by_tie))
    assert np.isclose(counts @ by_tie, tie_average)
    assert np.isclose(counts @ by_label, expected)
    cutoff = next(k for k in counts if by_label[k:].sum() < .025)
    print("Hit probabilities by tie order", [(int(k), round(float(by_tie[k]), 6))
                                               for k in counts if by_tie[k] > 0])
    print("Cutoff and tie probability of reaching it", cutoff, by_tie[cutoff:].sum())
    omitted = [summarize(entries[:i] + entries[i+1:]) for i in range(len(entries))]
    print("Drop-one lift and tail ranges", [(min(col), max(col)) for col in zip(*omitted)][2:4])

    rng = np.random.default_rng(202612231700)
    sizes = np.asarray(sizes)
    ranks = rng.integers(sizes, size=(19_999, len(sizes)))
    shuffled = (ranks < sizes // 4).sum(axis=1)
    print("Shuffled upper tail", (1 + np.count_nonzero(shuffled >= hits)) / 20_000)
    chosen, means, _ = np.array(entries).T
    indices = rng.integers(len(entries), size=ranks.shape)
    lifts = chosen[indices].sum(axis=1) / means[indices].sum(axis=1)
    print("Panel bootstrap interval", np.quantile(lifts, [.025, .975]).tolist())


def mersenne_panels():
    cases = sorted(p for p in MERSENNE_PRIME_EXPONENTS if p > 360_372)
    assert len(cases) == len({p // WIDTH for p in cases}) == 21
    entries = []
    sizes = []
    seen = set()
    for p in cases:
        entry, sites, size = exponent_panel(p)
        assert sites.isdisjoint(seen)
        seen.update(sites)
        entries.append(entry)
        sizes.append(size)
    print("Mersenne hits, expected, lift, tail, tie average", *summarize(entries))
    print("Distinct queried sites", len(seen))
    sensitivity(entries, sizes)
    exponent_panel(EXAMPLE)


def fermat_masks(bases, n):
    """Sieve the twelve positions with a bit mask for each possible base residue."""
    masks = np.full(bases.shape, (1 << len(ROWS)) - 1, dtype=np.uint16)
    for q in PRIMES:
        residues = np.arange(q)
        for _ in range(n):
            residues = residues * residues % q
        allowed = np.zeros(q, dtype=np.uint16)
        for i, z in enumerate(OFFSETS):
            allowed |= ((residues + 1 + z) % q != 0).astype(np.uint16) << i
        masks &= allowed[bases % q]
    return masks


def fermat_scores(bases, n):
    scores = np.bitwise_count(fermat_masks(bases, n))
    assert scores.max() < len(ROWS)
    return scores


def check_fermat(bases, n, scores):
    # One modular power and twelve gcds, with a separately generated prime list.
    wheel = gmpy2.mpz(prod(q for q in range(2, 720) if gmpy2.is_prime(q)))
    for b, score in zip(bases.ravel().tolist(), scores.ravel().tolist(), strict=True):
        center = gmpy2.powmod(b, 1 << n, wheel) + 1
        count = sum(gmpy2.gcd(center + z, wheel) == 1 for z in OFFSETS)
        assert count == score


def fermat_panel(n, low, high):
    shallow = progression_primes(2 << n, (1 << 24) - 1)
    bases = matched(n, low, high, shallow)
    start = process_time()
    scores = fermat_scores(bases, n)
    chosen, fraction, shares = select(scores, np.zeros(len(bases), dtype=int), 202612231400 + n)
    print("Score and rank CPU seconds", process_time() - start)
    check_fermat(bases, n, scores)
    hits = int(chosen.sum())
    print("Level, hits, total, mean, lift, tail, tie average", n, hits, len(bases),
          fraction * len(bases), chosen.mean() / fraction, upper_tail(len(bases), hits),
          shares.sum())
    print("Blocks and interval", block_interval(bases[:, 0], chosen, n))


if __name__ == "__main__":
    assert __debug__
    assert sha256(Path(history.__file__).with_suffix(".tsv").read_bytes()).hexdigest() == history.SNAPSHOT
    center_rule()
    mersenne_panels()
    for level, bounds in history.WINDOWS.items():
        fermat_panel(level, *bounds)
