"""A prospective test of binary diffusion for q=18p+1 after the sixth-power screen."""

from hashlib import sha256
from math import isqrt, sqrt
from time import process_time

from flint import fmpz
import numpy as np

from principal_mersenne_nine import START, STOP, prime_pairs

BLOCK = 100_000_000
FIRST_RANK = "618d6b868ced3534f392b14e7fffef2836e35abd00ebc67dd853a04762789be8"
FIRST_HITS = "b36fc39b11f74f5cdb0ed335796f37df264632b117b616df7eddb48cd06667fa"
SECOND_RANK = "875488c6718fcb42433bf87fe93d7b86fd8fd6ab3cb0ec699cb9f6366c8f2a42"
SECOND_HITS = "baf44e5fb55ebeb9caa8f635d18308c2cd804772227f54d728ce368c4dee92b2"
BITS = 16


def features(start, stop):
    """Use exponent bits and the canonical positive x,y with q=x^2+27y^2."""
    indices = prime_pairs(start, stop)
    lower, upper = 18*start+1, 18*stop+1
    ys = np.zeros((stop-start)//4+1, dtype=np.uint16)
    xs = np.sort(np.concatenate([np.arange(r, isqrt(upper)+1, 36, dtype=np.int64)
                                 for r in (10, 26)]))
    squares = xs**2
    assert isqrt(upper//27) < 65536
    for y in range(1, isqrt(upper//27)+1, 2):
        offset = 27*y*y
        left, right = np.searchsorted(squares, [lower-offset, upper-offset+1])
        ys[(squares[left:right]+offset-lower)//72] = y

    pairs = start+4*indices
    split = ys[indices] > 0
    p = pairs[split]
    y = ys[indices[split]].astype(np.int64)
    x_squared = 18*p+1-27*y*y
    x = np.fromiter(map(isqrt, x_squared), dtype=np.int64, count=len(p))
    assert np.array_equal(x*x, x_squared)
    p_bits = p//4 % 65536
    xy_bits = (x//2 % 256)*256 + (y//2 % 256)
    return pairs, split, (p_bits, xy_bits)


def answers(pairs, split):
    """Verify the form screen and use exact divisibility as the prediction target."""
    direct = np.fromiter((pow(fmpz(2), 3*p, 18*p+1) == 1 for p in map(int, pairs)),
                         dtype=np.bool_, count=len(pairs))
    assert np.array_equal(direct, split)
    hits = np.fromiter((pow(fmpz(2), p, 18*p+1) == 1 for p in map(int, pairs)),
                       dtype=np.bool_, count=len(pairs))
    assert not np.any(hits & ~split)
    return hits[split]


def diffuse(counts, bits):
    """Apply independent bit flips at rate 1/4, scaled by 4^bits."""
    out = counts.astype(np.int64)
    assert out.size == (1 << bits) and out.sum() * 3**bits < 2**62
    for bit in range(bits):
        block = out.reshape(-1, 2, 1 << bit)
        low, high = block[:, 0], block[:, 1]
        low[:], high[:] = 3*low+high, low+3*high
    return out


def controls():
    counts = np.arange(32)**2
    direct = [sum(n * 3**(5-(i ^ j).bit_count()) for j, n in enumerate(counts))
              for i in range(32)]
    assert np.array_equal(diffuse(counts, 5), direct)


def model(keys, hits):
    total = diffuse(np.bincount(keys, minlength=1 << BITS), BITS)
    positive = diffuse(np.bincount(keys[hits], minlength=1 << BITS), BITS)
    assert total.sum() == len(keys)*4**BITS
    assert positive.sum() == hits.sum()*4**BITS
    return positive/total


def evaluate(models, start, stop, expected_rank, expected_hits):
    blocks = [features(left+3, left+BLOCK) for left in range(start, stop, BLOCK)]
    test = np.concatenate([pairs for pairs, _, _ in blocks])
    allowed = np.concatenate([condition for _, condition, _ in blocks])
    unseen = [np.concatenate([keys[j] for _, _, keys in blocks]) for j in range(2)]
    del blocks
    p = test[allowed]
    started = process_time()
    estimates = [table[bits] for table, bits in zip(models, unseen, strict=True)]
    score = (estimates[0]+estimates[1])/2
    rank = np.argsort(score, kind="stable")
    digest = sha256(p[rank].astype("<u4").tobytes()).hexdigest()
    print("ranking CPU seconds", round(process_time()-started, 5))
    print("lowest predicted risk first", digest, flush=True)
    assert digest == expected_rank

    started = process_time()
    truth = answers(test, allowed)
    print("all direct powers and split controls CPU seconds", round(process_time()-started, 5))
    selected = rank[:len(rank)//10]
    matches = int(truth[selected].sum())
    count = len(selected)
    rate = truth.mean()
    variance = count*rate*(1-rate)*(len(p)-count)/(len(p)-1)
    print("test pairs, eligible, hits", len(test), len(p), int(truth.sum()))
    print("selected, hits, expected, standardized difference",
          count, matches, round(rate*count, 3), round((matches-rate*count)/sqrt(variance), 4))
    alternate = [pow(2, k, 18*k+1) == 1 for k in map(int, p[selected])]
    assert np.array_equal(alternate, truth[selected])
    baseline = (1-1/p)/3
    print("Brier baseline and diffusion", np.mean((truth-baseline)**2), np.mean((truth-score)**2))
    digest = sha256(p[truth].astype("<u4").tobytes()).hexdigest()
    print("all answers digest", digest)
    assert digest == expected_hits


def main():
    controls()
    train, split, keys = features(START, STOP)
    hits = answers(train, split)
    assert (len(train), len(hits), hits.sum()) == (481843, 160836, 53850)
    models = [model(a, hits) for a in keys]
    evaluate(models, 500_000_000, 600_000_000, FIRST_RANK, FIRST_HITS)
    evaluate(models, 600_000_000, 1_000_000_000, SECOND_RANK, SECOND_HITS)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
