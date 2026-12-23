"""Train on literal powers of three and test once on disjoint Proth rows."""
from collections import defaultdict
from math import comb, isqrt, sqrt
from time import process_time

import gmpy2 as g
import numpy as np

from grid_affine_word_orientation import orientation


D, SHIFT = 16, 8
BLOCK = 8
SIEVE = g.primorial(1 << 12)
LABELS = ("12 bits", "Halfway", "Odd part", "Eight later", "Joint", "Terminal control")


def rows(h):
    stop = 1 << h
    squarefree = bytearray([1])*stop
    for j in range(5, isqrt(stop)+1, 2):
        square = j*j
        squarefree[square::square] = bytes((stop-1)//square)
    for u in range(stop//2+1, stop, 2):
        if squarefree[u] and u % 3:
            yield u


def matched_groups(h):
    pools = defaultdict(list)
    screened = eligible = 0
    for u in rows(h):
        screened += 1
        b = u << h
        n = (b**D << SHIFT)+1
        if g.gcd(n, SIEVE) == 1:
            pools[n.bit_length(), b % 3].append(u)
            eligible += 1
    result = []
    for pool in pools.values():
        result.extend(pool[:len(pool)//BLOCK*BLOCK])
    print("h, screened, eligible, matched", h, screened, eligible, len(result))
    return result


def trajectory(u, h, crosscheck):
    b = u << h
    odd = u**D
    n = (odd << (D*h+SHIFT))+1
    prefix = odd >> (odd.bit_length()-12)
    halfway = odd >> (odd.bit_length()//2)
    early = g.powmod(3, prefix, n)
    middle = g.powmod(3, halfway, n)
    x = g.powmod(3, odd, n)
    later = g.powmod(x, 256, n)
    terminal = g.powmod(later, 1 << (D*h+SHIFT-5-8), n)
    # The exact base-three Euler criterion decides these Proth labels.
    prime = g.powmod(terminal, 16, n) == n-1
    r = 2*b*b
    root = b*(r**2-r**6)
    assert prime == (terminal == g.powmod(root, orientation(8, b % 3), n))
    if crosscheck:
        assert prime == (pow(3, (n-1)//2, n) == n-1)
        assert prime == bool(g.is_prime(n))
    return prime, (early, middle, x, later, terminal)


def data(h):
    values = matched_groups(h)
    labels = np.empty(len(values), dtype=np.int8)
    digits = np.empty((len(values), 5, D), dtype=np.uint8)
    for row, u in enumerate(values):
        b = u << h
        check = row % 257 == 0
        prime, states = trajectory(u, h, check)
        labels[row] = prime
        widths = (2*b, b)*(D//2)
        for t, state in enumerate(states):
            v = int(state)-1
            for i, width in enumerate(widths):
                v, digit = divmod(v, width)
                digits[row, t, i] = (4*digit)//width
            assert v == 0
            if check:
                for i in range(D):
                    place = b**i << ((i+1)//2)
                    code = 4*((int(state)-1)//place % widths[i])//widths[i]
                    assert digits[row, t, i] == code
    print("Primes, blocks with primes", labels.sum(),
          np.count_nonzero(labels.reshape(-1, BLOCK).sum(axis=1)))
    return labels, digits


def features(digits, stage):
    # Pair colors on adjacent places, opposite places and across time.
    def spatial(x):
        return [4*x[:, :-1]+x[:, 1:], 4*x[:, :D//2]+x[:, D//2:]]

    if stage == 4:
        columns = [col for t in range(4) for col in spatial(digits[:, t])]
        columns.extend(4*digits[:, t]+digits[:, t+1] for t in range(3))
    else:
        columns = spatial(digits[:, min(stage, 4)])
    return np.concatenate(columns, axis=1).T.copy()


def scores(train, test, residual):
    # Shrink each color pair toward the within-block baseline.
    score = np.zeros(test.shape[1])
    for feature, unseen in zip(train, test, strict=True):
        value = np.bincount(feature, weights=residual, minlength=16)
        count = np.bincount(feature, minlength=16)
        score += (value/(count+16))[unseen]
    return score


def choose(train, test, residual):
    return scores(train, test, residual).reshape(-1, BLOCK).argmax(axis=1)


def null_distribution(block_rates):
    # Under uniform independent choices each block is a Bernoulli draw.
    pmf = np.ones(1)
    for rate in block_rates[block_rates > 0]:
        pmf = np.convolve(pmf, (1-rate, rate))
    assert abs(pmf.sum()-1) < 1e-10
    return pmf


def evaluate(train, residual, h, stages):
    truth, test = data(h)
    truth = truth.reshape(-1, BLOCK)
    rates = truth.mean(axis=1)
    reference = null_distribution(rates)
    expected = rates.sum()
    sd = sqrt((rates*(1-rates)).sum())
    print("Picks, expected, SD", len(rates), expected, sd)
    for stage in stages:
        selected = choose(features(train, stage), features(test, stage), residual)
        hits = truth[np.arange(len(truth)), selected].sum()
        tail = reference[hits:].sum()
        if stage == 5:
            assert hits == np.count_nonzero(rates)
        print(LABELS[stage], "hits, lift, z, one-sided tail",
              hits, round(hits/expected, 5), round((hits-expected)/sd, 3),
              f"{tail:.6g}" if tail else "below floating-point range")


def top_picks(train, residual):
    """Rank a new range globally with the previously selected odd-part fit."""
    truth, test = data(20)
    score = scores(features(train, 2), features(test, 2), residual)
    order = np.argsort(-score, kind="stable")
    budget = 55
    hits = int(truth[order[:budget]].sum())
    total, primes = len(truth), int(truth.sum())
    expected = budget*primes/total
    tail = sum(comb(primes, k)*comb(total-primes, budget-k)
               for k in range(hits, budget+1))/comb(total, budget)
    print("Global picks, hits, expected, upper tail", budget, hits, expected, tail)
    print("First prime rank, score gap at cutoff",
          int(np.flatnonzero(truth[order])[0])+1, score[order[budget-1]]-score[order[budget]])


def run():
    start = process_time()
    labels, train = data(17)
    residual = labels.reshape(-1, BLOCK).astype(float)
    residual -= residual.mean(axis=1, keepdims=True)
    evaluate(train, residual.ravel(), 18, range(len(LABELS)))
    # Only the exploratory winner advances, keeping the original fit.
    evaluate(train, residual.ravel(), 19, [2])
    top_picks(train, residual.ravel())
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the independent controls")
    run()
