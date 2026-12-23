"""Adaptive divisibility reports on a common hidden word. Run offline."""
from collections import Counter
from itertools import product
from math import comb, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_flat_transfer import mertens
from grid_strip_holdout import small_primes

GUESSES = 2**18
BANDS = (*range(22, 84, 4), 84)
CASES = (("Proth", 166_096_403, 35_500_000, 118_635),
         ("certified step", 221_243_945, 63_000_000, 210_535))


def bounds():
    two = arb(2)
    ln2 = two.log()
    e = arb(1).exp()
    root_ratio = arb(16)/15
    assert GUESSES*16 == 2**BANDS[0]
    assert len(BANDS) == 17
    cost = 0
    total = weighted = arb(0)
    for low, high in zip(BANDS, BANDS[1:]):
        ratio = mertens(high*ln2, 1)/mertens(low*ln2, -1)
        mu = GUESSES*ratio.log()
        order = 2*int((arb("1.85")*mu).ceil().unique_fmpz())
        tail = order*(e*mu/order).log() + root_ratio*mu
        assert tail < -680*ln2
        extra = int(((e*GUESSES/order).log()/ln2).ceil().unique_fmpz())
        assert e*GUESSES/order < two**extra
        assert 0 < order < GUESSES*2**high
        cost += order*(high+extra)
        total += mu
        weighted += high*mu
    assert cost == 67_664_096
    assert total*root_ratio < 544_000*ln2
    assert weighted < arb("65.1")*GUESSES
    t = (arb(70)/arb("65.1")).log()/84
    chernoff = GUESSES*(arb("65.1")*((84*t).exp()-1)/84-70*t)/ln2
    assert chernoff < -810
    period = 2**23+70*GUESSES
    assert period == 26_738_688
    assert 17*(1+two**-680)**16 < 18
    assert 16*two**-680*(1+two**-680)**16 < two**-675
    assert (1-two**-84)**(-(332_192_811//84)) < 1+two**-60
    print("Bands, log2 class bound, log2 survival lower bound, log2 overflow upper bound",
          len(BANDS)-1, cost, -root_ratio*total/ln2, chernoff)

    for name, bits, level, least in CASES:
        error = period+cost+2*level-bits
        assert error < -690_000
        inverse_g = mertens(84*ln2, 1)*(1+two**-60)/(level*ln2)
        rate = inverse_g*(1+two**-500)
        leakage = two**-460
        assert (least-1)*rate+leakage < arb("0.5") < least*rate
        print(name, "endpoint log2, cap, percent in 14, necessary tests",
              error, rate, 100*(14*rate+leakage), least)


def adaptive_check():
    # Interleave guesses at different primes. An earlier answer changes later residues.
    primes = (3, 5, 7, 11, 13)
    period = 2*prod(primes)
    size = 2**17
    residues = np.arange(period, dtype=np.int64)
    state = residues % 2
    ranks = np.zeros((period, len(primes)), dtype=np.int8)
    initial = []
    for turn in (1, 2):
        for i, p in enumerate(primes):
            guess = (3*state+i+turn) % p
            if turn == 1:
                initial.append(guess)
            else:
                guess = (guess+(guess == initial[i])) % p
            hit = (residues % p == guess)
            ranks[hit, i] = turn
            state = (7*state+hit+turn) % 101
    # Once a hit occurs, later replies at that prime are forced. Compare each
    # leaf with independent rank choices and the product of excluded fractions.
    keys = np.column_stack((residues % 2, ranks))
    labels = [tuple(row) for row in keys.tolist()]
    counts = Counter(labels)
    actual = Counter(labels*(size//period) + labels[:size % period])
    assert len(counts) == 2*3**len(primes)
    for leaf, n in counts.items():
        missing = [p for p, hit in zip(primes, leaf[1:]) if not hit]
        assert n == prod(p-2 for p in missing)
        # Inclusion-exclusion over the two forbidden classes per missing prime.
        assert abs(actual[leaf]*period-size*n) <= period*3**len(missing)
    for violations in product(range(5), repeat=2):
        upper = [1-v+comb(v, 2) for v in violations]
        lower = prod(upper)-sum(comb(v, 2)*upper[1-i] for i, v in enumerate(violations))
        assert lower <= int(not any(violations)) <= prod(upper)
    print("Adaptive period, dyadic inputs, leaves, two-band checks",
          period, size, len(counts), 25)


def shifted_proth(first, count):
    # A disjoint 64-position target strip per seed. Neighbor strips may overlap.
    anchor = 30_030
    length = count+2*anchor
    step = 6 << 26
    base = 1+((2**23+5) << 26)+first*step
    assert (base+(length-1)*step-1) >> 26 < 2**26
    assert base % 24 == 17 and step % 24 == 0
    keep = np.ones(length, dtype=bool)
    for p in small_primes(719):
        if step % p:
            start = -base*pow(step, -1, p) % p
            keep[start::p] = False
        else:
            assert base % p
    score = np.zeros(count, dtype=np.int8)
    for gap in (-30_030, -2310, 2310, 30_030):
        start = anchor+gap
        score += keep[start:start+count]
    valid = keep[anchor:anchor+count]
    prime = np.zeros(count, dtype=bool)
    for j in np.flatnonzero(valid):
        n = base+step*(anchor+int(j))
        prime[j] = pow(3, (n-1)//2, n) == n-1
        assert prime[j] == bool(fmpz(n).is_prime())
    # Average over all ties, including blocks with just one eligible candidate.
    score[~valid] = -1
    sizes = valid.reshape(-1, 64).sum(axis=1)
    present = sizes > 0
    truth = prime.reshape(-1, 64)[present]
    scores = score.reshape(-1, 64)[present]
    best = scores == scores.max(axis=1, keepdims=True)
    ties = best.sum(axis=1)
    eligible = sizes[present]
    ranked = ((truth & best).sum(axis=1)/ties).mean()
    rate = truth.sum(axis=1)/eligible
    uniform = rate.mean()
    # Permute prime labels uniformly among survivors in each fixed strip.
    variance = rate*(1-rate)*(eligible-ties)/(ties*np.maximum(eligible-1, 1))
    sd = np.sqrt(variance.sum())
    print("First index, Proth labels, surviving labels, primes, nonempty strips, ranked, uniform",
          first, count, valid.sum(), prime.sum(), present.sum(), ranked, uniform)
    print("Difference in expected hits for one pick per strip, permutation SD",
          (ranked-uniform)*present.sum(), sd)
    for value in range(5):
        group = score == value
        print("Neighbor count, eligible, prime", value, group.sum(), prime[group].sum())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to run the checks")
    ctx.prec = 200
    ctx.threads = 1
    start = process_time()
    bounds()
    adaptive_check()
    assert 2**20+2*30_030 < 2**21
    shifted_proth(0, 2**20)
    shifted_proth(2**21, 2**22)
    print("CPU seconds", process_time()-start)
