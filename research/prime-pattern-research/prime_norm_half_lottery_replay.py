"""Independent block-lottery replay, 2026-12-19.

Protocol before execution. Shuffle 256 equal consecutive blocks of a 2^24
row. Test arms of 64,32,16,8,4,2,1 whole blocks in order. On the first odd
reply descend in permutation order, then physical order. Record both logical
replies and distinct physical prefix endpoints, including the all-even stop.
Separately check the variant that uses the next block without a parity test
on the all-even branch. It gets credit only when that block is odd.

* Compare independent-draw parity-state transitions and the Walsh average
  with the exact permutation law from both an even-subset generating product
  and a telescoped coefficient. Check all occupancies 0..256. Test quadratics
  through 3 and 4, same-block pair correction and an uncharged collision.
* For eight blocks exhaust every subset and every order of the first three
  blocks, equivalent to all 8! permutations on the stopping route. Include
  arbitrary within-block occupancy and mixed physical masks on additional
  permutations. Force every physical arm, the all-zero route, the terminal
  endpoints and a worst-case prefix cache. Compare each successful index
  with a direct descent and every prefix count with its deterministic bound.
* On one progression N=127+480(a+iD) compare direct signed norms, positive
  counts and FLINT primality. Include composite marks and prime hits in the
  same block. Verify the revealed actual candidate and count any change of
  choice between the ordinary and prime-only masks. No empirical prime rates
  are fitted. Reject each exact claim on a single discrepancy.

Follow-up after checking the initial seven-arm comparison: count the optional
final singleton as an eighth arm with credit only on odd occupancy. Predict
that the generating polynomial for missed subsets loses one factor 1+x and
the independent miss average becomes the trapezoidal average. Compare all
257 exact rates and repeat the supporting-quadratic and collision charges.
"""

from bisect import bisect_left
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb
from random import Random

from flint import fmpz

from prime_norm_half_jump import first, positive, second


def sizes(blocks):
    return [2**j for j in reversed(range(blocks.bit_length()-2))]


def misses(blocks, fallback=False):
    """Number of unseen odd-block supports of each size."""
    widths = sizes(blocks)
    if fallback:
        widths.append(1)
    unused = blocks-sum(widths)
    coeffs = [comb(unused, j) for j in range(unused+1)]
    for width in widths:
        out = [0]*(len(coeffs)+width)
        for j in range(0, width+1, 2):
            multiply = comb(width, j)
            for i, value in enumerate(coeffs):
                out[i+j] += multiply*value
        coeffs = out
    return coeffs


def laws(fallback=False):
    blocks = 256
    width = blocks//2
    arms = sizes(blocks)
    if fallback:
        arms.append(1)
    unmatched = misses(blocks, fallback)
    states = [1]+[0]*(2**len(arms)-1)
    powers = [1]*width
    iid, exact = [], []
    for t in range(blocks+1):
        assert sum(states) == blocks**t
        walsh = 2*sum(powers)
        if fallback:
            walsh += int(t == 0)-powers[-1]
        assert states[0]*(2*width) == (2**t)*walsh
        iid.append(1-F(states[0], blocks**t))
        j = (t+1)//2
        correction = 0 if fallback and t % 2 == 0 else (-1)**j*comb(width, j)
        assert blocks*unmatched[t] == comb(blocks+1-fallback, t+1)-correction
        exact.append(1-F(unmatched[t], comb(blocks, t)))
        assert exact[-1] >= iid[-1]
        states = [(width+1-fallback)*states[x]+sum(size*states[x ^ (1 << i)]
                  for i, size in enumerate(arms)) for x in range(len(states))]
        powers = [(i+1)*value for i, value in enumerate(powers)]
    gap, at = max((b-a, t) for t, (a, b) in enumerate(zip(iid, exact)))
    print("arms, laws, strict, peak gap, location", len(arms), len(iid), sum(b > a for a, b in zip(iid, exact)),
          float(gap), at)
    for label, probs in (("iid", iid), ("permutation", exact)):
        b = probs[3]/3-probs[4]/4
        a = probs[3]/3+2*b
        assert a > b > 0
        assert all(a*t-b*t*(t-1) <= p for t, p in enumerate(probs))
        n, length = 2**24, 2**21
        mean = F(".2811038975")*n/length
        pair = F(".0790194197")/length**2
        gross = a*mean-b*pair*n*(n-1)
        debit = (a-b)*pair*n*(n//blocks-1)
        losses = F(".002002")+n*F(".0000000084")/length+F(1, 2**60)
        print(label, "a,b,gross,collision,net", a, b, float(gross), float(debit),
              float(gross-debit-losses))


def choose(hits, order, block_size, fallback=False):
    """Adaptive parity replies from cached physical prefixes, using sorted hits."""
    cache = {0: 0}
    replies = 0

    def prefix(end):
        if end not in cache:
            cache[end] = bisect_left(hits, end) % 2
        return cache[end]

    def query(blocks):
        nonlocal replies
        replies += 1
        answer = 0
        for b in blocks:
            answer ^= prefix(b*block_size) ^ prefix((b+1)*block_size)
        return answer

    cursor = 0
    for size in sizes(len(order)):
        arm = order[cursor:cursor+size]
        cursor += size
        if query(arm):
            while len(arm) > 1:
                half = len(arm)//2
                arm = arm[:half] if query(arm[:half]) else arm[half:]
            block = arm[0]
            break
    else:
        if not fallback:
            return None, replies, len(cache)-1
        block = order[cursor]
    left = block*block_size
    right = left+block_size
    while right-left > 1:
        mid = (left+right)//2
        replies += 1
        if prefix(left) ^ prefix(mid):
            right = mid
        else:
            left = mid
    return left, replies, len(cache)-1


def direct(hits, order, block_size, fallback):
    """Reference tree counting on a sorted list of permuted physical positions."""
    inverse = {b: j for j, b in enumerate(order)}
    positions = [inverse[i//block_size]*block_size+i % block_size for i in hits]
    lo = 0
    for size in sizes(len(order)):
        hi = lo+size*block_size
        if sum(lo <= i < hi for i in positions) % 2:
            break
        lo = hi
    else:
        if not fallback:
            return None, False
        hi = lo+block_size
    guaranteed = sum(lo <= i < hi for i in positions) % 2 == 1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if sum(lo <= i < mid for i in positions) % 2:
            hi = mid
        else:
            lo = mid
    return order[lo//block_size]*block_size+lo % block_size, guaranteed


def compare(hits, order, block_size, stats, fallback=False):
    pick, cost, stored = choose(hits, order, block_size, fallback)
    ref, guaranteed = direct(hits, order, block_size, fallback)
    assert pick == ref and (not guaranteed or pick in hits)
    m = len(order)
    assert cost == (m.bit_length()-2 if pick is None else (m*block_size).bit_length()-2)
    assert stored <= m-2+(block_size.bit_length()-1)+fallback
    stats["paths"] += 1
    stats["all even stop"] += pick is None
    stats["fallback miss"] += pick is not None and pick not in hits
    stats["max cached"] = max(stored, stats["max cached"])
    return pick


def small():
    stats = Counter()
    answer = misses(8)
    masks = [tuple(i for i in range(8) if word >> i & 1) for word in range(256)]
    for first_three in permutations(range(8), 3):
        order = first_three+tuple(i for i in range(8) if i not in first_three)
        hist = [0]*9
        for hits in masks:
            pick, depth, stored = choose(hits, order, 1)
            expected = (first_three[0] in hits) ^ (first_three[1] in hits)
            if expected:
                assert pick == next(i for i in first_three[:2] if i in hits)
            else:
                assert pick == (first_three[2] if first_three[2] in hits else None)
            assert depth == 2 and stored <= 6
            hist[len(hits)] += pick is None
            stats["subset orders"] += 1
        assert hist == answer
    for order, hits, fallback in product(((0, 1, 2, 3), (3, 0, 2, 1)), masks, (False, True)):
        compare(hits, order, 2, stats, fallback)
        within = Counter(i//2 for i in hits)
        odd = sum(value % 2 for value in within.values())
        pairs = sum(value*(value-1) for value in within.values())
        assert len(hits)-odd <= pairs
        stats["occupancy lost"] += len(hits) != odd
    assert stats["occupancy lost"] and stats["fallback miss"]
    print("small", dict(stats))


def physical():
    count, size = 256, 2**16
    rng = Random(32767)
    stats = Counter()
    identity = tuple(range(count))
    alternating = identity[1::2]+identity[::2]
    for order in (identity, identity[::-1], alternating, tuple(rng.sample(identity, count))):
        for i in (0, 1, 63, 64, 95, 96, 112, 120, 124, 126, 127, 128, 255):
            for end in (0, size-1):
                hits = (order[i]*size+end,)
                for extra in (False, True):
                    pick = compare(hits, order, size, stats, extra)
                    if i < 127 or (extra and i == 127):
                        assert pick == hits[0]
        for length in (0, 1, 2, 3, 5, 17, 63, 127, 300):
            hits = sorted(rng.sample(range(count*size), length))
            for extra in (False, True):
                compare(hits, order, size, stats, extra)
    assert choose((alternating[126]*size,), alternating, size)[1:] == (23, 270)
    assert choose((), alternating, size)[1:] == (7, 254)
    assert choose((), alternating, size, True)[1:] == (23, 271)
    assert choose((0, 1), identity, size)[0] is None
    print("physical", dict(stats))


def labels():
    stats = Counter()
    maximum = 127+480*(7+15*15)
    k = (maximum.bit_length()+1)//2
    signed = Counter(first(r)+second(s) for r in range(-2**(k-3), 2**(k-3))
                     for s in range(-2**(k-4), 2**(k-4)))
    independent = positive(maximum)
    rng = Random(23)
    orders = [tuple(range(8)), tuple(reversed(range(8)))]
    orders.extend(tuple(rng.sample(range(8), 8)) for _ in range(12))
    for anchor, slope in product(range(8), (1, 3, 5, 11, 15)):
        marks, primes = [], []
        row = [127+480*(anchor+i*slope) for i in range(16)]
        for i, value in enumerate(row):
            count = signed[(value-31)//32]
            assert count == independent[value]
            if count % 2:
                marks.append(i)
            if fmpz(value).is_prime():
                assert count % 2
                primes.append(i)
            stats["labels"] += 1
        stats["composite marks"] += len(marks)-len(primes)
        stats["prime block pairs"] += sum(i//2 == j//2 for i, j in combinations(primes, 2))
        for order, fallback in product(orders, (False, True)):
            pick = compare(marks, order, 2, stats, fallback)
            clean = compare(primes, order, 2, stats, fallback)
            stats["choice changed"] += pick != clean
            if pick is not None:
                verified = bool(fmpz(row[pick]).is_prime())
                assert verified == (pick in primes)
                stats["verified"] += verified
                stats["composite mark chosen"] += not verified and pick in marks
    assert stats["composite mark chosen"] and stats["choice changed"] and stats["prime block pairs"]
    print("labels", dict(stats))


if __name__ == "__main__":
    laws()
    laws(True)
    small()
    physical()
    labels()
