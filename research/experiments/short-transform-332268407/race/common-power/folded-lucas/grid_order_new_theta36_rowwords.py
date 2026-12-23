"""First nontrivial Euler remainders and a fixed predictor for screened affine labels."""
from collections import defaultdict
from hashlib import sha256
from math import gcd, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import powmod

from grid_order_new_theta36_rowjoint import (
    DOMAIN, FULL_GUESSES, MARGIN, MAX_GUESSES, NOMINATIONS, RAW, RESERVE, ROWS,
    START_BITS, TWO, WIDTH, bounds, charge, check_constants, exceptional_draws,
    margins, price, rectangle_cost, verify_theta, wheel,
)
from grid_order_new_theta36_rowjump import N, TEST_BITS, YEAR_BITS
from grid_order_new_theta36_rowlearn import CAP, bootstrap, evaluate, fit
from grid_order_new_theta36_screenyield import linked
from grid_strip_holdout import small_primes


STRIPES = 64
EXTRA = 105_000_000
WORD = 1_000_000
SCALE = 158
TARGET = 1 << SCALE
SCREEN = prod(small_primes(127))
COLUMNS = 8
TRAIN = 128
HOLDOUT = 256


def limit():
    """Pay for the first-strike transcript and the joint interval partition."""
    pilot = 3_200_000
    with ctx.workprec(1100):
        check_constants()
    verify_theta([pilot])
    bounds()
    exceptional_draws()
    charge()
    margins()

    # First 29 bits of (n-1)/2 are floor(2^28 (n-1)/X).
    assert (5 << 26) > N
    assert ((arb(13)/8 + TWO**-23)*TWO**28 < N+EXTRA < 2*N)
    relative = TWO**(-START_BITS)
    assert 2*relative+(1+relative)*(TWO**-24+WIDTH*relative) < TWO**-23
    assert RAW < 2**28 and STRIPES == 2**6
    # At most 2^1024 queries per position, two monotone words, plus the label prefix.
    assert 6+2+28+1024+3-4096 < -3000
    assert 9*TWO**-38 + TWO**-3000 < TWO**-33

    rows = ROWS//STRIPES
    cost, deviation = rectangle_cost(50, [(rows, WIDTH)], pilot)
    density = 1/wheel(arb(pilot).log())[0]
    mean = rows*WIDTH*density
    sigma_sq = mean*(1+arb(rows-1)/DOMAIN)+18*(rows*density)**2+TWO**-650
    # The restricted interval has more than D/3 starts, so each stripe's
    # second moments increase by at most three relative to unrestricted Z.
    gap = arb("0.7")*pilot-mean
    assert gap > 0
    crowded = 3*STRIPES*sigma_sq/gap**2
    length = START_BITS-EXTRA-2*WORD-4096
    room = length-130-cost-2*MARGIN
    assert room > RESERVE
    tail = 3*STRIPES*(deviation/(room-RESERVE))**2
    relative = arb(3*STRIPES).sqrt()*deviation/room
    offset = crowded + tail + relative**2 + TWO**-33
    rate = price(50)/room*(1+relative)
    needed = int(((arb("0.5")-offset)/rate).ceil().unique_fmpz())
    assert offset+(needed-1)*rate < arb("0.5") < offset+needed*rate
    assert offset+MAX_GUESSES*rate < arb("0.5")
    print("History cost, deviation, room, offset, price, necessary guesses",
          *(v.str(14) for v in (cost, deviation, room, offset, rate)), needed)
    for count in (YEAR_BITS//TEST_BITS, FULL_GUESSES, MAX_GUESSES, NOMINATIONS):
        print("Choices, upper percent", count, (100*(offset+count*rate)).str(14))


def interval(d):
    return range((d+3)//4, (5*d+7)//8)


def exact():
    """Exhaust a finite restriction and verify the interval and residue-class split."""
    bits, extra, word = 19, 7, 2
    q = 17
    d = ((1 << bits)+q-1)//q
    mask = (1 << word)-1
    positions = (0, 3, 17)
    numerators = (0, 3**14, 7**9, *(1 << e for e in range(bits+1, bits+extra+1)))
    assert max(numerators) <= 1 << (bits+extra)
    prefixes = defaultdict(list)
    classes = defaultdict(list)
    examples = 0
    for z in interval(d):
        high, actual = [], []
        for position in positions:
            n = 1+q*(d+z+position)
            e = (n-1) >> (bits-4)
            assert bits < e <= bits+extra
            high.append(n >> (bits-4))
            low = (1+q*(d+(z & mask)+position)) & mask
            for x in numerators:
                quotient, r = divmod(x, n)
                scaled = (x << word)//n
                leading = r >> (bits+1-word)
                high.extend((scaled, leading))
                assert scaled >> word == quotient
                assert (scaled & mask) == ((r << word)//n)
                assert ((x-(scaled >> word)*low) & mask) == (r & mask)
                actual.extend((r & mask, (r << word)//n, leading))
                examples += 1
            assert pow(2, e, n) == (1 << e) % n
        prefixes[tuple(high)].append(z)
        classes[tuple(high), z & mask].append((z, actual))
    for starts in prefixes.values():
        assert starts[-1]-starts[0]+1 == len(starts)
    for rows in classes.values():
        assert all(actual == rows[0][1] for z, actual in rows)
        assert rows[-1][0]-rows[0][0] == (len(rows)-1)*(mask+1)
    assert max(map(len, classes.values())) > 1
    print("Starts, word checks, intervals, progressions, largest progression",
          len(interval(d)), examples, len(prefixes), len(classes), max(map(len, classes.values())))


def sample(seed, seen, steps):
    """Generate only observable predictors. Classify the labels separately."""
    rng = Random(seed)
    while True:
        q = rng.randrange((1 << 54)+1, 1 << 55, 2)
        if fmpz(q).is_prime():
            break
    assert q not in steps and 3*TARGET < q**3
    steps.add(q)
    d = (TARGET+q-1)//q
    v = rng.randint(1, d >> 48)
    digits, labels, active = [], [], []
    starts = interval(d)
    count = 0
    for _ in range(STRIPES):
        z = rng.randrange(starts.start, starts.stop)
        rows = [rng.randrange(DOMAIN), rng.randrange(DOMAIN)]
        count += COLUMNS*len(set(rows))
        for row, t in enumerate(rows):
            start = 1+q*(d+z+t*v)
            for column in range(COLUMNS):
                n = start+q*column
                assert TARGET < n < 2*TARGET
                e = (n-1) >> (SCALE-7)
                assert SCALE < e <= SCALE+50 and e//2 < SCALE
                # One modular reduction at the first eight exponent bits.
                r = (1 << e) % n
                digits.append((r & 255, (r << 8)//n, r >> (SCALE+1-8)))
                use = not (row and rows[0] == t) and gcd(n, SCREEN) == 1
                active.append(use)
                if use:
                    assert n not in seen
                    seen.add(n)
                    labels.append(n)
    colors = np.unpackbits(np.array(digits, dtype=np.uint8), axis=1)
    bits = colors.reshape(STRIPES, 2, COLUMNS, 3, 8)
    # Match corresponding bits in the same column and both adjacent columns.
    other = (bits == bits[:, ::-1]).sum(axis=-1)
    horizontal = (bits[:, :, 1:] == bits[:, :, :-1]).sum(axis=-1)
    adjacent = np.zeros_like(other)
    adjacent[:, :, 1:] += horizontal
    adjacent[:, :, :-1] += horizontal
    overlaps = np.concatenate((other, adjacent), axis=-1).reshape(len(active), 6)
    low, normalized, padded = np.split(colors, 3, axis=1)
    alignments = [(low == np.roll(word, shift, axis=1)).sum(axis=1)
                  for word in (normalized, padded) for shift in range(8)]
    x = np.column_stack((colors, overlaps, *alignments))[active].astype(float)
    assert len(x) == len(labels)
    return x, labels, q, count


def classify(samples, check_every):
    """Complete the Euler path from the eight-bit prefix and verify independently."""
    grids = []
    for features, labels, q, count in samples:
        truth = []
        for index, n in enumerate(labels):
            full = n//2
            prefix = full >> (SCALE-8)
            r = (1 << prefix) % n
            suffix = full-(prefix << (SCALE-8))
            actual = powmod(r, 1 << (SCALE-8), n)*powmod(2, suffix, n) % n
            assert actual == pow(2, full, n)
            prime = actual == (1 if n%8 in (1, 7) else n-1)
            if prime:
                assert linked(n, q, 2) or linked(n, q, 3)
            if index%check_every == 0:
                assert prime == bool(fmpz(n).is_prime())
            truth.append(prime)
        grids.append((features, np.array(truth), count))
    return grids


def holdout(weights, seen, steps, seed, ties, check_every):
    held = [sample(seed+i, seen, steps) for i in range(HOLDOUT)]
    rng = np.random.default_rng(ties)
    picks = []
    for features, labels, q, count in held:
        order = np.lexsort((rng.random(len(labels)), -(features@weights)))
        picks.append([labels[i] for i in order[:CAP]])
    digest = sha256(b"".join(n.to_bytes(20, "little") for group in picks for n in group))
    print("Held-out top seven per grid SHA256 before classification", digest.hexdigest())
    held_grids = classify(held, check_every)
    scores = evaluate(held_grids, weights, ties)
    hits = sum(any(fmpz(n).is_prime() for n in group) for group in picks)
    assert hits == int(scores[:, 0].sum())
    print("Terminal control wins", sum(y.any() for x, y, count in held_grids))
    bootstrap(scores)
    size_only = [(np.array([[n >> (SCALE-7)] for n in labels]), y, count)
                 for (_, labels, q, count), (_, y, _) in zip(held, held_grids, strict=True)]
    print("Smaller leading exponent first")
    evaluate(size_only, np.array([-1.0]), ties)
    return scores


def prediction(check_every=31):
    seen, steps = set(), set()
    training = classify([sample(5_100_000+i, seen, steps) for i in range(TRAIN)], check_every)
    weights = fit(training)
    print("Training grids, features", len(training), len(weights))
    evaluate(training, weights, 6_111)
    first = holdout(weights, seen, steps, 5_200_000, 6_112, check_every)
    repeat = holdout(weights, seen, steps, 5_300_000, 6_113, check_every)
    pooled = np.vstack((first, repeat))
    wins, expected, cost, baseline, pairs, total = pooled.sum(axis=0)
    law = np.ones(1)
    for chance in pooled[:, 1]:
        law = np.convolve(law, [1-chance, chance])
    print("Both blocks, wins, expectation, random upper tail, cost ratio, pair accuracy",
          wins, expected, law[int(wins):].sum(), cost/baseline, pairs/total)
    bootstrap(pooled)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    limit()
    exact()
    prediction()
    print("CPU seconds", round(process_time()-start, 3))
