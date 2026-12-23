"""Limits on noisy prime selection across encodings, and a coded counterexample."""

from fractions import Fraction
from itertools import combinations
from random import Random
from time import process_time

from flint import arb, ctx

from proth_diffusion_fareypool import SIZE, independent as sieve


SURVIVORS = 19_616_945
MEAN = Fraction(7153, 4000)
PROOF = 2_300_000
SLOTS = (365*86400-1000)//PROOF-1
BITS = SIZE.bit_length()-1


def ceiling(s, ratio, tests):
    """Upper bound using the sum of reciprocal masses of all winners."""
    if (1+(tests-1)*ratio)*s >= 1:
        return Fraction(1)
    miss = Fraction(1)
    for j in range(tests):
        miss *= 1-s/(1-j*ratio*s)
    return 1-miss


def ball(x):
    return arb(x.numerator)/x.denominator


def independent(mean, count, per_label, ratio, tests):
    """Binomial average, summing only the terms with a positive miss bound."""
    p = ball(mean/count)
    prob = (1-p)**count
    miss = arb(0)
    for winners in range(count+1):
        bound = ceiling(winners*per_label, ratio, tests)
        if bound == 1:
            break
        miss += prob*ball(1-bound)
        prob *= (count-winners)*p/((winners+1)*(1-p))
    return 1-miss


def models():
    assert BITS == 26 and SLOTS == 12
    for rate in (Fraction(4, 25), Fraction(161, 1000), Fraction(17, 100), Fraction(1, 5)):
        ratio = rate/(1-rate)
        per_label = (2*(1-rate))**BITS/SURVIVORS
        cap = ceiling(MEAN*per_label, ratio, SLOTS)
        iid = independent(MEAN, SURVIVORS, per_label, ratio, SLOTS)
        assert 0 < iid < ball(cap)
        print("Rate, marginal upper, independent upper",
              float(rate), ball(cap).str(14), iid.str(14))
        if rate == Fraction(1, 5):
            assert cap < Fraction(206, 1000)
        if rate == Fraction(17, 100):
            assert cap < Fraction(47, 100)


def best_two(weights, support, winners):
    """Allow the second center to depend on the first failed test."""
    second = {}
    totals = [sum(row[i] for i in support) for row in weights]
    hits = [sum(row[i] for i in winners) for row in weights]
    for t in support:
        if t in winners:
            second[t] = Fraction(1)
        else:
            second[t] = max(Fraction(hit, total-row[t])
                            for hit, total, row in zip(hits, totals, weights))
    return max(sum(row[t]*second[t] for t in support)/total
               for row, total in zip(weights, totals))


def small(keep):
    """Translate one winner to zero by XOR. Cover all supports and winner sets."""
    cube = range(8)
    supports = games = 0
    ratio = Fraction(1, keep)
    weights = [[keep**(3-(i ^ j).bit_count()) for j in cube] for i in cube]
    for mask in range(1, 256, 2):
        support = [t for t in cube if mask >> t & 1]
        q = {t: Fraction(keep**3, sum(weights[t][i] for i in support)) for t in support}
        assert sum(q.values()) <= (2/(1+ratio))**3
        supports += 1
        for extra in range(len(support)):
            for rest in combinations(support[1:], extra):
                winners = (0, *rest)
                bound = ceiling(sum(q[t] for t in winners), ratio, 2)
                assert best_two(weights, support, winners) <= bound
                games += 1
    print("Small translated supports and adaptive games", supports, games)


def code():
    """Columns of a binary parity check matrix, first seven are the identity."""
    columns = []
    x = 1
    for _ in range(BITS+7):
        columns.append(x)
        x <<= 1
        if x & 128:
            x ^= 203
    assert columns[:7] == [1 << i for i in range(7)]
    assert len(set(columns)) == 33 and 0 not in columns

    # Count error patterns by their seven-bit check result. No flip has weight four.
    dp = [1]+[0]*127
    for column in columns:
        dp = [4*value+dp[s ^ column] for s, value in enumerate(dp)]
    assert sum(dp) == 5**33
    # Independently project onto check result zero with all 128 characters.
    dual = [sum((s & c).bit_count() % 2 for c in columns) for s in range(128)]
    assert 128*dp[0] == sum(5**(33-w)*3**w for w in dual)
    heat = Fraction(dp[0], 4**33)
    transmission = 1-(1-1/heat)**SLOTS
    present = 1-(1-ball(MEAN/SURVIVORS))**SURVIVORS
    modeled = present*ball(transmission)
    assert transmission > Fraction(62, 100) and modeled > arb("0.516")
    print("Zero syndrome weight, scaled mass", dp[0], ball(heat).str(14))
    print("Conditional transmission, modeled presence, modeled oracle lower",
          ball(transmission).str(14), present.str(14), modeled.str(14))
    print("Expected raw proposal upper for all tests", float(SLOTS*Fraction(5, 4)**33))
    return columns


def noise_chunk(draw):
    """Each zero base-five digit flips its bit."""
    word = 0
    for i in range(6):
        draw, digit = divmod(draw, 5)
        if digit == 0:
            word |= 1 << i
    return word


def check_bits(columns):
    table = [0]
    for column in columns:
        table += [word ^ column for word in table]
    return table


def planted(columns):
    """Attempt to recover a supplied center in twelve accepted tests."""
    digest = "19c0e5d499f5dd7d483a5a05ce6a322a3b2f9cf7ad0243d24f51b14dfcf3ed01"
    live = sieve(digest)
    rng = Random(20261217)
    targets = []
    while len(targets) < 512:
        t = rng.randrange(SIZE)
        if live[t] and t not in targets:
            targets.append(t)
    chunks = [noise_chunk(i) for i in range(5**6)]
    low = check_bits(columns[7:20])
    high = check_bits(columns[20:])
    for bits in (26, 33):
        rng = Random(20261217+bits)
        recovered = proposals = tests = 0
        for target in targets:
            spent = set()
            while len(spent) < SLOTS:
                proposals += 1
                # Generate 36 flips and discard the high unused bits.
                error = 0
                draw = rng.randrange(5**36)
                for _ in range(6):
                    draw, chunk = divmod(draw, 5**6)
                    error = (error << 6) | chunks[chunk]
                output = error % SIZE
                if bits == 33 and low[output % 8192] ^ high[output >> 13] != (error >> 26) % 128:
                    continue
                label = target ^ output
                if not live[label] or label in spent:
                    continue
                tests += 1
                if label == target:
                    recovered += 1
                    break
                spent.add(label)
        print("Bits, planted hits of 512, accepted tests, raw proposals",
              bits, recovered, tests, proposals)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 140
    start = process_time()
    small(4)
    small(2)
    models()
    columns = code()
    planted(columns)
    print("CPU seconds", round(process_time()-start, 4))
