"""How reliably can an early-identical row nominate another row's primes?"""

from itertools import combinations
from math import comb, factorial, prod, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from cf_sieve import prime_quotients
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS
from prime_norm_window_sampler_occupancy import V_MIN
from prime_norm_window_sampler_panels import progression
from prime_norm_window_turns import proof

ROWS = 768
SLOTS = ROWS*16384
VISIBLE = 27
SHARED = 26_776_000
RAW = START_BITS-64


def product_bits():
    """AM-GM within each interval of public primes, using integer power sums."""
    counts, sums = prime_quotients(VISIBLE)
    limit = 1 << VISIBLE
    total = arb(0)
    for k in range(1, 128):
        a, b = limit//(k+1), limit//k
        n = counts[b]-counts[a]
        total += n*(arb(sums[b]-sums[a])/n).log()
    total /= arb(2).log()
    assert total < 192_223_528
    assert (1+2*ROWS)*arb(2)**(192_223_528+SHARED-START_BITS) < arb(2)**-460
    assert (1+2*ROWS)*arb(2)**(RAW-START_BITS) < arb("1e-16")
    print("extra early primes, log product upper", counts[limit]-counts[2**20], float(total))


def density(bits):
    z = bits*arb(2).log()
    return 1/(arb.const_euler().exp()*(z+1/(2*z)))


def bound(d, m, r, b):
    """Expected covered fraction among one-bit neighbors, for mean list size m."""
    two = arb(2)
    v = density(b)
    assert b >= VISIBLE and 2 <= r <= 32
    gram = (1+2*LEVEL_BITS*two.log())*two**(2*LEVEL_BITS-START_BITS)
    assert gram < two**-170
    bad = two**-460 if d == SHARED else arb("1e-16")
    # Each signed power difference has odd part below 2**(gap+1).
    # At any cut at most floor(r**2/4) pairs span that cut.
    scale = arb(b)*(2**b-1)
    top = ((r*r//4)*(d-1)+comb(r, 2))/scale
    average = arb(comb(r, 2))*(d+4)/(3*scale)
    repeats = 1+(top.exp()-1)*average/top
    probability = ((1+gram)*factorial(r)*repeats*v/arb(V_MIN) /
                   (v*LEVEL_BITS*two.log())**r)
    # Factorial-moment estimate, with a separate looser closed form as a check.
    pairs = SLOTS*comb(d, r)*2**r*probability
    upper = bad+(m*(r-1)+(arb(m)**(r-1)*factorial(r)*pairs).root(r))/d
    simple = bad+arb(m)*(r-1)/d+2*m*(SLOTS*probability/m).root(r)
    assert upper < simple
    return upper


def certificate():
    product_bits()
    for d, bits in ((SHARED, 27), (RAW, 29)):
        for m, r in ((2, 16), (128, 12), (2048, 9), (65536, 6)):
            b = bits
            value = bound(d, m, r, b)
            print("bits, list, moment, cutoff bits, success upper", d, m, r, b, float(value))
            assert value < arb(".5")
        loss = bound(d, 2, 16, bits)
        zero = ROWS*(1+arb(2)**-170)/(arb(V_MIN)*LEVEL_BITS*arb(2).log())
        expected = 4*d*(arb(".5")-zero-loss)
        per_win = expected/arb(".5")
        print("zero-index debit, expected reads, reads given win, fraction on wins",
              *map(float, (zero, expected, per_win, per_win/(4*d))))
        if d == SHARED:
            assert loss < arb(".000032984")
        else:
            assert loss < arb(".000034908")
        assert 1-2*loss > arb(".99993")
        assert per_win/(4*d) > arb(".9994")
    level = 70_000_000
    area = level*LEVEL_BITS-level**2//2
    aligned = (2*SLOTS*(1+arb(2)**-170) /
               (arb(V_MIN)*density(VISIBLE)*arb(2).log()**2*area))
    aligned += arb(2)**-460
    print("aligned transfer of one complete mask", float(aligned))
    assert aligned < arb(".00000828")


def small_moments():
    """Check local prime-power bounds and all list sizes on tiny tables."""
    from itertools import product

    for d in range(4, 11):
        for r in range(2, d+1):
            sums = [sum(y-x+1 for x, y in combinations(subset, 2))
                    for subset in combinations(range(d), r)]
            assert 3*sum(sums) == len(sums)*comb(r, 2)*(d+4)
            assert max(sums) <= (r*r//4)*(d-1)+comb(r, 2)

    checked = 0
    for p in (11, 13, 17, 19):
        for shifts in combinations([1, -2, 4, -8, 16, -32, 64], 4):
            distinct = {s % p for s in shifts}
            n = len(distinct)
            occupied = sum(any((x+s) % p == 0 for s in shifts) for x in range(p))
            assert occupied == n
            assert p**n*(p-n) <= p*(p-1)**n
            checked += 1

    count = 0
    for word in product(range(2), repeat=12):
        a = [sum(word[i:i+4]) for i in range(0, 12, 4)]
        for m in (1, 2, 3):
            best = sum(sorted(a, reverse=True)[:m])
            for r in (2, 3, 4):
                residual = max(0, best-m*(r-1))
                assert residual**r <= m**(r-1)*factorial(r)*sum(comb(v, r) for v in a)
                count += 1
    print("local roots and finite-list checks", checked, count)


WIDTH = 64
TRIALS = 128
EARLY = (11, 13, 17, 19)
STRIDE = prod(EARLY)


def screen(labels, primes):
    """Reference first hit at a small public cutoff. Zero denotes no hit."""
    first = np.zeros_like(labels)
    for p in primes:
        hits = (labels % p == 0) & (first == 0)
        first[hits] = p
    return first


def miniature(depth, d):
    """One center, all its single-bit moves, and a separate replacement per orbit."""
    rng = np.random.default_rng(332192840+depth)
    timer = process_time()
    step, (origin,) = progression(depth, 5, 1)
    assert TRIALS*WIDTH <= STRIDE
    assert origin+step*(STRIDE << d) < 3**(3*depth) < 2**63
    late_primes = [p for p in range(20, 252) if fmpz(p).is_prime()]
    centers = rng.integers(1 << d, size=TRIALS)
    neighbors = centers[:, None] ^ (1 << np.arange(d))
    # A fresh conditional replacement, excluding the center and the d tested neighbors.
    alternatives = []
    for center in centers:
        while True:
            alt = int(rng.integers(1 << d))
            if (alt ^ int(center)).bit_count() > 1:
                alternatives.append(alt)
                break
    codes = np.column_stack([centers, alternatives, neighbors])
    offset = np.arange(TRIALS*WIDTH).reshape(TRIALS, 1, WIDTH)
    labels = origin+step*(STRIDE*codes[:, :, None]+offset)
    first = screen(labels, EARLY)
    assert np.all(first == first[:, :1])
    early = first[:, 0] == 0
    late = screen(labels, late_primes)
    clear = (first == 0) & (late == 0)
    # Rank before obtaining the prime verdicts. Use one random order per orbit.
    choices = np.zeros((TRIALS, 4, WIDTH), dtype=bool)
    for j in range(TRIALS):
        order = rng.permutation(WIDTH)
        for k, keep in enumerate((clear[j, 0], clear[j, 1], early[j], early[j])):
            line = order[keep[order]]
            if k == 3:
                line = rng.permutation(line)
            assert len(line) >= 2
            choices[j, k, line[:2]] = True
    screen_time = process_time()-timer
    timer = process_time()
    truth = np.array([bool(fmpz(int(n)).is_prime()) for n in labels.flat]).reshape(labels.shape)
    assert not np.any(truth & ~clear)
    target = truth[:, 2:]
    wins = np.any(target[:, None] & choices[:, :, None], axis=3).sum(axis=(0, 2))
    count = target.sum(axis=1)
    matched = (count*clear[:, 0]).sum()
    hits = target.sum()
    random_mean = variance = best = 0
    for j in range(TRIALS):
        weights = count[j, early[j]]
        n, k = len(weights), int(clear[j, 0].sum())
        random_mean += weights.sum()*k/n
        variance += k*(n-k)/(n-1)*weights.var()
        packed = [int.from_bytes(x, "little") for x in
                  np.packbits(target[j].T, axis=1, bitorder="little")]
        best += max((x | y).bit_count() for x, y in combinations(packed, 2))
    # Verify one full neighbor orbit for each depth and every selected position
    # on a disjoint subsample of orbits by the independent primary and replay.
    verified = 0
    for j in range(0, TRIALS, 16):
        columns = range(WIDTH) if j == 0 else np.flatnonzero(choices[j].any(axis=0))
        for row in range(d+2):
            for i in columns:
                n = int(labels[j, row, i])
                assert proof(n, depth) == truth[j, row, i]
                assert int(first[j, row, i]) == next((p for p in EARLY if n % p == 0), 0)
                assert int(late[j, row, i]) == next((p for p in late_primes if n % p == 0), 0)
                verified += 1
    checks = process_time()-timer
    cells = d*int(early.sum())
    agreements = int(((clear[:, 2:] == clear[:, :1]) & early[:, None]).sum())
    print("depth, d, labels, equal early cells, live cells, later agreements, verified",
          depth, d, labels.size, TRIALS*d*WIDTH, cells, agreements, verified)
    print("prime hits, aligned, shuffle mean, sd, z, recall, enrichment",
          hits, matched, random_mean, sqrt(variance), (matched-random_mean)/sqrt(variance),
          matched/hits, matched/random_mean)
    print("trials, two-pick wins from copy, replacement, random, reshuffle, hindsight best",
          TRIALS*d, *wins, best)
    print("screen through selection, validation CPU seconds", screen_time, checks)
    assert agreements < cells and max(wins) <= best <= TRIALS*d


if __name__ == "__main__":
    with ctx.workprec(192):
        certificate()
    small_moments()
    for depth, bits in ((9, 3), (11, 10), (13, 16)):
        miniature(depth, bits)
