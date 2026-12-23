"""Check whether ranking actual viewer overlaps helps on fresh shortlift grids."""
from collections import Counter
from hashlib import sha256
from math import ceil, gcd, log, log1p, prod
from pathlib import Path
from random import Random
from statistics import mean, stdev
from time import process_time
import json

import numpy as np
from flint import arb, ctx, fmpz

from grid_record_level7_predict import LAST, WIDTH, pixels
from grid_reciprocal_proth import reduce_blocks
from grid_sphere_shortcount import R, SIZE, U, Y, viewer_check
from grid_sphere_shortlift import DEPTH, TRITS, address_prime, setup

PICKS = 13
GAPS = (12, 2310, WIDTH-1, WIDTH+1)
MARGIN = max(GAPS[:2])
ROWS = 2048


def choose(flags):
    """Select and lock the two arms before generating any target grid."""
    rng = np.random.default_rng(110_218_013)
    # Include one full guard row on both sides, for the diagonals.
    first = (LAST-U+WIDTH-1)//WIDTH+1
    stop = (LAST-Y)//WIDTH-1
    rows = rng.choice(np.arange(first, stop), size=ROWS, replace=False)
    chosen = np.empty((ROWS, 2, PICKS), dtype=np.int32)
    scores = np.empty_like(chosen, dtype=np.uint8)
    for i, y in enumerate(rows):
        high = LAST-int(y)*WIDTH
        x = np.arange(MARGIN+((high-1) % 2), WIDTH-MARGIN, 2, dtype=np.int32)
        index = (high-x-Y-1)//2
        index = index[flags[index] != 0]
        assert min(index) >= max(GAPS)//2 and max(index)+max(GAPS)//2 < len(flags)
        score = sum(flags[index-gap//2]+flags[index+gap//2] for gap in GAPS)
        # Shuffle before stable sorting so no position wins a tie systematically.
        order = rng.permutation(len(index))
        order = order[np.argsort(8-score[order], kind="stable")]
        selections = (order[:PICKS], rng.choice(order[PICKS:], PICKS, replace=False))
        for arm, subset in enumerate(selections):
            chosen[i, arm] = 2*index[subset]+Y+1
            scores[i, arm] = score[subset]
    assert np.unique(chosen).size == chosen.size
    assert np.all(scores[:, 0].min(axis=1) >= scores[:, 1].max(axis=1))
    print("Locked SHA256", sha256(chosen.astype("<i4").tobytes()).hexdigest())
    print("Mean neighboring primes", scores.mean(axis=(0, 2)))
    # Check the geometry, mirrored addresses and neighbor scores in the viewer.
    neighbors = [0]+[delta for gap in GAPS for delta in (gap, -gap)]
    sample = chosen[::128, :, 0].flatten().tolist()
    actual = pixels([a+delta for a in sample for delta in neighbors])
    for a, score in zip(sample, scores[::128, :, 0].flatten(), strict=True):
        assert actual[a] and sum(actual[a+delta] for delta in neighbors[1:]) == score
    return chosen


def extended_screen(chosen, flags):
    """Scan all viewer addresses just past the cutoff on the actual fixed grid."""
    start = process_time()
    base, step = setup(R, Y, U, DEPTH, TRITS, 1, 1, 0)
    assert base.bit_length() == (base+step*U).bit_length() == 332_192_811
    assert step == (2*3**TRITS) << (R+10)
    ready = process_time()
    # The screen primes themselves occur at the start of the viewer range.
    primes = Y+1+2*np.flatnonzero(flags[:500_000])
    intercepts = reduce_blocks(fmpz(base), primes)
    strides = reduce_blocks(fmpz(step), primes)
    hits = {}
    for p, a0, d in zip(primes.tolist(), intercepts.tolist(), strides.tolist(), strict=True):
        assert p > U-Y and d != 0
        a = Y+1+(-a0*pow(d, -1, p)-Y-1) % p
        if a <= U and a % 2 and flags[(a-Y-1)//2]:
            hits.setdefault(a, []).append(p)
    screened = process_time()
    # Independently project the original coefficient onto just the divisors.
    m = prod((p for factors in hits.values() for p in factors), start=fmpz(1))
    constant = (23 << (2*R))+(6 << R)+1
    c = fmpz((base-constant) >> (R+10)) % m
    for a, factors in hits.items():
        assert fmpz(a).is_prime()
        for p in factors:
            assert fmpz(p).is_prime()
            scale = pow(2, R, p)
            coeff = int(c % p)+2*3**TRITS*a
            assert (23*scale**2+6*scale+1+1024*scale*coeff) % p == 0
    print("Extended screen, primes, strikes, distinct, survivors", len(primes),
          sum(map(len, hits.values())), len(hits), SIZE-len(hits))
    print("CPU seconds for setup, screen", ready-start, screened-ready)
    for i in range(2):
        struck = [(a, hits[a]) for a in chosen[:, i].flatten().tolist() if a in hits]
        for a, factors in struck:
            n = fmpz(base+step*a)
            assert all(n % p == 0 for p in factors)
        print("Arm, verified exclusions, examples", i, len(struck), struck[:3])
    return hits


def experiment(chosen):
    """New random parameters in every row, identical for both arms."""
    rng = Random(202612180013)
    r, cutoff = 180, 31
    wheel = int(fmpz.primorial_ui(cutoff))//6
    modulus = wheel*address_prime(U)
    height = (1 << (r-11))//(2*3**TRITS*modulus)-2*U-1
    assert height > 0
    outcomes = []
    for pair in chosen.tolist():
        beta = rng.randrange(1, 3**(TRITS-1))
        while beta % 3 == 0:
            beta = rng.randrange(1, 3**(TRITS-1))
        unit = rng.randrange(1, modulus)
        while gcd(unit, modulus) != 1:
            unit = rng.randrange(1, modulus)
        base, step = setup(r, cutoff, U, DEPTH, TRITS, beta, unit, rng.randrange(height))
        counts = []
        for arm in pair:
            hits = 0
            for a in arm:
                n = fmpz(base+step*a)
                assert n.bit_length() == 365 and n.gcd(6*wheel) == 1
                passed = pow(fmpz(3), n//2, n) == n-1
                assert passed == bool(n.is_prime())
                hits += passed
            counts.append(hits)
        outcomes.append(counts)

    for block in (outcomes[:ROWS//2], outcomes[ROWS//2:], outcomes):
        hits = list(map(sum, zip(*block)))
        differences = [a-b for a, b in block]
        se = stdev(differences)/(len(differences)**0.5*PICKS)
        print("Per arm, hits, prime-rate difference and paired SE",
              len(block)*PICKS, hits, mean(differences)/PICKS, se)
    print("Numbers of rows with any hit", [sum(x > 0 for x in arm) for arm in zip(*outcomes)])
    print("Rows by paired difference", sorted(Counter(differences).items()))


def mertens(bits_or_value, power_of_two=False):
    log_x = bits_or_value*arb(2).log() if power_of_two else arb(bits_or_value).log()
    spread = 1/(5*log_x)
    const = arb.const_euler().exp()
    return const*(log_x-spread), const*(log_x+spread)


def ceilings():
    """Interval checks for the Brun–Titchmarsh and trial-flag bounds."""
    log_two = arb(2).log()
    q = address_prime(U)
    lower, upper = mertens(Y)
    # M = W*q, W has 158,689,623 bits. The 2,3 factors are absent from W.
    log_m = 158_689_622*log_two + arb(q).log()
    concentration = (upper/3)*q/(q-1)
    assert concentration < 12 and log_m-concentration.log() > 158_689_670*log_two
    single = 6*concentration*(Y+1)/Y/log_m
    assert PICKS*single < arb("0.000007801")
    print("Viewer only, one pick and 13 picks", single, PICKS*single)
    # A preselected address set, all trial flags, arbitrary ranking afterwards.
    for depth, addresses, cap, sieve_bits, limit in (
        (32, SIZE, 1_100_000, 20_000_000, "0.0000371"),
        (84, 250_000, 310_000, 39_000_000, "0.0000500"),
    ):
        z = 1 << depth
        _, high = mertens(depth, True)
        lam = addresses*(high/lower).log() + (upper/3).log()
        moment = 10_000
        assert lam < cap-moment
        tail = (lam/(cap-moment))**moment
        assert tail < arb(2)**-650 and z**moment < 1 << 1_000_000
        log_cost = arb(cap+1).log()+cap*(1+(arb(z)*addresses/cap).log())
        slack = (log_m-concentration.log()-3*log_cost)/log_two-2*sieve_bits
        assert slack > 400_000
        # At the selected label the progression step has all prime factors <= U.
        per_pick = high*q/(q-1)/(sieve_bits*log_two)/(1-tail)+arb(2)**-400_000
        total = 2*concentration*tail+PICKS*per_pick
        assert total < arb(limit)
        print("Depth, positions, lambda, spare bits, 13-pick upper bound",
              depth, addresses, lam, slack, total)


def reference():
    directory = Path(__file__).resolve().parents[2]/"broad-screen"
    timing = json.loads((directory/"cuda"/"summary.json").read_text())
    leader = json.loads((directory/"ranking.json").read_text())["leaders"][0]
    fastest = next(row for row in timing["trials"] if
                   row["exponent"] == leader["p"] and row["plan"] == timing["fastest"])
    seconds = sum(fastest["seconds"])*leader["p"]/4096
    trials = ceil(log(0.5)/log1p(-1/leader["odds_denominator"]))
    years = trials*seconds/(365*86400)
    assert trials == timing["equal_odds_tests_for_half"]
    assert abs(seconds/86400-timing["days"]) < 1e-6
    assert abs(years-timing["one_year_multiplier"]) < 0.01
    assert int(365*86400/seconds) == PICKS
    print("Mersenne projection, days, trials and T4 years", seconds/86400, trials, years)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    reference()
    ceilings()
    flags = np.frombuffer(viewer_check(), dtype=np.uint8)
    chosen = choose(flags)
    extended_screen(chosen, flags)
    experiment(chosen)
    print("CPU seconds excluding Node", process_time()-start)
