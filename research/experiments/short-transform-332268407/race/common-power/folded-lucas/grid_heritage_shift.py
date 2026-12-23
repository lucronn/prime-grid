"""Replay Prime Grid and test its fixed 2,310 shift on unreused divisor outcomes."""
from argparse import ArgumentParser
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path

import numpy as np
from flint import arb, ctx

from grid_census import YEAR, checked_ms
from grid_census_diagonal import GAP, holdout, predict_shift, recount, scan
from grid_full_score import EXTRA, LENGTH, SOURCE, STEP, labels, pair_stats, panel, strike
from grid_heritage_adaptive import D, FIRST, STOP, W
from grid_heritage_density import active, candidates, orbit
from grid_heritage_window import BITS, audit, first_divisors, largest_primes, survivors
from grid_strip_holdout import Score, small_primes

PATH = Path(__file__).with_suffix(".bits")
DIGEST = "553268c50fe17260ae4dc6ecad0ab34d2ec85c670785fd97948266b33f0a6498"
LOW = 1 << 40
HIGH = 1 << 41


def screened():
    """Read the cumulative mask in the same format as the earlier screen."""
    data = PATH.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("Saved 41-bit mask differs from the verified screen")
    return np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little").astype(bool)


def viewer_sample(first):
    """Replay the fixed visualizer selection and score one new interval."""
    best = scan("down", SOURCE, max_span=150)
    assert best["to"] - SOURCE == predict_shift(SOURCE) == GAP == 2310
    assert best["span"] == 150 and best["count"] == recount(SOURCE, GAP)
    lines, target, source, groups = panel(first)
    chosen = labels(source)
    inverses = [(p, pow(STEP, -1, p)) for p in EXTRA]
    deeper = np.concatenate([strike(b, inverses)[idx] for _, b, idx in lines])
    order = np.random.default_rng(GAP).permutation(len(target))
    sieved = order[deeper[order]][:int(chosen.sum())]
    actual = labels(target)
    fresh = pair_stats(groups, chosen, actual)
    assert len(sieved) == fresh.picks and deeper[actual].all()
    print("Deeper screen survivors, primes in equal budget", deeper.sum(), actual[sieved].sum())
    _, backup = holdout(SOURCE, first, first + LENGTH - 1)
    assert (fresh.eligible, fresh.hits, fresh.picks, fresh.positives) == (
        backup.eligible, backup.hits, backup.picks, backup.positives)
    assert abs(fresh.expected - backup.expected) < 1e-7
    return fresh, int(deeper.sum()), int(actual[sieved].sum())


def viewer():
    fresh, deeper, hits = viewer_sample(262_145)
    assert (fresh.eligible, fresh.picks, fresh.positives, fresh.hits) == (
        165_813, 85_560, 85_636, 44_167)
    assert (deeper, hits) == (140_216, 52_175)


def next_primes():
    """Independently sieve j in q = LOW + 1 + 2D*j and compare with FLINT."""
    stride = 2*D
    flags = np.ones((HIGH - LOW)//stride, dtype=bool)
    for p in small_primes(isqrt(HIGH)):
        if p != 2:
            flags[-(LOW+1)*pow(stride, -1, p) % p::p] = False
    eligible = [LOW + 1 + stride*j for j in np.flatnonzero(flags).tolist()]
    assert eligible == [q for q in candidates(D, HIGH) if q > LOW]
    primes = [q for q in eligible if active(W, q)]
    assert primes == [q for q in eligible if pow(-pow(W, -D, q), (q-1)//stride, q) == 1]
    assert (len(eligible), len(primes)) == (18_717, 9_319)
    print("Eligible and active in extension", len(eligible), len(primes))
    return eligible, primes


def extend(old):
    eligible, primes = next_primes()
    witness = first_divisors(primes)
    digest = sha256(witness.astype("<u2", copy=False).tobytes()).hexdigest()
    assert digest == "b8cd70d3a3a0322095ea5156fb10e0289717c52847259060f070896ce56e2519"
    for i in np.flatnonzero(witness):
        q = primes[int(witness[i])-1]
        assert pow(W*(FIRST+int(i))**2, D, q) == q-1
    new = old & (witness == 0)
    assert np.count_nonzero(witness) == 204_660 and new.sum() == 6_292_830
    print("Distinct hits, new exclusions, survivors",
          np.count_nonzero(witness), int(old.sum()-new.sum()), new.sum())
    rng = np.random.default_rng(41)
    for i in rng.choice(np.flatnonzero(new), 16, replace=False):
        b = W*(FIRST+int(i))**2
        assert all(pow(b, D, q) != q-1 for q in eligible)
    i = int(np.argmax(old & ~new))
    print("First new exclusion", FIRST+i, primes[int(witness[i])-1])
    print("Complete-period predicted survivor count", old.sum()*prod(1-2*D/q for q in primes))
    data = np.packbits(new, bitorder="little").tobytes()
    assert sha256(data).hexdigest() == DIGEST
    if PATH.exists():
        assert PATH.read_bytes() == data
    else:
        with PATH.open("xb") as dest:
            dest.write(data)


def paired(flags):
    """Pair the two halves of each complete block, using each multiplier once."""
    size = len(flags)//(2*GAP)*(2*GAP)
    blocks = flags[:size].reshape(-1, 2, GAP)
    return blocks[:, 0], blocks[:, 1]


def compare(eligible, chosen, passed):
    score = Score()
    counts = [mask.sum(axis=1) for mask in (eligible, eligible & chosen,
                                           eligible & passed, eligible & chosen & passed)]
    score.add(*counts)
    score.report("Paired multipliers")
    print("Target pass rate, selected and overall",
          score.hits/score.picks, score.positives/score.eligible)
    return score


def prize_grid(old, new):
    early = np.ones(STOP-FIRST, dtype=bool)
    for q in candidates(D, 1 << 32):
        if active(W, q):
            orbit(W, q, early)
    assert early.sum() == 8_040_537 and old.sum() == 6_450_191
    assert not (old & ~early).any() and not (new & ~old).any()
    a, b = paired(early)
    left, right = paired(old)
    reference = compare(a & b, left, right)
    assert (reference.eligible, reference.picks, reference.positives, reference.hits) == (
        3_851_944, 3_089_741, 3_090_113, 2_478_600)
    # The source selector sees only the old mask. Every target already passed it.
    next_left, next_right = paired(new)
    forward = compare(a & right, left, next_right)
    reverse = compare(b & left, right, next_left)
    assert (forward.eligible, forward.picks, forward.positives, forward.hits) == (
        3_090_113, 2_478_600, 3_014_909, 2_418_004)
    assert (reverse.eligible, reverse.picks, reverse.positives, reverse.hits) == (
        3_089_741, 2_478_600, 3_014_285, 2_418_179)


def costs(new):
    seconds = checked_ms()["checked_ms"]/1000
    steps = int(((D-2)*arb(W*FIRST**2).log()/arb(2).log()).floor().unique_fmpz())
    assert steps == 332_192_492
    p = arb.const_euler().exp()*41/BITS
    tests = int((-arb(2).log()/(1-p).log()).ceil().unique_fmpz())
    assert tests == 3_153_191
    print("Modeled p, calls, seconds per test", p.str(12), tests, YEAR/tests)
    print("Projected T4-years, grid and Mersenne",
          tests*steps*seconds/YEAR, 780_061_285_122_904*seconds/YEAR)
    slots = int(YEAR/(steps*seconds))
    assert slots == 14
    required = 1 - (-arb(2).log()/slots).exp()
    print("Required prime rate and enrichment", required.str(12), (required/p).str(12))
    assert audit(largest_primes(), new, tests) == (1_832_705, 826_546_547_330_110_294_182)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true", help="recompute the extension")
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = 160
    old = survivors()
    if args.rebuild:
        extend(old)
    new = screened()
    assert new.sum() == 6_292_830 and new[0]
    prize_grid(old, new)
    costs(new)
    viewer()
