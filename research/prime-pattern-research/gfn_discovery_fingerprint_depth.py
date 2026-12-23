"""How fast must a shared 83-bit screen run to reduce the full discovery bill?"""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
from random import Random

from flint import ctx, fmpz
from gmpy2 import is_prime

from gfn_discovery_parity_tariff import EARLY, MARGIN, Plan, YEAR
from gfn_discovery_resident_price import PREFIXES, WINDOWS, baseline, blocks, prefix


LOW = 5 << 58
HIGH = 1 << 61
EXTENDED = HIGH >> 22
DRAWS = 1 << 18
SEED = 202612225383
RATE = D(".086546788")
SETUP = D(".353919623")

# Jobs, last sampled rank, repeated and distinct upper sums of 42-bit phase
# keys. Use --replay to reconstruct every sum from the original shallow mask.
# Both nominal plans use the incumbent rank. Stress controls follow the
# common-target headroom audit. All extended plans use the .48 floor.
SCHEDULES = {
    (D(1), WINDOWS): (1_591_069, 3_418_894, *PREFIXES[D(1)][:2]),
    (D(1), EXTENDED): (1_576_355, 3_418_894,
                       2_918_054_795_248_111_314_076_455, 2_868_734_116_749_712_284_822_243),
    (D(".99"), WINDOWS): (1_607_142, 3_448_738,
                          3_018_066_458_638_069_401_942_630, 2_963_954_090_814_709_380_433_014),
    (D(".99"), EXTENDED): (1_592_278, 3_437_500,
                           2_971_265_357_063_780_949_954_702, 2_918_784_253_026_464_623_252_062),
    (D(".95"), WINDOWS): (1_674_815, 3_591_155,
                          3_286_750_118_126_934_628_554_435, 3_209_801_470_547_011_650_039_015),
    (D(".95"), EXTENDED): (1_659_325, 3_591_155,
                           3_226_443_713_818_440_472_324_425, 3_156_884_252_391_475_899_114_285),
}


def supply():
    """Charge every new progression prime as compatible with every row.

    The unconditional chance to draw k and keep it is LOW/((HIGH-LOW)*k).
    Thus the mean pass count bounds the sum of 1/k over all new primes.
    Multiply by LOW/(LOW-1) to cover -log(1-1/k). This loss is uniform,
    so a single additional tail event covers every previously sampled rank.
    """
    assert LOW == (prefix.MAX_WINDOWS+1) << 22 and HIGH*prefix.STEP == 1 << 83
    rng = Random(SEED)
    thinned = hits = 0
    digest = sha256()
    for _ in range(DRAWS):
        k = rng.randrange(LOW, HIGH)
        if rng.randrange(k) >= LOW:
            continue
        thinned += 1
        q = 1+prefix.STEP*k
        if is_prime(q):
            assert fmpz(q).is_prime()
            digest.update(k.to_bytes(8, "little"))
            hits += 1
    assert (thinned, hits) == (205_782, 7_186)
    assert digest.hexdigest() == "ce719362838790ca97013637aafce13329c32eeba9224975ec15889fd4f573b6"
    upper = prefix.upper_count(hits)
    assert upper == 7886
    tail = D(HIGH-LOW)*upper / ((LOW-1)*DRAWS)
    # Worst of the original simultaneous 22 bounds in gfn_discovery_prefix42.md.
    old = D(41*prefix.upper_count(17_207))/(prefix.DRAWS-1)
    assert (-old).exp() > D(".489") and (-old-tail).exp() > D(".48")
    risk = 4*(-D(27)).exp()+(-D(25)).exp()+23*(-D(32)).exp()
    assert risk < D("1e-10")
    print("Tail draws, retained, primes, Chernoff ceiling", DRAWS, thinned, hits, upper)
    print("Added log loss, survival floor, union risk",
          round(tail, 14), round((-old-tail).exp(), 14), round(risk, 18))


def delivery(n, density, windows):
    """Use the incumbent recovery law at the two supported depths only."""
    if windows not in (WINDOWS, EXTENDED):
        raise ValueError("Unsupported window count")
    grid = blocks.depth.GRID
    probability = grid.PROBABILITY*density*blocks.depth.depth(windows)
    fill = 1-blocks.loss(n)/n
    recovery = blocks.RECOVERY
    grants = recovery.capacities(n, recovery.MASS)[0]+5000
    gross = fill*(1-(1-probability)**n)
    score, _ = recovery.delivery(n, probability, fill, gross, recovery.MASS,
                                 (grants, grants), grid.INFLATION)
    return score-grid.DEBIT-D(3)/((windows << 22)-1), grants


def schedule(density, windows, target, ranks, keys):
    jobs, last, repeated, distinct = SCHEDULES[density, windows]
    limits = prefix.limits(jobs)
    limits[-1] = (limits[-1][0], last)
    floor = D(".48") if windows == EXTENDED else D(".489")
    filled = previous = 0
    for count, rank in limits:
        filled += count
        assert previous < rank <= prefix.SIZE42 and rank in ranks
        assert rank*floor >= filled+blocks.MARGIN
        previous = rank
    assert filled == jobs and len(limits) <= 17
    if keys is not None:
        assert blocks.ceilings(keys, limits) == (repeated, distinct)

    score, grants = delivery(jobs, density, windows)
    below = delivery(jobs-1, density, windows)[0]
    assert below < target <= score < delivery(jobs+1, density, windows)[0]
    if windows == WINDOWS:
        assert (score, grants) == blocks.delivery(jobs, density, windows)
    print("Density, windows, jobs, grants, last rank, below, achieved",
          density, windows, jobs, grants, last, round(below, 15), round(score, 15))

    work = tuple(blocks.amount(value, jobs) for value in (repeated, distinct))
    case = blocks.depth.budget(density, jobs, grants, EARLY, prefix.FEES)
    # The sorting and preparation days are in blocks.bill and Plan.costs.
    # Charge the original sign sample day and one more for the q-only tail.
    samples = D(86400)*(1+(windows == EXTENDED))/YEAR
    ordinary = max(blocks.bill(case, work, prefix.STEPS, extra=True))
    slow = max(blocks.bill(case, work, prefix.STEPS, extra=True, slowdown=D("1.05")))
    plan = Plan("83-bit audit", windows, jobs, grants, score, ordinary+samples, slow+samples)
    if windows == WINDOWS:
        assert plan.costs(RATE, SETUP, True) == prefix.costs(
            density, windows, jobs, grants, score, work, True)
    return plan


def thresholds(control, proposal, extra_setup, trial_rate):
    """Both screen margins apply to the raw seconds in every late window."""
    late = proposal.windows-EARLY
    batches = (late+63)//64
    setup = SETUP+extra_setup
    old = control.costs(RATE, SETUP, True)
    new = proposal.costs(trial_rate, setup, True)
    print("Years at control and proposed rates, savings %, ratio",
          round(old[0], 6), round(new[0], 6), round(100*(1-new[0]/old[0]), 6),
          round(old[0]/new[0], 9))
    print("Years with common extra 25% screen margin and 5% slower powers",
          round(old[3], 6), round(new[3], 6))
    for saving in map(D, ("0", ".005", ".01")):
        limits = []
        # At index 1 the same additional 25% screen stress applies on both sides.
        for index, factor in enumerate((D(1), MARGIN)):
            target = old[index]*(1-saving)
            fixed = proposal.base+(batches*setup+86400)/YEAR
            rate = (target-fixed)*YEAR/(late*MARGIN**2*factor)
            if rate > 0:
                assert abs(proposal.costs(rate, setup, True)[index]-target) < D("1e-45")
            limits.append(round(1000*rate, 9))
        print("Savings %, maximum raw ms/window, normal and extra margin", 100*saving, *limits)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--replay", action="store_true", help="Regenerate the 42-bit phase sums")
    cli.add_argument("--extra-setup", type=D, default=D(0),
                     help="Additional seconds per 64 late windows on the proposal")
    cli.add_argument("--rate", type=D, default=RATE/2,
                     help="Hypothetical raw seconds per late window, default half the old peak")
    args = cli.parse_args()
    if not args.extra_setup.is_finite() or args.extra_setup < 0:
        cli.error("Expected nonnegative finite additional setup seconds")
    if not args.rate.is_finite() or args.rate <= 0:
        cli.error("Expected positive finite window seconds")
    supply()
    with redirect_stdout(None):
        ranks = {rank for jobs, _, _ in prefix.quotas().values() for _, rank in prefix.limits(jobs)}
        keys = prefix.inventory()[-1] if args.replay else None
    assert len(ranks) == 22
    target = blocks.delivery(prefix.CASES[D(1)][0], D(1), WINDOWS)[0]
    print("Common modeled delivery target", round(target, 18))
    print("Raw control and hypothetical window seconds, setup per 64, extra, margin",
          RATE, args.rate, SETUP, args.extra_setup, MARGIN**2)
    for density in PREFIXES:
        control = schedule(density, WINDOWS, target, ranks, keys)
        proposal = schedule(density, EXTENDED, target, ranks, keys)
        if density == 1:
            old = max(baseline(density)[1])
            assert control.costs(RATE, SETUP, True)[0] == old
            assert round(old, 6) == D("95750.485438")
        thresholds(control, proposal, args.extra_setup, args.rate)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable sampling and cost checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        main()
