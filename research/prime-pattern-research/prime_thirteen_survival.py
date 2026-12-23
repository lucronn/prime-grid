"""Test the original output-neighbor score on two fully decidable GFN populations."""

from argparse import ArgumentParser
from hashlib import sha256
from time import process_time_ns as clock

import numpy as np

from gfn_core_rank import certify, replay
from gfn_discovery_channels_labels import choose
from gfn_sign_ranking import screen
from gfn_symmetric_grid import digest
from prime_thirteen_center import fermat_scores
from prime_thirteen_exponents import segment
from structure import primes_through


PANELS = ((8, 49_000_000, 51_322_423, 213), (16, 92_000_000, 94_407_283, 440))
FOLLOWUP = ((8, 40_000_000, 42_298_687, 211), (8, 44_000_000, 46_308_419, 212),
            (8, 52_000_000, 54_334_151, 214), (8, 57_000_000, 59_344_067, 215))
BLOCKS = 128
WIDTH = 1024
REPLICATES = 19_999


def prepare(power, lower, upper, bits, *, followup):
    start = clock()
    x = np.flatnonzero(segment(lower+1, upper+1)) + lower+1
    assert len(x) == BLOCKS*WIDTH and x[-1] == upper
    assert all(((2*p)**power+1).bit_length() == bits for p in (lower, upper))
    assert (2*(lower+1))**power - (2*lower)**power > 12*30_030
    n = power.bit_length()-1
    primes = [q for q in primes_through(8192 if followup else 4096) if (q-1) % (2*power) == 0]
    generation = clock()-start
    start = clock()
    eligible = screen(x, 1, n, [q for q in primes if q <= 719])
    strata = np.arange(len(x))//WIDTH
    seed = 202612231830+bits if followup else 202612231810+power
    priority = np.random.default_rng(seed).random(len(x))
    setup = clock()-start
    print("Power, bits, raw", power, bits, len(x), digest(x))
    print("Generation, screening with priorities ms", generation/1e6, setup/1e6)
    policies = {}
    bands = [(719, 4096), (4096, 8192)] if followup else [(719, 4096)]
    for cutoff, limit in bands:
        start = clock()
        score = np.zeros(len(x), dtype=np.int16)
        score[eligible] = fermat_scores(2*x[eligible], n)
        order = -score
        feature = clock()-start
        start = clock()
        deep = eligible.copy()
        band = [q for q in primes if cutoff < q <= limit]
        deep[eligible] = screen(x[eligible], 1, n, band)
        extension = clock()-start
        policy = choose(eligible, deep, strata, priority, order, generation+setup, feature, extension)
        assert len(policy.sizes) == BLOCKS
        assert all(len(picks) == (policy.sizes//4).sum() for picks in policy.picks.values())
        print("Cut, common, deep, score and extension ms", cutoff, eligible.sum(), deep.sum(),
              feature/1e6, extension/1e6)
        print("Scores", sha256(score[eligible].astype('u1').tobytes()).hexdigest())
        print("common", digest(x[eligible]))
        print("deep", digest(x[deep]))
        for name, picks in policy.picks.items():
            print(name, digest(x[np.sort(picks)]))
        policies[cutoff] = policy, deep
        setup += extension
        eligible = deep
    return power, x, policies


def label_survivors(power, x, pool):
    flags = np.zeros(len(x), dtype=bool)
    costs = np.zeros((len(x), 2), dtype=np.int64)
    for index in pool.tolist():
        p = int(x[index])
        start = clock()
        proof = certify(2*p, power, (2, p))
        costs[index, 0] = clock()-start
        if proof is not None:
            start = clock()
            replay(2*p, power, proof, primes=(2, p))
            costs[index, 1] = clock()-start
            flags[index] = True
    print("Power, all primes, digest", power, flags.sum(), digest(x[flags]))
    return flags, costs


def label(power, x, policies):
    initial, _ = policies[719]
    flags, costs = label_survivors(power, x, initial.pool)
    assert all(np.all(~flags | deep) for _, deep in policies.values())
    return flags, costs


def evaluate(policy, deep, flags, costs):
    positives = flags.reshape(BLOCKS, WIDTH).sum(axis=1)
    sizes = policy.sizes
    quota = sizes//4
    expected = positives*quota/sizes
    print("Slots, expected hits, deep expected", quota.sum(), expected.sum(),
          (positives*quota/deep.reshape(BLOCKS, WIDTH).sum(axis=1)).sum())
    hits, price = {}, {}
    for name, picks in policy.picks.items():
        hits[name] = np.bincount(picks[flags[picks]]//WIDTH, minlength=BLOCKS)
        kept = hits[name].sum()
        decision, proof = costs[picks].sum(axis=0)
        total = policy.fees[name]+decision+proof
        price[name] = total / kept
        print(name, "hits, missed, recall, lift, occupied blocks", kept, flags.sum()-kept,
              kept/flags.sum(), kept/expected.sum(), np.count_nonzero(hits[name]))
        print("Setup, decisions, proof replay, total, per prime, unselected labels ms",
              *[round(t/1e6, 4) for t in (policy.fees[name], decision, proof, total,
                                        price[name], costs.sum()-decision-proof)])

    return positives, sizes, hits, price


def compare(panels, seed):
    positives = np.concatenate([data[0] for data in panels])
    sizes = np.concatenate([data[1] for data in panels])
    hits = {name: np.concatenate([data[2][name] for data in panels])
            for name in ("uniform", "rank", "direct")}
    quota = sizes//4
    expected = positives*quota/sizes
    ranked = hits["rank"]
    rng = np.random.default_rng(seed)
    chunks = [min(512, REPLICATES-i) for i in range(0, REPLICATES, 512)]
    tail = 0
    for count in chunks:
        null = rng.hypergeometric(positives, sizes-positives, quota, size=(count, len(sizes)))
        tail += np.count_nonzero(null.sum(axis=1) >= ranked.sum())
    p = (1+tail)/(REPLICATES+1)
    ratios = []
    for count in chunks:
        sample = rng.integers(0, len(sizes), size=(count, len(sizes)))
        ratios.extend(ranked[sample].sum(axis=1)/expected[sample].sum(axis=1))
    low, high = np.quantile(ratios, [.025, .975])
    passes = ranked.sum() >= 1.05*expected.sum() and p < .025 and low > 1
    price = {name: sum(data[3][name]*data[2][name].sum() for data in panels)/values.sum()
             for name, values in hits.items()}
    schedule = (passes and ranked.sum() >= hits["direct"].sum()
                and price["rank"] < min(price["direct"], price["uniform"]))
    print("Pooled quota, primes, expected, uniform, rank, direct, lift", quota.sum(), positives.sum(),
          expected.sum(), *(v.sum() for v in hits.values()), ranked.sum()/expected.sum())
    print("Per prime ms", *[v/1e6 for v in price.values()])
    print("Shuffle tail, 95% whole-block interval, evidence, schedule", p, low, high,
          bool(passes), bool(schedule))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable certificate and population checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--labels", action="store_true")
    parser.add_argument("--followup", action="store_true")
    args = parser.parse_args()
    panels = FOLLOWUP if args.followup else PANELS
    prepared = [prepare(*panel, followup=args.followup) for panel in panels]
    if args.labels:
        results = {}
        for power, x, policies in prepared:
            flags, costs = label(power, x, policies)
            for cutoff, (policy, deep) in policies.items():
                print("Evaluation at", x[0], cutoff)
                outcome = evaluate(policy, deep, flags, costs)
                seed = 202612231840+cutoff if args.followup else 202612231820+power
                results.setdefault(seed, []).append(outcome)
        for seed, samples in results.items():
            print("Summary seed", seed)
            compare(samples, seed)
