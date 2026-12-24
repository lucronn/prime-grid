"""Frozen top-tenth validation on new power-4 labels in the public grid."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from statistics import NormalDist
from time import process_time

import numpy as np

from gfn_family_four_axis import split_panels
from gfn_family_four_lines import random_control, summary
from gfn_family_four_sign_temporal import direct_screen
from gfn_family_four_transfer import member
from gfn_family_four_yield import certified, screen
from prime_thirteen_four_fresh_check import prove, verify_panel
from prime_thirteen_four_gaps import select_half
from prime_thirteen_four_pool_counts import SEED, features, fit, groups, ranking_keys, separate_check
from prime_thirteen_four_rank import PROVED, euler


SELECTION = 20261225017
ORDER = ("directions", "shuffled", "uniform")


def positives(z):
    return np.fromiter((v for v in memoryview(z) if euler(v, 2)), dtype="<u8")


def train_model(source, train, raw, kind):
    z = train[direct_screen(train, 2)]
    ids, group, size, parts = groups(source, z, kind, SEED)
    primes = positives(z)
    assert (len(z), len(primes)) == (514950, 46041)
    hit = member(z, primes)
    shuffled = np.empty_like(hit)
    for part in parts:
        shuffled[np.sort(part)] = hit[part]
    return fit(raw[:, ids], group, size, [hit, shuffled]), primes


def power(z, group, size, quota):
    rate = 1.781072417990198*16/(4*(2+4*np.log2(z.astype(float))))
    mean = np.bincount(group, weights=rate)/size
    expected = np.sum(quota*mean)
    variance = np.sum(quota*mean*(1-mean)*(size-quota)/size)
    normal = NormalDist()
    uplift = (normal.inv_cdf(.975)+normal.inv_cdf(.8))*np.sqrt(variance)/expected
    print("Null expected positives, selected expectation, SD, 80% detectable lift",
          rate.sum(), expected, np.sqrt(variance), uplift)


def prepare(path, *, ranks_only=False):
    start = process_time()
    with redirect_stdout(None):
        source, train, tests, rest = split_panels(path)
    keep = np.ones(len(source), dtype=bool)
    keep[::8] = False
    for rows in (train, rest):
        keep[source.searchsorted(rows)] = False
    fresh = source[keep]
    assert not member(tests[4], fresh).any()
    assert source[-1] < 2*int(source[0])  # Distinct products imply distinct odd parts.
    cuts = screen(fresh, 4)
    z = cuts[14][direct_screen(cuts[14], 4)]
    common = process_time()-start
    print("Fresh input and survivors at 11, 12, 14, 16 bits", len(fresh),
          *(len(x) for x in cuts.values()), len(z))
    print("Common preparation CPU", common)

    start = process_time()
    _, raw, kind = features(path)
    model, trained = train_model(source, train, raw, kind)
    training = process_time()-start
    print("Features and training CPU", training)
    old = rest[(source.searchsorted(rest) % 8 == 0) & ~member(rest, tests[4])]
    separate_check(source, old[direct_screen(old, 2)], raw, kind, model)
    assert sha256(np.sort(np.concatenate([trained, positives(rest)]))).hexdigest() == PROVED[2]

    start = process_time()
    ids, group, size, parts = groups(source, z, kind, SELECTION)
    quota = size//10
    common += process_time()-start
    scoring = {}
    masks = {}
    keys = {}
    for j, name in enumerate(ORDER):
        start = process_time()
        key = None
        if name != "uniform":
            key, = ranking_keys(raw[:, ids], model[j:j+1])
        masks[name] = select_half(parts, quota, group, key)
        scoring[name] = process_time()-start
        keys[name] = key
        print(name, "ranking CPU", scoring[name])
    print("Common CPU including tie priorities", common)
    power(z, group, size, quota)
    verify_panel(path, z, masks["directions"], keys["directions"], kind[ids])
    digest = sha256(z)
    print("Survivors SHA-256", digest.hexdigest())
    for name in ORDER:
        selected = sha256(z[masks[name]]).digest()
        digest.update(selected)
        print(name, "selection SHA-256", selected.hex())
    print("Combined freeze SHA-256", digest.hexdigest(), flush=True)
    assert digest.hexdigest() == "79d0a0d1f01c31e68bbef1040a87cf86baac2a9a5d4a7d2fb2e9c7ab8003a459"
    if ranks_only:
        rank = np.empty_like(group)
        for part in parts:
            ordered = part[np.argsort(keys["directions"][part], kind="stable")]
            rank[ordered] = np.arange(len(part))
        assert np.array_equal(rank < quota[group], masks["directions"])
        return z, rank, size[group]
    return z, group, size, quota, masks, common, training, scoring


def classify(z, masks):
    """Charge each rule for its share of one complete certification pass."""
    membership = sum(masks[name].astype(np.uint8) << j for j, name in enumerate(ORDER))
    hit = np.zeros(len(z), dtype=bool)
    cost = dict.fromkeys(ORDER, 0.0)
    for code in range(8):
        where = np.flatnonzero(membership == code)
        started = process_time()
        values = memoryview(z[where])
        labels = np.fromiter((certified(v, 4) for v in values), dtype=bool, count=len(where))
        elapsed = process_time()-started
        hit[where] = labels
        for j, name in enumerate(ORDER):
            if code & (1 << j):
                cost[name] += elapsed
        print("Membership, rows, proof CPU", code, len(where), elapsed, flush=True)
    return z[hit], cost


def compare(z, group, size, quota, masks, common, training, scoring, independent):
    if independent:
        verified, cost = prove(z), None
    else:
        verified, cost = classify(z, masks)
    digest = sha256(verified).hexdigest()
    print("Proved primes, SHA-256", len(verified), digest, flush=True)
    assert digest == "25d6f56da399270d47e7ce3372947a6cd50b14af2de354f83d434a79c51fc8ac"
    hit = member(z, verified)
    assert np.array_equal(z[hit], verified)
    hits = np.bincount(group[hit], minlength=len(size))
    exact = sum(Fraction(int(k)*int(h), int(m))
                for k, h, m in zip(quota, hits, size, strict=True))
    expected = hit*(quota/size)[group]
    assert abs(expected.sum()-float(exact)) < 1e-8
    variance = np.sum(quota*(hits/size)*(1-hits/size)*(size-quota)/np.maximum(1, size-1))
    blocks, region = np.unique(z >> 30, return_inverse=True)
    draws, boot = random_control(size, hits, quota, len(blocks), SELECTION+1)
    print("Matched, SD, simulated mean, simulated SD, blocks", float(exact), np.sqrt(variance),
          draws.mean(), draws.std(), len(blocks))
    counts = {}
    for name in ORDER:
        found = hit & masks[name]
        total = found.sum()
        counts[name] = total
        lift, low, high, tail = summary(region, boot, found, expected, draws >= total)
        saving = 1-1/lift
        print(name, "hits, losses, recall, lift, interval, tail, test saving", total, hit.sum()-total,
              total/hit.sum(), lift, low, high, tail, saving)
        if name == "directions":
            passes = saving >= .01 and low > 1 and tail < .025
            excess = found-expected
            omitted = excess.sum()-np.bincount(region, weights=excess)
            print("Omit one block, excess range", omitted.min(), omitted.max())
    print("Advance", bool(passes and counts["directions"] > max(counts["shuffled"], counts["uniform"])))
    if cost:
        baseline = (common+scoring["uniform"]+cost["uniform"])/counts["uniform"]
        for name in ORDER:
            cached = common+scoring[name]+cost[name]
            fresh = cached+(training if name != "uniform" else 0)
            print(name, "proof, cached, fresh CPU", cost[name], cached, fresh)
            print(name, "cached and fresh savings per prime",
                  1-cached/(counts[name]*baseline), 1-fresh/(counts[name]*baseline))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable list, proof and arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    parser.add_argument("--prove", choices=("lucas", "pocklington"))
    args = parser.parse_args()
    prepared = prepare(args.live)
    if args.prove:
        compare(*prepared, independent=args.prove == "pocklington")
