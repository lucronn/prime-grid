"""Blinded residue-coset scores on disjoint reduced fourth-power panels."""

from argparse import ArgumentParser
from hashlib import sha256
from math import gcd
from time import process_time

import gmpy2 as mp
import numpy as np

from gfn_core_rank import certify
from gfn_family_four_yield import residue_table
from structure import primes_through


START = {2: 1 << 19, 4: 1 << 20}
SELECTIONS = {
    2: "fcff65c18b4e69aac1e7b9cc8a94c2ac357940283603579d20ecc596719903b5",
    4: "578409b32555b8585612bf64a90b2037b1374a12282185c36329db9af568e183",
}
REPLICATIONS = {
    2: "db6a7b44037f983098683faba7002528e952c4a85e468e8bca208a3cb4060c3c",
    4: "7e11762ca12095e8e2211692ed1a0cd96ef3968a1bb480759d3719e437459879",
}
SIZE = 1 << 18
BLOCKS = 32
SCALE = 10**13
SMALL = primes_through(2200)
PRIMES = primes_through(1 << 14)


def digest(values):
    return sha256(values.astype("<u8", copy=False).tobytes()).hexdigest()


def screen(values, n, lo, hi):
    kept = np.ones(len(values), dtype=bool)
    for q in PRIMES:
        if lo < q <= hi and q % (8*n) == 1:
            kept &= residue_table(n, q)[values % q]
    return kept


def table(q, n, k):
    """Every member of a coset gets the same score, even at an actual root."""
    index = gcd(k, q-1)
    size = (q-1)//index
    bases = np.arange(q, dtype=np.int64)
    symbols = np.ones(q, dtype=np.int64)
    for digit in bin(size)[2:]:
        symbols = symbols*symbols % q
        if digit == "1":
            symbols = symbols*bases % q
    strikes = ~residue_table(n, q)
    counts = np.bincount(symbols[strikes], minlength=q)
    assert counts.sum() == 4*n and counts[0] == 0 and counts.max() < size
    assert np.all(np.bincount(symbols[1:])[symbols[1:]] == size)
    return np.rint(SCALE*np.log1p(-counts[symbols]/size)).astype(np.int64)


def sign_table(q, n):
    t = (q-1)//(8*n)
    sign = (-1)**t * pow(2, (q-1)//4, q) % q
    assert sign in (1, q-1)
    squares = np.arange(1, q, dtype=np.int64)
    compatible = np.zeros(q, dtype=bool)
    compatible[squares*squares % q] = True
    if sign != 1:
        compatible[1:] = ~compatible[1:]
    cost = int(np.rint(SCALE*np.log1p(-1/t)))
    return compatible*cost


def score(values, n, k, cut, sign_only):
    scores = np.zeros(len(values), dtype=np.int64)
    for q in PRIMES:
        if cut < q <= 8*cut and q % (8*n) == 1:
            weights = sign_table(q, n) if sign_only else table(q, n, k)
            scores += weights[values % q]
    return scores


def half(blocks, eligible, scores):
    keep = np.zeros(len(blocks), dtype=bool)
    for block in range(BLOCKS):
        ids = np.flatnonzero(eligible & (blocks == block))
        assert len(ids) > 1
        ranked = np.argsort(-scores[ids], kind="stable")
        keep[ids[ranked[:len(ids)//2]]] = True
    return keep


def plan(n, replicate):
    origin = START[n] << (2 if replicate else 0)
    length = SIZE*2 if replicate else SIZE
    seed = 20261224000+n+1000*replicate
    start = process_time()
    raw = np.array([z for z in range(origin+1, origin+length, 2)
                    if z % 3 and not mp.is_power(z)], dtype=np.int64)
    cut = 128*4*n
    values = raw[screen(raw, n, 0, cut)]
    blocks = (values-origin)//(length//BLOCKS)
    common = process_time()-start
    all_rows = np.ones(len(values), dtype=bool)
    start = process_time()
    deep = screen(values, n, cut, 8*cut)
    extra = process_time()-start
    masks = {}
    durations = {}
    for k in ((2,) if replicate else (2, 120)):
        start = process_time()
        scores = score(values, n, k, cut, replicate)
        elapsed = process_time()-start
        if replicate:
            assert np.array_equal(scores, score(values, n, k, cut, False))
        print("k, scoring seconds, range", k, round(elapsed, 6),
              scores.min()/SCALE, scores.max()/SCALE)
        for label, eligible in (("shallow", all_rows), ("deep", deep)):
            if replicate and label == "shallow":
                continue
            start = process_time()
            masks[label, k] = half(blocks, eligible, scores)
            durations[label, k] = elapsed + (process_time()-start)
    start = process_time()
    random = np.random.default_rng(seed+100)
    masks["deep", 0] = half(blocks, deep, random.random(len(values)))
    durations["deep", 0] = process_time()-start
    print("Panel, eligible, shallow, deep, common CPU s, extension CPU s",
          n, len(raw), len(values), deep.sum(), round(common, 6), round(extra, 6))
    frozen = sha256()
    for mask in (all_rows, deep, *masks.values()):
        frozen.update(bytes.fromhex(digest(values[mask])))
    expected = REPLICATIONS if replicate else SELECTIONS
    assert frozen.hexdigest() == expected[n]
    print("Frozen selections", frozen.hexdigest())
    return values, blocks, deep, masks, durations, common, extra, origin, length, seed


def prove(z, n):
    base = 4*z**4
    power = base**n
    if mp.powmod(3, power//2, power+1) != power:
        return False
    # Only the small, known input z enters the full predecessor certificate.
    parts = []
    for p in SMALL:
        if p*p > z:
            break
        while z % p == 0:
            parts.append(p)
            z //= p
    if z > 1:
        assert z < 2200**2
        parts.append(z)
    return certify(base, n, [2, 2]+parts*4) is not None


def report(blocks, eligible, selected, deep, labels, seed, primary):
    sizes = np.bincount(blocks[eligible])
    quota = np.bincount(blocks[selected], minlength=BLOCKS)
    successes = np.bincount(blocks[labels], minlength=BLOCKS)
    hits = np.bincount(blocks[selected & labels], minlength=BLOCKS)
    assert np.array_equal(quota, sizes//2)
    expected = successes*quota/sizes
    print("Selected, primes, expected, lift, recall, deep fraction",
          quota.sum(), hits.sum(), round(expected.sum(), 4),
          round(hits.sum()/expected.sum(), 6), round(hits.sum()/successes.sum(), 6),
          round(deep[selected].mean(), 6))
    if primary:
        rng = np.random.default_rng(seed)
        draws = rng.hypergeometric(successes, sizes-successes, quota, size=(16383, BLOCKS))
        p = (1+np.count_nonzero(draws.sum(axis=1) >= hits.sum()))/16384
        indices = rng.integers(BLOCKS, size=(16383, BLOCKS))
        ratios = hits[indices].sum(axis=1)/expected[indices].sum(axis=1)
        print("Randomization p, paired 95% interval", p, np.quantile(ratios, (.025, .975)))


def audit(n, frozen, replicate):
    from gfn_family_four_profile_check import verify

    values, blocks, deep, masks, durations, common, extra, origin, length, seed = frozen
    labels = np.zeros(len(values), dtype=bool)
    start = process_time()
    labels[deep] = [prove(int(z), n) for z in values[deep]]
    elapsed = process_time()-start
    print("Panel, proved, SHA256, CPU s", n, labels.sum(), digest(values[labels]), elapsed)
    verify(n, values, deep, labels, origin, origin+length)
    primary = 2 if replicate else 120
    for (level, k), selected in masks.items():
        print("Score panel, depth, k", n, level, k)
        eligible = deep if level == "deep" else np.ones(len(values), dtype=bool)
        report(blocks, eligible, selected, deep, labels, seed, (level, k) == ("deep", primary))
    for k in (0, primary):
        mask = masks["deep", k]
        start = process_time()
        measured = [prove(int(z), n) for z in values[mask]]
        proof = process_time()-start
        assert np.array_equal(measured, labels[mask])
        cpu = common+extra+durations["deep", k]+proof
        print("Policy k, proof CPU s, total CPU s, ms/prime", k, round(proof, 6),
              round(cpu, 6), round(1000*cpu/sum(measured), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--plan", action="store_true", help="Compute selections only")
    parser.add_argument("--replicate", action="store_true", help="Fresh quadratic sign panels")
    args = parser.parse_args()
    plans = {n: plan(n, args.replicate) for n in START}
    if not args.plan:
        for n, frozen in plans.items():
            audit(n, frozen, args.replicate)
