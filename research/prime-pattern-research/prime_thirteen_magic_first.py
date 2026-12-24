"""Use the first strikes on the other twelve line positions to select a center."""

from argparse import ArgumentParser
from hashlib import sha256
from math import gcd, lcm
from time import process_time_ns as clock

import gmpy2 as g
import numpy as np

from prime_thirteen_magic_lift import BASE, CENTER, FIRST, ROWS, STEP, divisor, primes_through


PANELS = {55: (BASE, 4, 1), 58: (999_983, 5, 262_145), 77: (BASE, 7, 524_289)}
FROZEN = {
    55: "017a7c143451e378546733a8b48159e9cea53ab9ad9c9387d7a8910af95e3a89",
    58: "4ee41f48753174da0e7523032353b8aa2a19e40e683f59ade9702c2e79f56532",
    77: "43005f9f2c93b260b0182357dfd634a42e2510147a62f3ed32ca4b331a5823bf",
}
BLOCKS = 128
WIDTH = 1024
QUOTA = WIDTH // 4
COUNT = BLOCKS * WIDTH
REPLICATES = 19_999
PRIMES = [p for p in primes_through(97) if p > 13]
LINE = [FIRST + i*STEP for i in ROWS]
POLICIES = ("uniform", "rank", "shuffled", "direct", "combined")


def digest(values, dtype="<u8"):
    return sha256(np.asarray(values, dtype=dtype).tobytes()).hexdigest()


def coefficients(digits):
    base, exponent, start = PANELS[digits]
    assert divisor(base) is None
    f = base**exponent
    wheel = lcm(STEP, 10**8)
    inverse = pow(f, -1, wheel)
    unit = 10**(digits-8)
    slope = (1 + unit//(f*wheel))*wheel + inverse
    step = f*wheel
    constants = {n: 1 + f*(slope*n-inverse+wheel*start) for n in LINE}
    for n, low in constants.items():
        high = low + (COUNT-1)*step
        assert n*unit < low < high < (n+1)*unit and high < f*f
        assert low % wheel == n % wheel and gcd(n, wheel) == 1
    assert all(f*slope % p and step % p and len({n % p for n in LINE}) == 13 for p in PRIMES)
    return constants, step


def least_mask(constants, step):
    """Sieve each neighbor at its first hit. No center value enters the score."""
    mask = np.zeros(COUNT, dtype=np.uint32)
    for seed, first in constants.items():
        if seed == CENTER:
            continue
        hits = np.zeros_like(mask)
        for i in reversed(range(len(PRIMES))):
            p = PRIMES[i]
            residue = -first*pow(step, -1, p) % p
            hits[residue::p] = 1 << i
        assert not (hits & mask).any()
        mask |= hits
    return mask


def survival(mask):
    alive, top, bottom = 12, 1, 1
    for i, p in enumerate(PRIMES):
        if mask & (1 << i):
            alive -= 1
        else:
            top *= p-alive-1
            bottom *= p-alive
    assert alive >= 0
    return 10**9 * top // bottom


def priorities(digits):
    rng = np.random.default_rng(20261224500 + digits)
    order, shuffled = np.empty((2, BLOCKS, WIDTH), dtype=np.int64)
    for block in range(BLOCKS):
        order[block] = rng.permutation(WIDTH)
        shuffled[block] = block*WIDTH + rng.permutation(WIDTH)
    return order, shuffled.ravel()


def prepare(digits):
    started = clock()
    constants, step = coefficients(digits)
    priority, shuffled = priorities(digits)
    setup = clock() - started
    started = clock()
    mask = least_mask(constants, step)
    read = clock() - started
    started = clock()
    keys, indices = np.unique(mask, return_inverse=True)
    score = np.array([survival(k) for k in keys.tolist()], dtype=np.int64)[indices]
    ranking = clock() - started
    started = clock()
    center = constants[CENTER]
    deep = np.ones(COUNT, dtype=bool)
    for p in PRIMES:
        deep[-center*pow(step, -1, p) % p::p] = False
    assert deep.reshape(BLOCKS, WIDTH).sum(axis=1).min() >= QUOTA
    screen = clock() - started

    selected, fees = {}, {}
    start = PANELS[digits][2]
    hashes = [digest(mask, "<u4"), digest(score, "<u4"), digest(np.flatnonzero(deep)+start)]
    print("Digits, masks, direct survivors", digits, len(keys), deep.sum())
    print("Mask, score, direct pool", *hashes)
    for name in POLICIES:
        ranked = name in ("rank", "shuffled", "combined")
        direct = name in ("direct", "combined")
        began = clock()
        values = score[shuffled] if name == "shuffled" else score
        order = priority.copy()
        if ranked:
            order -= WIDTH*values.reshape(BLOCKS, WIDTH)
        if direct:
            order.ravel()[~deep] = WIDTH
        offsets = np.argpartition(order, QUOTA-1, axis=1)[:, :QUOTA]
        take = (offsets + np.arange(BLOCKS)[:, None]*WIDTH).ravel()
        fees[name] = setup + (read+ranking if ranked else 0) + (screen if direct else 0) + clock()-began
        assert len(np.unique(take)) == QUOTA*BLOCKS and (not direct or deep[take].all())
        selected[name] = take
        hashes.append(digest(np.sort(take)+start))
        print(name, hashes[-1])
    token = sha256(b"".join(bytes.fromhex(h) for h in hashes)).hexdigest()
    print("Freeze", digits, token)
    print("Setup, read, likelihood table, direct ms", setup/1e6, read/1e6, ranking/1e6, screen/1e6)
    if digits in FROZEN:
        assert FROZEN[digits] == token
    return center, step, selected, deep, fees, read


def certify(n, prime):
    """A full prime power exceeding sqrt(n) was checked at the panel endpoints."""
    exponent = (n-1)//prime
    for base in (2, 3, 5, 7, 11, 13):
        residue = g.powmod(base, exponent, n)
        if g.powmod(residue, prime, n) != 1:
            return None
        if residue != 1:
            return base if g.gcd(residue-1, n) == 1 else None
    raise ArithmeticError("unresolved Pocklington witness")


def labels(digits, center, step):
    prime, _, start = PANELS[digits]
    flags = np.zeros(COUNT, dtype=bool)
    ns = np.zeros((COUNT, 2), dtype=np.int64)
    for i in range(COUNT):
        began = clock()
        number = center + i*step
        proof = certify(g.mpz(number), prime)
        ns[i, 0] = clock()-began
        if proof is not None:
            began = clock()
            assert pow(proof, number-1, number) == 1
            assert gcd(pow(proof, (number-1)//prime, number)-1, number) == 1
            ns[i, 1] = clock()-began
            flags[i] = True
    print("Proved", digits, flags.sum(), digest(np.flatnonzero(flags)+start))
    return flags, ns


def inference(counts, sizes, hits, seed):
    expected = counts*QUOTA/sizes
    ratio = hits.sum()/expected.sum()
    rng = np.random.default_rng(seed)
    chunks = [min(512, REPLICATES-i) for i in range(0, REPLICATES, 512)]
    tail = 1
    for n in chunks:
        null = rng.hypergeometric(counts, sizes-counts, QUOTA, size=(n, BLOCKS))
        tail += np.count_nonzero(null.sum(axis=1) >= hits.sum())
    probability = tail/(REPLICATES+1)
    draws = []
    for n in chunks:
        sample = rng.integers(BLOCKS, size=(n, BLOCKS))
        draws.extend(hits[sample].sum(axis=1)/expected[sample].sum(axis=1))
    lower, upper = np.quantile(draws, (.025, .975))
    print("Mean, ratio, upper tail, block CI", expected.sum(), ratio, probability, lower, upper)
    return ratio >= 1.05 and probability < .025 and lower > 1


def evaluate(digits, panel):
    center, step, selected, deep, fees, read = panel
    flags, costs = labels(digits, center, step)
    assert deep[flags].all()
    by_block, price = {}, {}
    print("Full label and positive replay ms", *(costs.sum(axis=0)/1e6))
    for name, take in selected.items():
        by_block[name] = flags[take].reshape(BLOCKS, QUOTA).sum(axis=1)
        wins = by_block[name].sum()
        decision, replay = costs[take].sum(axis=0)
        total = fees[name] + decision + replay
        reuse = read if name in ("rank", "shuffled", "combined") else 0
        price[name] = total / wins
        print(name, "hits, missed, recall", wins, flags.sum()-wins, wins/flags.sum(),
              "ms setup, decisions, replay, total/hit, with reuse/hit",
              *(round(t/1e6, 6) for t in (fees[name], decision, replay, price[name], (total-reuse)/wins)))
    counts = flags.reshape(BLOCKS, WIDTH).sum(axis=1)
    signal = inference(counts, np.full(BLOCKS, WIDTH), by_block["rank"], 20261224600+digits)
    signal = signal and by_block["rank"].sum() > by_block["shuffled"].sum()
    after = inference(counts, deep.reshape(BLOCKS, WIDTH).sum(axis=1),
                      by_block["combined"], 20261224700+digits)
    print("Predictive, incremental, cheaper", bool(signal), bool(after), price["combined"] < price["direct"])
    return signal


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--labels", action="store_true")
    args = cli.parse_args()
    panels = {digits: prepare(digits) for digits in PANELS}
    if args.labels:
        assert FROZEN.keys() == PANELS.keys()
        passed = [evaluate(d, panels[d]) for d in (55, 58)]
        if all(passed):
            evaluate(77, panels[77])
