"""Frozen six-bit Taylor predictor at three disjoint, fully certified GFN panels."""

from dataclasses import dataclass
from hashlib import sha256
from itertools import product
from math import comb, prod
from time import process_time_ns as clock

import numpy as np

from gfn_carry_fold import shift_one
from gfn_core_rank import REPS, certify, replay, select
from gfn_sign_ranking import screen
from structure import primes_through


SEED = 20261222701
SIDE = 32
BASIS = tuple(sum((comb(e, h) % 2) << (h-1) for h in range(1, 7)) for e in range(8))


@dataclass
class Panel:
    power: int
    parts: list
    cells: np.ndarray
    groups: np.ndarray
    sizes: np.ndarray
    codes: np.ndarray
    tie: np.ndarray
    deeper: np.ndarray
    setup: int
    feature: int
    extra: int


def code(parts, power):
    # Odd sign at a component w requires h = -2/V mod w, where a=1+Vh.
    v = 1 << (2*power)
    powers = [p**(power//2) for p in parts]
    odd = prod(powers)
    values = [0]
    for w in powers:
        complement = odd//w
        term = complement*((-2*pow(v*complement, -1, w)) % w)
        values.extend([(value+term) % odd for value in values])
    inverse = pow(odd, -1, 8)
    result = 0
    for h in values:
        index = (2*h*inverse-int(2*(1+v*h) > v*odd)) % 8
        result ^= BASIS[index]
    return result


def verify(parts, power):
    v = 1 << (2*power)
    widths = [v]+[p**(power//2) for p in parts]
    x = prod(widths)
    vector = 0
    for signs in product((-1, 1), repeat=3):
        a, modulus = 1, v
        for w, sign in zip(widths[1:], signs, strict=True):
            a += modulus*((sign-a)*pow(modulus, -1, w) % w)
            modulus *= w
        carry, remainder = divmod(a*a-1, x)
        assert 0 < a < x and not remainder
        vector ^= 1 << ((carry-int(2*a > x)) % (4*power))
    return (shift_one(vector) >> 1) & 63


def prepare(j):
    start = clock()
    power = 1 << j
    primes = primes_through(4096)
    seeds = sorted(primes[2:290], key=lambda p: sha256(f"taylor-axis-{p}".encode()).digest())
    first = 3*(j-2)*SIDE
    axes = [seeds[i:i+SIDE] for i in range(first, first+3*SIDE, SIDE)]
    assert len(set(sum(axes, []))) == 3*SIDE and max(seeds) < 2048
    rows = list(product(*axes))
    ds = np.array([prod(row) for row in rows], dtype="<u8")
    cuts = [p for p in primes if (p-1) % (2*power) == 0]
    keep = screen(ds, 4, j, [p for p in cuts if p < 2048])
    cells = np.flatnonzero(keep)
    parts = [rows[i] for i in cells]
    heights = [(16*prod(row))**power+1 for row in parts]
    bits = [n.bit_length() for n in heights]
    _, groups, sizes = np.unique(bits, return_inverse=True, return_counts=True)
    tie = np.random.default_rng(SEED+j).random(len(parts))
    common = clock()-start
    start = clock()
    deeper = screen(ds[keep], 4, j, [p for p in cuts if p >= 2048])
    extra = clock()-start
    start = clock()
    codes = np.array([code(row, power) for row in parts], dtype=np.uint8)
    feature = clock()-start
    assert all(verify(row, power) == value for row, value in zip(parts[:64], codes[:64], strict=True))
    print("L, initial, common, deeper, width, groups, codes", power, len(ds), len(cells),
          int(deeper.sum()), (min(bits), max(bits)), len(sizes), len(set(codes)))
    print("Common, extra, feature ms", *(round(t/1e6, 3) for t in (common, extra, feature)))
    return Panel(power, parts, cells, groups, sizes, codes, tie, deeper, common, feature, extra)


def labels(panel):
    flags = np.zeros(len(panel.parts), dtype=bool)
    costs = np.zeros((len(panel.parts), 2), dtype=np.int64)
    for i, parts in enumerate(panel.parts):
        start = clock()
        base = 16*prod(parts)
        witnesses = certify(base, panel.power, (2, 2, 2, 2)+parts)
        costs[i, 0] = clock()-start
        if witnesses is not None:
            start = clock()
            replay(base, panel.power, witnesses)
            costs[i, 1] = clock()-start
            flags[i] = True
    assert not np.any(flags & ~panel.deeper)
    print("Certified, first-64 code and label digests", int(flags.sum()),
          sha256(panel.codes[:64].tobytes()).hexdigest(), sha256(flags[:64].tobytes()).hexdigest())
    print("Panel test and replay ms", *(round(t/1e6, 3) for t in costs.sum(axis=0)))
    return flags, costs


def fit(panel, flags):
    hits = np.bincount(panel.groups, weights=flags, minlength=len(panel.sizes))
    residual = flags-hits[panel.groups]/panel.sizes[panel.groups]
    totals = np.bincount(panel.codes, weights=residual, minlength=64)
    counts = np.bincount(panel.codes, minlength=64)
    return totals/(counts+32)


def models(panel, flags):
    start = clock()
    table = fit(panel, flags)
    fee = clock()-start
    shuffled = flags.copy()
    rng = np.random.default_rng(SEED+10)
    for group in range(len(panel.sizes)):
        idx = np.flatnonzero(panel.groups == group)
        shuffled[idx] = rng.permutation(flags[idx])
    return table, fit(panel, shuffled), fit(panel, panel.codes & 1), fee


def order(panel, table=None, deeper=False):
    quota = panel.sizes//2
    if table is None:
        ranking = np.lexsort((panel.tie, panel.groups))
    else:
        ranking = np.lexsort((panel.tie, -table[panel.codes], panel.groups))
    if deeper:
        ranking = ranking[panel.deeper[ranking]]
    return select(ranking, panel.groups, quota)


def resample(panel, flags, selected, rng):
    # Resample each of the three axes, retaining the fixed selection at each cell.
    cells = panel.cells[flags]
    chosen = np.zeros(len(flags), dtype=bool)
    chosen[selected] = True
    baseline = ((panel.sizes//2)/panel.sizes)[panel.groups[flags]]
    ratios = []
    for _ in range(16):
        weights = np.ones((64, len(cells)), dtype=np.int32)
        for scale in (SIDE*SIDE, SIDE, 1):
            counts = rng.multinomial(SIDE, np.full(SIDE, 1/SIDE), size=64)
            weights *= counts[:, cells//scale % SIDE].astype(np.int32)
        ratios.extend((weights @ chosen[flags])/(weights @ baseline))
    return np.quantile(ratios, [.025, .975])


def evaluate(panel, tables):
    model, shuffled, plant, _ = tables
    arms = {}
    for name, table in (("Taylor", model), ("shuffle", shuffled), ("uniform", None), ("deeper", None)):
        start = clock()
        selected = order(panel, table, name == "deeper")
        fee = panel.setup+clock()-start
        if table is not None:
            fee += panel.feature
        if name == "deeper":
            fee += panel.extra
        arms[name] = selected, fee
    planted = panel.codes & 1
    check = order(panel, plant)
    best = np.minimum(panel.sizes//2, np.bincount(panel.groups, weights=planted)).sum()
    print("Planted hits and attainable", int(planted[check].sum()), int(best))
    assert planted[check].sum() == best
    flags, costs = labels(panel)
    totals = np.bincount(panel.groups[flags], minlength=len(panel.sizes))
    quota = panel.sizes//2
    expected = (totals*quota/panel.sizes).sum()
    print("Expected half-quota positives", round(expected, 6))
    hits = {}
    for name, (selected, fee) in arms.items():
        found = int(flags[selected].sum())
        hits[name] = found
        primary, replay_fee = costs[selected].sum(axis=0)
        discarded = costs.sum()-primary-replay_fee
        print(name, "slots, hits, misses, recall, lift, setup/test/replay/total/discarded ms",
              len(selected), found, int(flags.sum())-found, round(found/flags.sum(), 6),
              round(found/expected, 6), *(round(t/1e6, 3) for t in
              (fee, primary, replay_fee, fee+primary+replay_fee, discarded)))
    rng = np.random.default_rng(SEED+panel.power+20)
    null = rng.hypergeometric(totals, panel.sizes-totals, quota, size=(REPS, len(quota))).sum(axis=1)
    p = (1+np.count_nonzero(null >= hits["Taylor"]))/(REPS+1)
    ci = resample(panel, flags, arms["Taylor"][0], rng)
    passed = hits["Taylor"] >= max(1.10*expected, hits["deeper"]) and p < .025 and ci[0] > 1
    print("Shuffle p, axis interval, pass", p, ci, bool(passed))
    return passed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all panel, label and replay checks")
    train = prepare(2)
    flags, payments = labels(train)
    tables = models(train, flags)
    print("Training total ms", round((train.setup+train.feature+payments.sum()+tables[-1])/1e6, 3))
    gates = [evaluate(prepare(j), tables) for j in (3, 4)]
    print("Both held-out panels pass", all(gates))
