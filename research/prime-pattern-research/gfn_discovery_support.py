"""Train a pairwise small-divisor predictor and test it on two new GFN powers."""

from dataclasses import dataclass
from itertools import combinations
from math import prod
from time import process_time_ns as clock

from flint import fmpz
import numpy as np

from gfn_core_rank import certify, replay
from gfn_discovery_channels_labels import BLOCKS, SIDE, choose, evaluate
from gfn_shift_four import HIGH, LOW
from gfn_sign_ranking import screen
from gfn_symmetric_grid import digest
from structure import primes_through


PAIRS = tuple(combinations(range(15), 2))


@dataclass
class Panel:
    power: int
    cores: np.ndarray
    parts: list
    primes: frozenset
    common: np.ndarray
    setup: int


def eligible(cores, power, lower, upper):
    positions = [q for q in primes_through(upper) if lower < q and (q-1) % (2*power) == 0]
    return screen(cores, 4, power.bit_length()-1, positions)


def population(power, cutoff):
    start = clock()
    anchors = [p for p in primes_through(cutoff+25000) if p > cutoff][:BLOCKS*SIDE]
    partners = []
    for p in anchors[::SIDE]:
        first = (53_500_000_000+p-1)//p
        partners.extend([u for u in range(first, first+96) if u%3 and u%16][:SIDE])
    assert len(anchors) == len(partners) == len(set(partners)) == BLOCKS*SIDE
    assert min(anchors) > max(partners)
    components = [tuple(int(p) for p, count in fmpz(u).factor() for _ in range(count))
                  for u in partners]
    assert list(map(prod, components)) == partners
    primes = frozenset(anchors).union({2}, *components)
    assert all(fmpz(p).is_prime() for p in primes)
    left, right = (np.asarray(x, dtype=np.int64).reshape(BLOCKS, SIDE) for x in (anchors, partners))
    cores = (left[:, :, None]*right[:, None, :]).ravel()
    parts = [(2, 2, 2, 2, p, *row) for i, p in enumerate(anchors)
             for row in components[i//SIDE*SIDE:(i//SIDE+1)*SIDE]]
    assert LOW <= cores.min() and cores.max() <= HIGH
    bits = [((16*int(x))**power+1).bit_length() for x in (cores.min(), cores.max())]
    assert bits[0] == bits[1]
    common = eligible(cores, power, 0, 257)
    setup = clock()-start
    print("Panel, bits, raw, common, setup ms", power, bits[0], len(cores),
          common.sum(), round(setup/1e6, 3))
    return Panel(power, cores, parts, primes, common, setup), anchors+partners


def features(cores):
    # Only powers 1, 2, 4 and 8 divide the true two-part of these cores exactly.
    valuation = (cores%2 == 0)*1+(cores%4 == 0)+(cores%8 == 0)
    assert not np.any(cores%16 == 0)
    return [valuation, *odd_features(16*cores)]


def odd_features(bases):
    codes = []
    for r in primes_through(47)[1:]:
        x = bases % (r*r)
        code = np.zeros(len(x), dtype=np.int64)
        for position, term in enumerate((x, x-1, x+1, x*x+1), 1):
            hit = term%r == 0
            assert not code[hit].any()
            code[hit] = position+4*(term[hit] % (r*r) == 0)
        codes.append(code)
    assert len(codes) == 14
    return codes


def decisions(panel):
    flags = np.zeros(len(panel.cores), dtype=bool)
    costs = np.zeros((len(flags), 2), dtype=np.int64)
    for index in np.flatnonzero(panel.common).tolist():
        start = clock()
        base = int(panel.cores[index])*16
        proof = certify(base, panel.power, panel.parts[index])
        costs[index, 0] = clock()-start
        if proof is not None:
            start = clock()
            replay(base, panel.power, proof, primes=panel.primes)
            costs[index, 1] = clock()-start
            flags[index] = True
    print("Labels", panel.power, int(flags.sum()), digest(panel.cores[flags]))
    return flags, costs


def train(panel):
    start = clock()
    flags, costs = decisions(panel)
    codes = features(panel.cores[panel.common])
    positives = flags[panel.common]
    size, hits = len(positives), int(positives.sum())
    assert (size+128)*size*2**30 < 2**63
    tables = []
    for a, b in PAIRS:
        index = 9*codes[a]+codes[b]
        total = np.bincount(index, minlength=81)
        yes = np.bincount(index[positives], minlength=81)
        tables.append((2**30*(size*yes+128*hits))//(size*(total+128)))
    fee = panel.setup+clock()-start
    print("Train decisions, replay, all training ms", *(round(t/1e6, 3)
          for t in (*costs.sum(axis=0), fee)))
    return tables, fee


def freeze(panel, tables, training_fee):
    start = clock()
    cores = panel.cores
    strata = np.arange(len(cores))//(SIDE**2)
    priority = np.random.default_rng(20261221890+panel.power).random(len(cores))
    common_fee = panel.setup+clock()-start
    start = clock()
    codes = features(cores[panel.common])
    score = np.zeros(len(cores), dtype=np.int64)
    # The shared selector sorts lowest first.
    score[panel.common] = -sum(table[9*codes[a]+codes[b]]
                               for (a, b), table in zip(PAIRS, tables, strict=True))
    inference = clock()-start
    start = clock()
    deep = panel.common.copy()
    deep[panel.common] = eligible(cores[panel.common], panel.power, 257, 2048)
    extension = clock()-start
    start = clock()
    later = deep.copy()
    later[deep] = eligible(cores[deep], panel.power, 2048, 4096)
    extra = clock()-start
    print("Freeze", panel.power, deep.sum(), later.sum(), "inference and two extensions ms",
          *(round(t/1e6, 3) for t in (inference, extension, extra)))
    primary = choose(panel.common, deep, strata, priority, score, common_fee,
                     training_fee+inference, extension)
    residual = choose(deep, later, strata, priority, score, common_fee+extension,
                      training_fee+inference, extra)
    for policy in (primary, residual):
        assert len(policy.sizes) == BLOCKS
        assert all(len(p) == len(policy.picks["rank"]) for p in policy.picks.values())
        print("Frozen uniform, rank and direct", *(digest(cores[p]) for p in policy.picks.values()))
    return primary, residual, later


def compare(panel, primary, residual, later):
    flags, costs = decisions(panel)
    assert not np.any(flags & ~later)
    deep = np.zeros_like(flags)
    deep[residual.pool] = True
    selected = primary.picks["rank"]
    kept = selected[deep[selected]]
    deep_hits = np.bincount(np.flatnonzero(flags)//SIDE**2, minlength=BLOCKS)
    conditional = (deep_hits/residual.sizes)[kept//SIDE**2].sum()
    print("Initial rank also surviving, conditional expectation", len(kept), round(conditional, 6))
    for policy, seed in ((primary, 20261221910), (residual, 20261221930)):
        print("Stage", panel.power, "primary" if policy is primary else "deeper")
        evaluate(policy, flags, costs, np.random.default_rng(seed+panel.power))
        for name, picks in policy.picks.items():
            ms = (policy.fees[name]+costs[picks].sum())/1e6
            print("Total ms per proved prime", name, round(ms/flags[picks].sum(), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable label, split and arithmetic checks")
    panels, axes = zip(*(population(power, limit) for power, limit in
                         ((4, 262144), (8, 314572), (16, 393216))), strict=True)
    assert len(set().union(*axes)) == sum(map(len, axes))
    all_cores = np.concatenate([p.cores for p in panels])
    assert len(np.unique(all_cores)) == len(all_cores)
    model, fee = train(panels[0])
    policies = [freeze(panel, model, fee) for panel in panels[1:]]
    for panel, policy in zip(panels[1:], policies, strict=True):
        compare(panel, *policy)
