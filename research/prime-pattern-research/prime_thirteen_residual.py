"""Assess the frozen 13-cell ranking only where a released n=4 screen leaves a deficit."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from math import comb, sqrt
from pathlib import Path
from time import process_time

import numpy as np

from gfn_family_four_axis import split_panels
from gfn_family_four_factor_tail import DEFER, DENOMINATOR, prices
from gfn_family_four_sign_temporal import direct_screen
from gfn_family_four_tail_depth import residue_sieve
from gfn_family_four_yield import screen
from prime_thirteen_four_fresh import SELECTION, train_model
from prime_thirteen_four_fresh_bands import PRIMES
from prime_thirteen_four_gaps import select_half
from prime_thirteen_four_pool_counts import SEED, features, groups, ranking_keys
from prime_thirteen_four_rank import PROVED, euler


TIES = 20261224813
EXPECTED = {18: (172_513, 336, 1421), 19: (163_324, 30, 87)}


def uniform_law(sizes, positives, slots):
    """Exact distribution of prime losses under independent within-batch draws."""
    mean = variance = Fraction(0)
    oracle = 0
    counts = np.array([1], dtype=object)
    total = 1
    for size, hits, draws in zip(sizes, positives, slots, strict=True):
        m, h, k = int(size), int(hits), int(draws)
        assert 0 <= k <= m and 0 <= h <= m
        if k == 0:
            continue
        oracle += max(0, k-(m-h))
        mean += Fraction(k*h, m)
        if m > 1:
            variance += Fraction(k*h*(m-h)*(m-k), m*m*(m-1))
        weights = [comb(h, j)*comb(m-h, k-j) for j in range(min(k, h)+1)]
        assert sum(weights) == comb(m, k)
        counts = np.convolve(counts, np.array(weights, dtype=object))
        total *= comb(m, k)
    assert sum(counts) == total and np.flatnonzero(counts)[0] == oracle
    assert sum(j*w for j, w in enumerate(counts)) == mean*total
    assert sum(j*j*w for j, w in enumerate(counts)) == (variance+mean**2)*total
    return mean, variance, oracle, counts, total


def defer(z, batches, keys, priorities, active, quota, sizes, bits, expected=None):
    """The larger archived key means a lower predicted chance of primality."""
    group = batches[active]
    remaining = np.bincount(group, minlength=len(sizes))
    removed = sizes-remaining
    slots = np.maximum(0, quota-removed)
    pooled = max(0, quota.sum()-removed.sum())
    summary = len(active), np.count_nonzero(slots), slots.sum()
    if expected is not None:
        assert summary == expected and pooled == 0
    assert pooled <= slots.sum() and np.array_equal(np.minimum(quota, removed)+slots, quota)
    print("Bits, removed, pooled deficit, survivor count, short batches, residual slots",
          bits, removed.sum(), pooled, *summary)
    print("Maximum % of surviving tests avoided with perfect recall and free ranking",
          round(100*slots.sum()/len(active), 7))
    if not slots.any():
        return None

    tie = priorities[active]
    by_priority = np.lexsort((tie, group))
    parts = np.split(by_priority, remaining.cumsum()[:-1])
    choices = {}
    digest = sha256(z[active])
    for name, key in (("directions", -keys[0, active]), ("shuffled", -keys[1, active]),
                      ("uniform", np.zeros(len(active), dtype=np.int64))):
        selected = select_half(parts, slots, group, key)
        # Check the stable sorts with a single lexicographic ranking.
        order = np.lexsort((tie, key, group))
        rank = np.arange(len(active))-(remaining.cumsum()-remaining)[group[order]]
        assert np.array_equal(selected[order], rank < slots[group[order]])
        choices[name] = active[selected]
        digest.update(sha256(z[choices[name]]).digest())
    print("Frozen survivor and three omission digests combined", digest.hexdigest(), flush=True)
    return active, remaining, slots, choices


def second_panel(source, train, rest):
    """Rebuild the previously released panel disjoint from all earlier rows."""
    keep = np.ones(len(source), dtype=bool)
    keep[::8] = False
    for rows in (train, rest):
        keep[source.searchsorted(rows)] = False
    fresh = source[keep]
    assert len(fresh) == 2_551_970
    shallow = screen(fresh, 4)[14]
    assert len(shallow) == 1_111_112 and keep[source.searchsorted(shallow)].all()
    return shallow


def archived_scores(source, z, raw, kind, model, transfer):
    ids, group, size, parts = groups(source, z, kind, SELECTION if transfer else SEED+4)
    keys = ranking_keys(raw[:, ids], model)
    if transfer:
        archived = [select_half(parts, size//10, group, key) for key in (*keys, None)]
        digest = sha256(z)
        for mask in archived:
            assert mask.sum() == 96_962
            digest.update(sha256(z[mask]).digest())
        assert digest.hexdigest() == "79d0a0d1f01c31e68bbef1040a87cf86baac2a9a5d4a7d2fb2e9c7ab8003a459"
    else:
        archived = [select_half(parts, percent*size//100, group, keys[0]) for percent in (10, 90)]
        assert [mask.sum() for mask in archived] == [18_969, 173_995]
    return keys, archived


def freeze(path, transfer):
    """Recover the archived model on disjoint power-two rows and freeze each cutoff."""
    start = process_time()
    with redirect_stdout(None):
        source, train, tests, rest = split_panels(path)
        shallow = second_panel(source, train, rest) if transfer else tests[4]
    indices = source.searchsorted(shallow)
    assert np.all((indices % 8 != 0) == transfer)
    assert np.all(source.searchsorted(train) % 2 == 1) and source[-1] < 2*int(source[0])
    batches = prices(source)[indices]
    sizes = np.bincount(batches)
    quota = np.diff(sizes.cumsum()*DEFER//DENOMINATOR, prepend=0)
    assert len(sizes) == 1002 and sizes.min() > 0 and quota.sum() == len(shallow)*DEFER//DENOMINATOR
    survived = direct_screen(shallow, 4)
    z, batches = shallow[survived], batches[survived]
    if transfer:
        assert len(z) == 973_880
        assert sha256(z).hexdigest() == "3c6da104f39c79920bc654a530e5117e6213fe0e7228ee9cfa86a75a15b72a4e"
    else:
        assert len(shallow) == 220_990 and quota.sum() == 46_201
        assert sha256(z).hexdigest() == "37af309b92f95cdcc8192edf2fa914d33a17ca06b40b52aa78f5554512c7fbed"
    print("14-bit and 16-bit inventory, batches, omission target, preparation CPU",
          len(shallow), len(z), len(sizes), quota.sum(), process_time()-start)

    start = process_time()
    _, raw, kind = features(path)
    model, trained = train_model(source, train, raw, kind)
    keys, archived = archived_scores(source, z, raw, kind, model, transfer)
    print("Training positives, score reconstruction CPU", len(trained), process_time()-start)
    priorities = np.random.Generator(np.random.PCG64(TIES+int(transfer))).permutation(len(z))
    active = np.arange(len(z))
    panels = {}
    for bits in range(17, 19 if transfer else 20):
        start = process_time()
        keep, _ = residue_sieve(z[active], bits)
        active = active[keep]
        print("Screen bits, count, CPU", bits, len(active), process_time()-start)
        if bits == 18 and not transfer:
            assert sha256(z[active]).hexdigest() == "47f481720abef1ff0dd01b2d0bb44ee67a41be6b703ec061dee49f40fc9260ed"
        if bits in EXPECTED:
            start = process_time()
            expected = None if transfer else EXPECTED[bits]
            panel = defer(z, batches, keys, priorities, active, quota, sizes, bits, expected)
            if panel is not None:
                panels[bits] = panel
            print("Selection and checks CPU", process_time()-start)
    return z, batches, archived, panels


def evaluate(bits, panel, batches, positive, focus):
    active, remaining, slots, choices = panel
    assert positive[active].sum() == positive.sum()
    hits = np.bincount(batches[positive], minlength=len(remaining))
    mean, variance, oracle, counts, total = uniform_law(remaining, hits, slots)
    print("Bits, uniform mean, variance, SD, oracle prime losses", bits, float(mean),
          float(variance), sqrt(variance), oracle)
    losses = {}
    tails = {}
    for name, positions in choices.items():
        loss = int(positive[positions].sum())
        assert oracle <= loss < len(counts) and counts[loss] > 0
        losses[name] = loss
        tails[name] = Fraction(sum(counts[:loss+1]), total)
        print(name, "lost, retained, recall %, loss / uniform mean, exact lower tail",
              loss, positive.sum()-loss, 100*(1-loss/positive.sum()), float(loss/mean) if mean else None,
              float(tails[name]))
    with localcontext(prec=40):
        tail = tails["shuffled"]
        print("Shuffled lower tail, 40 significant digits", Decimal(tail.numerator)/tail.denominator)
    best_control = min(count for name, count in losses.items() if name != focus)
    promising = losses[focus] < best_control and tails[focus] < Fraction(1, 40)
    print(f"{focus} threshold, complete recall", promising, losses[focus] == 0)


def run(path, transfer=False):
    if not __debug__:
        raise RuntimeError("Enable archive and distribution checks")
    z, batches, archived, panels = freeze(path, transfer)
    if not panels:
        return
    start = process_time()
    positive = np.fromiter((euler(v, 4) for v in memoryview(z)), count=len(z), dtype=bool)
    primes = z[positive]
    assert len(primes) == (43_744 if transfer else 8713)
    assert sha256(primes).hexdigest() == (PRIMES if transfer else PROVED[4])
    expected = [4379, 4253, 4352] if transfer else [893, 7824]
    assert [positive[mask].sum() for mask in archived] == expected
    print("Recovered positives, SHA-256, CPU", len(primes), sha256(primes).hexdigest(), process_time()-start)
    for bits, panel in panels.items():
        evaluate(bits, panel, batches, positive, "shuffled" if transfer else "directions")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stock", type=Path, help="Released 40-bit live.bin inventory")
    parser.add_argument("--transfer", action="store_true", help="Check the shuffled fit on the second panel")
    args = parser.parse_args()
    run(args.stock, args.transfer)
