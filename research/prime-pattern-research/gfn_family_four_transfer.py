"""Test prime transfer between powers of exactly the same fourth-power base."""

from argparse import ArgumentParser
from hashlib import sha256
from math import sqrt
from pathlib import Path
from time import process_time

import numpy as np

from gfn_family_four_even import screen as target32
from gfn_family_four_yield import FROZEN, REFERENCE, labels, load, residue_table, screen
from prime_thirteen_four_rank import PROVED
from structure import primes_through


def digest(z):
    return sha256(np.ascontiguousarray(z, dtype="<u8")).hexdigest()


def member(values, pool):
    """Boolean membership in a sorted nonempty array, including values past its end."""
    positions = np.searchsorted(pool, values).clip(max=len(pool)-1)
    return pool[positions] == values


def deeper_four(z):
    keep = np.ones(len(z), dtype=bool)
    for q in primes_through(65535):
        if q >= 16384 and q % 32 == 1:
            keep &= residue_table(4, q)[z % q]
    return keep


def compare(z, pilot, outcome, deep, seed, *, deficit=False):
    assert np.all(~outcome | deep)
    assert z[0] > z[-1]//2 and np.all(z[1:] > z[:-1])
    # Distinct z in a range narrower than a factor two have distinct odd parts.
    low = (z & 127).astype(np.uint8)
    power = low & -low
    assert power.min() and power.max() == 64
    height = (z >> 30).astype(np.int64)
    keys, group = np.unique(128*height+power, return_inverse=True)
    size = np.bincount(group)
    quota = np.bincount(group[pilot], minlength=len(size))
    hits = np.bincount(group[outcome], minlength=len(size))
    passed = np.bincount(group[deep], minlength=len(size))
    both = np.bincount(group[pilot & outcome], minlength=len(size))
    expected = hits*quota/size
    variance = expected*(1-hits/size)*(size-quota)/np.maximum(size-1, 1)
    control = hits*np.minimum(quota, passed)/np.maximum(passed, 1)
    print("Panel, pilot, hits, intersection, strata", len(z), quota.sum(), hits.sum(),
          both.sum(), len(size))
    for name, mask in (("joint", np.ones(len(z), dtype=bool)), ("pilot", pilot),
                       ("outcome", outcome), ("both", pilot & outcome)):
        print(name, int(mask.sum()), digest(z[mask]))
    print("Pilot × outcome, positive first", int(both.sum()), int(quota.sum()-both.sum()),
          int(hits.sum()-both.sum()), int(len(z)-hits.sum()-quota.sum()+both.sum()))
    print("Uniform hits and SD, conditional lift, recall, misses",
          expected.sum(), sqrt(variance.sum()), both.sum()/expected.sum(),
          both.sum()/hits.sum(), hits.sum()-both.sum())
    print("Direct survivors, expected hits, unfilled quota, lift",
          passed.sum(), control.sum(), np.maximum(quota-passed, 0).sum(),
          control.sum()/expected.sum())

    rng = np.random.default_rng(seed)
    draws = np.zeros(19_999, dtype=np.int64)
    for n, successes, count in zip(size, hits, quota, strict=True):
        draws += rng.hypergeometric(successes, n-successes, count, size=len(draws))
    tail = draws <= both.sum() if deficit else draws >= both.sum()
    p = (1+int(np.count_nonzero(tail)))/(1+len(draws))
    assert abs(draws.mean()-expected.sum()) < 6*sqrt(variance.sum()/len(draws))
    bins, block = np.unique(keys//128, return_inverse=True)
    observed = np.bincount(block, weights=both)
    mean = np.bincount(block, weights=expected)
    samples = rng.integers(len(bins), size=(9999, len(bins)))
    ratio = observed[samples].sum(axis=1)/mean[samples].sum(axis=1)
    interval = np.quantile(ratio, (.025, .975))
    direction = "lower" if deficit else "upper"
    print(f"Shuffle mean, {direction} p, blocks, block interval",
          draws.mean(), p, len(bins), *interval)
    if deficit:
        print("Composite pilot relative yield and recall",
              (hits.sum()-both.sum())/(hits.sum()-expected.sum()), 1-both.sum()/hits.sum())


def run(path):
    start = process_time()
    initial = target32()
    live = load(path, "<u8", REFERENCE[40][2])
    assert len(live) == 4_093_353 and np.all(member(live, initial))
    print("Target 32 to 40 survival", len(live), len(initial), len(live)/len(initial))
    print("Census import and 32-bit reconstruction CPU", process_time()-start)

    start = process_time()
    eligible = screen(initial, 2)[14]
    print("Pilot screen CPU", process_time()-start)
    start = process_time()
    proven = labels(eligible, 2)
    print("Pilot proof CPU", process_time()-start)
    pilot40 = eligible[member(eligible, live)]
    prime40 = proven[member(proven, live)]
    assert digest(pilot40) == FROZEN[2][-1] and digest(prime40) == PROVED[2]
    print("40-bit survivors among pilot survivors and primes", len(pilot40), len(prime40))

    sampled = screen(live[::8], 4)[14]
    assert digest(sampled) == FROZEN[4][-1]
    prime4 = labels(sampled, 4)
    assert digest(prime4) == PROVED[4]
    joint = sampled[member(sampled, pilot40)]
    start = process_time()
    direct = deeper_four(joint)
    print("Direct 14 to 16 CPU", process_time()-start)
    print("Reduced fourth power")
    compare(joint, member(joint, prime40), member(joint, prime4), direct, 20261223810)

    print("Prize-size survival")
    alive = member(eligible, live)
    assert alive.sum() == len(pilot40)
    compare(eligible, member(eligible, proven), alive, alive, 20261223811)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable certificate and digest checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    run(parser.parse_args().live)
