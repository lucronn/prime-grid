"""Rank previously proved small fourth-power targets by their best 13-row placement."""

from argparse import ArgumentParser
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from time import process_time

from gmpy2 import mpz, powmod
import numpy as np

from gfn_core_rank import select
from gfn_family_four_yield import FROZEN, REFERENCE, SAMPLES, labels, load, screen
from prime_thirteen_directions import STEP
from structure import primes_through


PRIMES = primes_through(719)
WIDTH = 1024
DRAWS = 19_999
PROVED = {
    2: "213ad1dc5cb105e52381e803eb4694e9f3e1b61e7b7e5a638788a80793d7cb39",
    4: "823c855942720397d35073eebec47683526cbd8cb50675c1415c03c17fe15740",
}
SELECTIONS = {
    2: {
        "uniform": "351410b268344eaf4f66e9b87558a46ebd1ea50774c0d912eb600d7e3700310f",
        "middle": "70c19bbd7af6854929eb8840c5ee913cf36f1379a8b4271cfae52494319bea07",
        "best": "1347d1d554fd5030bdf4f517b271ede4c2139b59e76a0927d5ba265d4875cc4d",
        "deep": "4503d51308d370744afe71bf124473226877b2d817e5f881bd8d47b1209f024b",
    },
    4: {
        "uniform": "2e5cc508513a417c3689c10112ceb3a5e20aef211e4c667ea5c255a3b1ba4a6d",
        "middle": "de6c7dd7877519939dbfb04b637b7e50bf6fecfc4d8440e43193fa7cce40c923",
        "best": "c0319e221eb82110bc01b2591e1987b796611b4a4f20b2803ff2b9b771f4b30a",
        "deep": "dd117a7c09e0fa93ffd23e1dca38b933f3d5f10de6c96f4d21dd8b60bbbf8432",
    },
}


def scores(z, n):
    # Bits 0..24 correspond to offsets -12..12. Clear the center in every window.
    live = np.full(len(z), (1 << 25)-1-(1 << 12), dtype=np.uint32)
    for q in PRIMES:
        if STEP % q == 0:
            continue
        strike = np.zeros(q, dtype=np.uint32)
        for k in range(-12, 13):
            strike[-k*STEP % q] |= 1 << (k+12)
        x = np.arange(q, dtype=np.int64)
        residue = (4*x**4 % q)**n % q
        lookup = strike[(residue+1) % q]
        live &= ~lookup[z % q]
    middle = np.bitwise_count((live >> 6) & 8191)
    best = middle.copy()
    for shift in range(13):
        if shift != 6:
            np.maximum(best, np.bitwise_count((live >> shift) & 8191), out=best)
    return live, middle, best


def audit(z, n, live, middle, best):
    modulus = prod(PRIMES)
    for i in range(0, len(z), 1024):
        m = (4*int(z[i])**4)**n+1
        good = [k != 0 and gcd(m+k*STEP, modulus) == 1 for k in range(-12, 13)]
        assert int(live[i]) == sum(1 << j for j, bit in enumerate(good) if bit)
        counts = [sum(good[j:j+13]) for j in range(13)]
        assert middle[i] == counts[6] and best[i] == max(counts)


def prepare(rows, n):
    start = process_time()
    panels = screen(rows, n)
    assert [sha256(x).hexdigest() for x in panels.values()] == FROZEN[n]
    z, deep = panels[12], panels[14]
    groups = np.arange(len(z))//WIDTH
    sizes = np.bincount(groups)
    quota = sizes//4
    deep_index = z.searchsorted(deep)
    assert np.array_equal(z[deep_index], deep)
    priority = np.random.default_rng(2026122370+n).random(len(z))
    print("Power, pool, groups, quota, preparation CPU", n, len(z), len(sizes), quota.sum(),
          process_time()-start)
    start = process_time()
    live, middle, best = scores(z, n)
    print("Feature CPU", process_time()-start)
    audit(z, n, live, middle, best)
    print("Best score frequencies", np.bincount(best).tolist())
    print("Middle score frequencies", np.bincount(middle).tolist())
    print("Best scores digest", sha256(best).hexdigest())
    picks = {}
    for name, feature in (("uniform", None), ("middle", middle), ("best", best), ("deep", None)):
        start = process_time()
        indices = deep_index if name == "deep" else np.arange(len(z))
        keys = [priority[indices]]
        if feature is not None:
            keys.append(12-feature[indices])
        keys.append(groups[indices])
        order = indices[np.lexsort(keys)]
        chosen = np.sort(select(order, groups, quota))
        assert np.array_equal(np.bincount(groups[chosen], minlength=len(sizes)), quota)
        picks[name] = chosen
        digest = sha256(z[chosen]).hexdigest()
        assert digest == SELECTIONS[n][name]
        print(name, digest, "ranking CPU", process_time()-start)
    return z, deep, sizes, picks, best


def euler(z, n):
    m = (4*mpz(z)**4)**n
    return powmod(3, m//2, m+1) == m


def results(n, z, deep, sizes, picks, best):
    start = process_time()
    passed = np.fromiter((x for x in memoryview(deep) if euler(x, n)), dtype="<u8")
    if sha256(passed).hexdigest() != PROVED[n]:
        passed = labels(deep, n)
    assert sha256(passed).hexdigest() == PROVED[n]
    hit = np.zeros(len(z), dtype=bool)
    hit[z.searchsorted(passed)] = True
    assert np.array_equal(z[hit], passed)
    print("Power, labels, CPU", n, len(passed), process_time()-start)
    print("Prime counts at each best score", np.bincount(best[hit], minlength=13).tolist())
    positives = np.add.reduceat(hit, np.arange(0, len(z), WIDTH), dtype=np.int64)
    quotas = sizes//4
    expected = positives*quotas/sizes
    print("Expected", expected.sum())
    observed = {}
    for name, chosen in picks.items():
        counts = np.bincount(chosen[hit[chosen]]//WIDTH, minlength=len(sizes))
        observed[name] = counts
        print(name, "hits, misses, recall, lift", counts.sum(), len(passed)-counts.sum(),
              counts.sum()/len(passed), counts.sum()/expected.sum())
    ranked = observed["best"]
    null = np.random.default_rng(2026122380+n)
    bootstrap = np.random.default_rng(2026122390+n)
    ratios = []
    tail = 0
    for offset in range(0, DRAWS, 512):
        shape = (min(DRAWS-offset, 512), len(sizes))
        shuffled = null.hypergeometric(positives, sizes-positives, quotas, size=shape)
        tail += np.count_nonzero(shuffled.sum(axis=1) >= ranked.sum())
        idx = bootstrap.integers(0, len(sizes), size=shape)
        ratios.extend(ranked[idx].sum(axis=1)/expected[idx].sum(axis=1))
    low, high = np.quantile(ratios, [.025, .975])
    prob = (tail+1)/(DRAWS+1)
    success = (ranked.sum() >= 1.05*expected.sum() and low > 1 and prob < .025
               and ranked.sum() > max(observed["middle"].sum(), observed["deep"].sum()))
    print("Tail count, p, bootstrap, criterion", tail, prob, low, high, bool(success))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    parser.add_argument("--labels", action="store_true")
    args = parser.parse_args()
    source = load(args.live, "<u8", REFERENCE[40][2])
    panels = {n: prepare(source[::step], n) for n, step in SAMPLES.items()}
    if args.labels:
        for n, data in panels.items():
            results(n, *data)
