"""Check phase overlap inflation in complete wheel classes and short prime panels."""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from math import ceil, exp, gcd, lcm, log, log1p, prod
from time import process_time

from gmpy2 import iroot, powmod
import numpy as np

from gfn_quadratic_panel import select
from structure import primes_through


WIDTH = 2048
WINDOW = 8
PANELS = ((48, 18, 1), (154, 19, 1), (260, 20, 4))
SMALL = [p for p in primes_through(31) if p > 2]
LATER = [p for p in primes_through(257) if p > 31]
FROZEN = {
    48: "922079b1a2c220d0a78ba89529f71fd139d89cdd559d90e2e1c673dd617ff464",
    154: "16df3bfc4ede732994a401d5b1d809dedcff992e11042630b345537b23f30ba9",
    260: "b02c626ac8a4e23a65a7e78564d3ef38d2bb05668b73e8c5b80335ba1c8b7b53",
}


@dataclass
class Panel:
    n0: int
    coefficients: list
    early: np.ndarray
    deep: np.ndarray
    choices: dict
    costs: dict
    rng: np.random.Generator


def sieve(values, d, n0, primes):
    keep = np.ones((WINDOW, WIDTH), dtype=bool)
    for q in primes:
        residues = ((values % q)**d) % q
        powers = [pow(2, n0+12*j, q) for j in range(WINDOW)]
        keep &= np.multiply.outer(powers, residues) % q != q-1
    return keep


def cycle(n0, q):
    """Successive k residues for which k*2**n = -1 modulo q."""
    step = pow(2, -12, q)
    k = -pow(2, -n0, q) % q
    positions = {}
    while k not in positions:
        positions[k] = len(positions)
        k = k*step % q
    assert positions[k] == 0 and (q-1) % len(positions) == 0
    return positions


def phase_masks(period, stride):
    assert period % stride == 0
    first = ((1 << period)-1)//((1 << stride)-1)
    return [first << i for i in range(stride)]


def profiles(coefficients, n0):
    small = {p: cycle(n0, p) for p in SMALL}
    period = lcm(*(len(z) for z in small.values()))
    assert period == 2310
    wheel = [(1 << period)-1]*WIDTH
    for p, z in small.items():
        phases = phase_masks(period, len(z))
        for col, k in enumerate(coefficients):
            j = z.get(k % p)
            if j is not None:
                wheel[col] &= ~phases[j]
    populations = [mask.bit_count() for mask in wheel]
    conditional = np.ones(WIDTH)
    independent = np.ones(WIDTH)
    later = {}
    for q in LATER:
        z = cycle(n0, q)
        later[q] = z
        e = len(z)
        g = gcd(period, e)
        phases = phase_masks(period, g)
        for col, k in enumerate(coefficients):
            j = z.get(k % q)
            if j is None or not populations[col]:
                continue
            covered = (wheel[col] & phases[j % g]).bit_count()
            conditional[col] *= 1 - covered*g/(e*populations[col])
            independent[col] *= 1 - 1/e
    return conditional.round(13), independent.round(13), wheel, later


def verify(panel, wheel, later, conditional):
    early_product, later_product = prod(SMALL), prod(LATER)
    for col, k in enumerate(panel.coefficients):
        for j in range(WINDOW):
            n = (k << (panel.n0+12*j))+1
            keep = gcd(n, early_product) == 1
            assert keep == panel.early[j, col] == bool(wheel[col] & (1 << j))
            assert (keep and gcd(n, later_product) == 1) == panel.deep[j, col]
    checked = 0
    for col in np.flatnonzero(panel.early.any(axis=0))[:4]:
        k = panel.coefficients[col]
        eligible = [gcd(k*pow(2, panel.n0+12*j, early_product)+1, early_product) == 1
                    for j in range(2310)]
        assert all(bool(wheel[col] & (1 << j)) == ok for j, ok in enumerate(eligible))
        factors = []
        for q, z in later.items():
            e = len(z)
            strikes = [j for j in range(e) if (k*pow(2, panel.n0+12*j, q)+1) % q == 0]
            assert strikes == ([z[k % q]] if k % q in z else [])
            if strikes:
                # Direct over joint periods, visiting only the later strike progression.
                actual = sum(eligible[j % 2310] for j in range(strikes[0], lcm(e, 2310), e))
                g = gcd(2310, e)
                assert actual == (wheel[col] & phase_masks(2310, g)[strikes[0] % g]).bit_count()
                factors.append(1-actual/(sum(eligible)*(lcm(e, 2310)//2310)))
            checked += 1
        assert abs(conditional[col]-prod(factors)) < 1e-12
    return checked


def prepare(n0, b, d):
    started = process_time()
    rng = np.random.default_rng(20261221111 + n0)
    values = 6*((1 << b)+np.arange(WIDTH))+1
    coefficients = [int(t)**d for t in values]
    assert all(k % 6 == 1 and k < 1 << n0 for k in coefficients)
    early = sieve(values, d, n0, SMALL)
    ties = rng.random(early.shape)
    quota = early.sum(axis=1)//4
    costs = {"setup": process_time()-started}
    started = process_time()
    conditional, independent, wheel, later = profiles(coefficients, n0)
    costs["features"] = process_time()-started
    started = process_time()
    deep = early & sieve(values, d, n0, LATER)
    costs["direct"] = process_time()-started
    assert np.all(deep.sum(axis=1) >= quota)
    choices = {}
    for name, pool, score in (("overlap", early, conditional), ("independent", early, independent),
                              ("random", early, np.zeros(WIDTH)), ("sieve", deep, np.zeros(WIDTH)),
                              ("residual", deep, conditional)):
        started = process_time()
        counts = pool.sum(axis=1)//4 if name == "residual" else quota
        choices[name] = select(pool, counts, ties, score)
        costs[name] = process_time()-started
    panel = Panel(n0, coefficients, early, deep, choices, costs, rng)
    started = process_time()
    checks = verify(panel, wheel, later, conditional)
    assert not any(iroot(int(t), j)[1] for t in values for j in primes_through(int(values[-1]).bit_length())[1:])
    costs["audit"] = process_time()-started
    digest = sha256(b"".join(mask.tobytes() for mask in (early, deep, *choices.values())))
    assert digest.hexdigest() == FROZEN[n0]
    print("Frozen", n0, early.sum(), deep.sum(), checks, digest.hexdigest())
    return panel


def confirm(panel, mask, replay=False):
    labels = np.zeros_like(mask)
    for j, col in zip(*np.nonzero(mask), strict=True):
        k = panel.coefficients[col]
        n = (k << (panel.n0 + 12*int(j)))+1
        residue = pow(6, n//2, n) if replay else powmod(3, n//2, n)
        labels[j, col] = residue == n-1
    return labels


def bits(matrix):
    return np.packbits(matrix, axis=0, bitorder="little")[0]


def uncertainty(pool, chosen, labels, rng):
    masks, picks, patterns = map(bits, (pool, chosen, labels))
    total = (labels & chosen).sum()
    quota_fraction = chosen.sum(axis=1)/pool.sum(axis=1)
    expected = quota_fraction @ labels
    observed = np.bitwise_count(picks & patterns)
    # Whole-column bootstrap at fixed selections and fixed random nomination rates.
    ratios = []
    for first in range(0, 1999, 64):
        draw = rng.integers(WIDTH, size=(min(64, 1999-first), WIDTH))
        ratios.extend(observed[draw].sum(axis=1)/expected[draw].sum(axis=1))
    low, high = np.quantile(ratios, [.025, .975])
    shuffled = np.zeros(999, dtype=np.int64)
    for flag in np.unique(masks[masks > 0]):
        columns = np.flatnonzero(masks == flag)
        if not patterns[columns].any():
            continue
        perms = rng.permuted(np.broadcast_to(patterns[columns], (999, len(columns))), axis=1)
        shuffled += np.bitwise_count(perms & picks[columns]).sum(axis=1, dtype=np.int64)
    return expected.sum(), total/expected.sum(), low, high, shuffled.mean(), (1+sum(shuffled>=total))/1000


def evaluate(panel):
    clock = process_time()
    labels = confirm(panel, panel.early)
    primary = process_time()-clock
    assert not (labels & ~panel.deep).any()
    clock = process_time()
    replay = labels.copy()
    replay[:, ::31] |= panel.early[:, ::31]
    assert np.array_equal(confirm(panel, replay, True), labels)
    print("Labels", panel.n0, int(labels.sum()), int(replay.sum()), primary, process_time()-clock)
    print("CPU ms", {k: round(1000*v, 3) for k, v in panel.costs.items()})
    for name, picks in panel.choices.items():
        clock = process_time()
        selected = confirm(panel, picks)
        tested = process_time()-clock
        clock = process_time()
        assert np.array_equal(selected, labels & picks)
        assert np.array_equal(confirm(panel, selected, True), selected)
        verified = process_time()-clock
        price = panel.costs["setup"] + panel.costs[name] + tested + verified
        if name in ("overlap", "independent", "residual"):
            price += panel.costs["features"]
        if name in ("sieve", "residual"):
            price += panel.costs["direct"]
        pool = panel.deep if name == "residual" else panel.early
        hits = int(selected.sum())
        expected = np.sum(labels.sum(axis=1)*picks.sum(axis=1)/pool.sum(axis=1))
        print(name, int(picks.sum()), hits, *(round(x, 5) for x in (
            expected, hits/expected, hits/labels.sum(), tested*1000, verified*1000, price*1000, hits/price)))
        if name in ("overlap", "residual"):
            stats = uncertainty(pool, picks, labels, panel.rng)
            assert abs(stats[0]-expected) < 1e-9
            print("Expected, lift, bootstrap, shuffle mean and p", *(round(float(x), 6) for x in stats))
        if name == "overlap":
            retained = (picks & panel.deep).sum(axis=1)
            adjusted = np.sum(retained*labels.sum(axis=1)/panel.deep.sum(axis=1))
            print("Late survivors selected, expected after conditioning, ratio", retained.sum(),
                  round(adjusted, 6), round(hits/adjusted, 6))


def scale():
    # 4097**phi(e) < 2**(12.001*phi(e)), since (1+1/4096)**1000 < 2.
    assert 4097**1000 < 2 * 4096**1000
    t_max = 6*(2**28-1)+1
    assert 2*t_max**2 < 2**79
    assert 332_192_808*log(2) > 99_999_999*log(10)
    coverage = Counter()
    for q in primes_through(257)[1:]:
        order = len(cycle(48, q))
        assert pow(4096, order, q) == 1
        coverage[order] += 1
    seen = 0
    thresholds = {}
    primes = primes_through(1024)
    for e in range(1, 1025):
        phi = e
        for q in primes:
            if e % q == 0:
                phi -= phi//q
        seen += 12001*phi//79000
        for d in (1, 4):
            if (d, "cross") not in thresholds and 201*d*seen >= 3_600_000:
                thresholds[d, "cross"] = (e, seen)
        if e == 512:
            print("Period 512 later prime ceiling", seen)
            for d in (1, 4):
                print("Relative survival ceiling", d, 3_600_000/(3_600_000-d*seen))
    print("0.5% undecided from", thresholds, "toy periods", len(coverage))
    # Borrow the favorable plant rate and hazard from the current comparison.
    rate = exp(0.5772156649015329)*79/332_192_807
    job = 332_192_807*.006480088699308169/31_557_600
    for lift in (1, 3_600_000/(3_600_000-11876), 4):
        jobs = ceil(log(.5)/log1p(-lift*rate))
        print("Sensitivity", lift, "p, attempts for half, T4 years, P13", rate*lift, jobs,
              (jobs+1)*job, -np.expm1(13*log1p(-lift*rate)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and selection checks")
    scale()
    studies = [prepare(*config) for config in PANELS]
    assert len({k for p in studies for k in p.coefficients}) == WIDTH*len(studies)
    for study in studies:
        evaluate(study)
