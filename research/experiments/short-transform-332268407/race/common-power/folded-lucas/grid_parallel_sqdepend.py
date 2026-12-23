"""Shared-shift local dependencies across four prime-address rows."""
from hashlib import sha256
from math import comb, isqrt, log, prod
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_parallel_sqaddress import BOUND, COUNTER, READ, parameters, signed_test, value
from grid_strip_holdout import LAST, small_primes
from principal_factorial_screen import remainder_tree

PREVIOUS = 80_000_000
HOLDOUT = 84_000_000


def _block_inputs(y, us, points, lower, upper):
    if not BOUND <= lower < upper <= LAST:
        raise ValueError("Use split trial primes above the addresses and on the grid")
    first = lower+1 + (-lower) % 6
    last = upper - (upper-1) % 6
    size = (last-first)//6 + 1
    if size < 1:
        raise ValueError("No split positions")
    raw = viewer_sieve(LAST, f"""
        process.stdout.write(primeProgression({last}, {size}, 6).reverse());
    """)
    assert len(raw) == size
    primes = first + 6*np.flatnonzero(np.frombuffer(raw, dtype=np.uint8))
    # Verify every position independently, including negative pixels.
    flags = np.ones(size, dtype=bool)
    for p in small_primes(isqrt(upper)):
        if p > 3:
            flags[(-first*pow(6, -1, p)) % p::p] = False
    assert np.array_equal(primes, first+6*np.flatnonzero(flags))
    if not len(primes):
        raise ValueError("No split trial primes")
    mask = np.zeros(upper//6+1, dtype=bool)
    mask[points//6] = True
    yy = remainder_tree(primes, y)
    inv = np.array([pow(int(a), -1, int(p)) for a, p in zip(yy, primes)])
    roots = np.array([int(fmpz(int(p)-3).sqrtmod(int(p))) for p in primes])
    inv_root = roots*((primes-1)//3) % primes
    assert np.all(roots*inv_root % primes == 1)
    starts = np.array([((remainder_tree(primes, fmpz(u))-2*inv) % primes)*inv_root % primes
                       for u in us])
    return primes, mask, starts


def _strikes(primes, mask, starts):
    addresses = np.where(starts % 2 == 1, starts, primes-starts)
    valid = (addresses % 6 == 1) & mask[addresses//6]
    return np.where(valid, addresses, 0)


def strike_block(y, us, points, lower=PREVIOUS, upper=HOLDOUT):
    """For each split prime in (lower, upper] return its hit or zero per row."""
    primes, mask, starts = _block_inputs(y, us, points, lower, upper)
    return primes, _strikes(primes, mask, starts)


def _survivors(points, hits):
    return [points[~np.isin(points, row)] for row in hits]


def row_survivors(y, us, points, lower=BOUND, upper=HOLDOUT):
    """Surviving sorted v arrays, one per supplied row, after (lower, upper]."""
    _, hits = strike_block(y, us, points, lower, upper)
    return _survivors(points, hits)


def verify_strikes(primes, hits, k, shift, us):
    chosen = np.any(hits > 0, axis=0)
    ps = primes[chosen].tolist()
    residues = remainder_tree(ps, k)
    yy = [int(a)*pow(3, shift, p) % p for a, p in zip(residues, ps)]
    for u, row in zip(us, hits[:, chosen].tolist()):
        for v, p, r in zip(row, ps, yy):
            if v:
                assert fmpz(p).is_prime() and value(r, u, v) % p == 0


def simultaneous(primes, mask, starts, count, hits):
    """Strike multiplicities on the original addresses before the extra screens."""
    assert np.all(np.diff(starts, axis=0) % primes == (starts[1]-starts[0]) % primes)
    h = 2*count/primes
    independent = [comb(4, j)*np.sum(h**j*(1-h)**(4-j)) for j in range(5)]
    actual = np.bincount(np.count_nonzero(hits, axis=0), minlength=5)
    assert actual.tolist() == [87815, 20238, 1694, 81, 2]
    rng = np.random.default_rng(80512499)
    simulated = []
    for _ in range(32):
        offset = rng.integers(primes)
        test = _strikes(primes, mask, (starts + offset) % primes)
        simulated.append(np.bincount(np.count_nonzero(test, axis=0), minlength=5))
    print("Rows struck by one prime, actual, independent, common-shift mean and SD")
    print(actual.tolist(), np.round(independent, 3).tolist(),
          np.mean(simulated, axis=0).round(3).tolist(),
          np.std(simulated, axis=0, ddof=1).round(3).tolist())


def full_sample():
    y, k, shift, m, us, points, _ = parameters(BOUND, COUNTER, READ, 4, 166_096_405)
    assert len(points) == 2_224_012 and all(b-a == 2*m for a, b in zip(us, us[1:]))
    assert m.bit_length() == 12_910
    assert arb(value(y, us[0], int(points[0]))).log() > arb(10).log()*100_000_001
    assert arb(value(y, us[-1], int(points[-1]))).log() < arb(10).log()*100_000_003
    old_primes, old_hits = strike_block(y, us, points, BOUND, PREVIOUS)
    assert len(old_primes) == 109_810
    old = _survivors(points, old_hits)
    assert [len(points)-len(row) for row in old] == [6227, 6337, 6175, 6172]

    primes, mask, starts = _block_inputs(y, us, points, PREVIOUS, HOLDOUT)
    hits = _strikes(primes, mask, starts)
    verify_strikes(primes, hits, k, shift, us)
    simultaneous(primes, mask, starts, len(points), hits)
    remaining = _survivors(points, np.hstack((old_hits, hits)))
    assert len(primes) == 109_830
    assert list(map(len, remaining)) == [2211769, 2211654, 2211888, 2212040]
    print("New primes, incidences, distinct before overlap, newly excluded, remaining")
    print(len(primes), np.count_nonzero(hits, axis=1).tolist(),
          [len(np.unique(row[row > 0])) for row in hits],
          [len(a)-len(b) for a, b in zip(old, remaining)], list(map(len, remaining)))
    print("Survivor digest, concatenated rows, little-endian uint32",
          sha256(np.concatenate(remaining).astype("<u4").tobytes()).hexdigest())
    print("Expected additional exclusions (shared-shift model)",
          round(sum(map(len, old))*(-np.expm1(np.log1p(-2/primes).sum())), 3))
    marked = [np.unique(row[row > 0]) for row in old_hits]
    picks = observed = 0
    expected = 0.0
    for j, row in enumerate(old):
        # Prior strikes at the same address in a different row are observable.
        others = np.unique(np.concatenate(marked[:j]+marked[j+1:]))
        selected = np.setdiff1d(others, marked[j], assume_unique=True)
        picks += len(selected)
        observed += np.count_nonzero(np.isin(selected, hits[j]))
        expected += len(selected)*(len(row)-len(remaining[j]))/len(row)
    print("Same address hit earlier in another row, picks, new hits, row baseline",
          picks, observed, round(expected, 3))
    assert (picks, observed) == (74385, 205)
    return [4*len(points), sum(map(len, old)), sum(map(len, remaining))]


def euler_steps(start, stop, constant):
    """Include split and inert factors in blocks of exact integer products."""
    trial = list(small_primes(isqrt(stop)))[2:]
    for offset in (1, 5):
        first = start+1 + (offset-start-1) % 6
        flags = np.ones((stop-first)//6 + 1, dtype=bool)
        for p in trial:
            j = (-first*pow(6, -1, p)) % p
            if first+6*j == p:
                j += p
            flags[j::p] = False
        if first == 1:
            flags[0] = False
        indices = np.flatnonzero(flags)
        for i in range(0, len(indices), 96):
            ps = first+6*indices[i:i+96]
            numerator = arb(prod(ps.tolist()))**2
            if offset == 1:
                denominator = arb(prod((ps-1).tolist()))**2
            else:
                denominator = arb(prod((ps*ps-1).tolist()))
            constant *= numerator/denominator
    return constant


def local_bounds(start, stop, constant):
    central = euler_steps(start, stop, constant)
    error = 1/arb(stop-1)
    low = central*(1-error)
    high = central*error.exp()/(1-2/arb(READ))
    model = arb.const_euler().exp()*arb(stop).log()
    print("Cutoff, split constant bounds, ratio to Mertens", stop,
          float(low), float(high), float(low/model), float(high/model))
    low /= 100_000_003*arb(10).log()
    high /= 100_000_001*arb(10).log()
    return central, low, high


def discovery(cutoff, size, low, high):
    """Even and odd Bonferroni with bounds on forbidden-residue overlaps."""
    base = arb(cutoff)
    upper_limit = arb(2)**34
    assert 2*25826*arb(2).log()/base.log() < 2000
    lower = upper = arb(0)
    for k in range(1, 17):
        pair_count = comb(k, 2)
        divisor = 1-2*k/base
        loss = 4*pair_count*(1/base**2+1/(6*base))/divisor
        worst = 2000/(base-2*k)
        mass = (1/base+(upper_limit/base).log()/6)/divisor
        average = 6*mass/(size-1) + 2000/(upper_limit-2*k)
        excess = (pair_count*worst).exp()*pair_count*average
        floor = comb(size, k)*low**k*(1-loss)
        ceiling = comb(size, k)*high**k*(1+excess)
        if k % 2:
            lower += floor
            upper += ceiling
        else:
            lower -= ceiling
            if k < 16:
                upper -= floor
    return lower, upper


def probabilities(counts):
    central = 6*arb(3).sqrt()/arb.pi()
    start = 3
    for stop, size in zip((BOUND, PREVIOUS, HOLDOUT), counts):
        central, low, high = local_bounds(start, stop, central)
        lower, upper = discovery(stop, size, low, high)
        print("Marginal, expected count, independent, shared-shift bounds",
              float(low), float(low*size), float(1-(1-low)**size),
              float(lower), float(upper))
        median = int(float(-arb(2).log()/(1-low).log()))+1
        early = discovery(stop, median-5, low, high)[1]
        late = discovery(stop, median+5, low, high)[0]
        assert early < arb(1)/2 < late
        print("Median interval, endpoint probabilities", median-4, median+5,
              float(early), float(late))
        start = stop
    # Keep one more million integers of CRT trials. The residual flags can
    # still be coupled either by sharing a uniform draw or by covering a circle.
    max_trials = 166_667
    assert (size-4*max_trials)*low > 1
    assert high/(1-2*arb(max_trials)/stop) < arb("1.418e-7")


def panel_simulation(primes, step, offsets, points, rng):
    """Address survival mask under shared shifts at each prime."""
    samples = 2048
    draws = np.arange(samples)
    alive = np.ones((samples, 4, len(points)), dtype=bool)
    lookup = np.full(max(primes)+1, -1, dtype=np.int32)
    lookup[points] = np.arange(len(points))
    for p in primes:
        r = int(fmpz(p-3).sqrtmod(p))
        stride = step*pow(r, -1, p) % p
        base = rng.integers(p, size=samples)
        for j, offset in enumerate(offsets):
            w = (base+offset*stride) % p
            indices = lookup[np.where(w % 2 == 1, w, p-w)]
            valid = indices >= 0
            alive[draws[valid], j, indices[valid]] = False
    return alive


def reduced():
    read = 1039
    assert read % 6 == 1
    limit = 4096
    anchor = float(euler_steps(3, limit, 6*arb(3).sqrt()/arb.pi()))
    rng = np.random.default_rng(804011)
    total = np.zeros(9)
    for bound in (73, 109, 151, 199, 251):
        q = next(p for p in small_primes(bound) if p > isqrt(bound) and p % 6 == 1)
        y, _, _, m, us, points, _ = parameters(bound, q, read, 256, 0)
        trials = [p for p in small_primes(limit) if p > bound and p % 6 == 1 and p != read]
        survival = prod(1-2/p for p in trials)
        counts = np.zeros(9)
        simulations = {}
        for start in range(0, len(us), 4):
            batch = us[start:start+4]
            offsets = tuple((u-batch[0])//(2*m) for u in batch)
            if offsets not in simulations:
                simulations[offsets] = panel_simulation(trials, 2*m, offsets, points, rng)
            alive = simulations[offsets]
            actual = 0
            log_sizes = np.empty((4, len(points)))
            for j, u in enumerate(batch):
                for i, v in enumerate(points.tolist()):
                    n = value(y, u, v)
                    log_sizes[j, i] = log(int(n))
                    if n.is_probable_prime():
                        assert signed_test(y, u, v)
                        actual += 1
            residual = anchor/log_sizes
            marginal = survival*residual
            independent = 1-np.prod(1-marginal)
            conditional = alive*residual
            shared = 1-np.prod(1-conditional, axis=(1, 2)).mean()
            mean = marginal.sum()
            independent_pairs = (mean**2-(marginal**2).sum())/2
            conditional_mean = conditional.sum(axis=(1, 2))
            shared_pairs = ((conditional_mean**2-(conditional**2).sum(axis=(1, 2)))/2).mean()
            counts += [4*len(points), actual, mean, actual > 0, independent, shared,
                       comb(actual, 2), independent_pairs, shared_pairs]
        total += counts
        print("Reduced cutoff, labels, primes, expected, positive panels actual/independent/",
              "shared, within-panel pairs actual/independent/shared", bound,
              counts.round(3).tolist())
    print("Combined", total.round(3).tolist())
    assert total[[0, 1, 3, 6]].tolist() == [19712, 350, 203, 197]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    counts = full_sample()
    print("Counts", counts)
    probabilities(counts)
    reduced()
    print("CPU seconds", round(process_time()-start, 3))
