"""Do the opening states of a Proth test help a masked diffusion model rank primes?"""

from hashlib import sha256
from time import process_time

from proth_diffusion_model import LIMIT, candidate, ctx, fmpz, np, trial_primes, uniform_pmf
from proth_diffusion_fareyboxneural import WIDTH, fit, planted, score

TRAIN = range(107, 139, 2), 34_119_053
BLOCKS = (
    ("Holdout", range(195, 291, 2), 66_581_173),
    ("Replication", range(335, 431, 2), 113_104_951),
)
SIZE = 4096
PICKS = 32
SEED = 20261217611


def sieve(m, offset, primes, primorial):
    mask = bytearray([1])*SIZE
    for p in primes:
        first = (-(pow(2, -m, p)+5)*pow(6, -1, p) - offset) % p
        if first < SIZE:
            mask[first::p] = bytes(1+(SIZE-1-first)//p)
    for j in (0, SIZE-1, *range(15, SIZE, 257)):
        assert bool(mask[j]) == (primorial.gcd(candidate(m, offset+j)) == 1)
    return offset + np.flatnonzero(np.frombuffer(mask, dtype=np.uint8))


def path(m, group):
    """Read parity and which half of [0,n) contains the residue at steps 0 to 11."""
    words = np.empty((len(group), WIDTH), dtype=float)
    states = []
    for row, t in enumerate(group):
        k = 6*int(t)+5
        n = fmpz(candidate(m, t))
        r = pow(fmpz(3), k, n)
        for j in range(WIDTH//2):
            if j:
                r = r*r % n
            words[row, 2*j] = 2*int(r & 1)-1
            words[row, 2*j+1] = 1 if 2*r > n else -1
        if row % 199 == 0:
            assert r == pow(3, k << (WIDTH//2-1), int(n))
        states.append((r, n))
    return words, states


def proth(m, group):
    hits = []
    for t in group:
        n = fmpz(candidate(m, t))
        assert n % 24 == 17 and 6*int(t)+5 < 1 << m
        hits.append(pow(fmpz(3), (n-1)//2, n) == n-1)
    return np.asarray(hits)


def train(primes, primorial, paths, rng):
    rows, offset = TRAIN
    groups = [(m, sieve(m, offset, primes, primorial)) for m in rows]
    x = np.vstack([path(m, group)[0] for m, group in groups])
    labels = [proth(m, group) for m, group in groups]
    shuffled = np.concatenate([rng.permutation(row) for row in labels])
    y = np.concatenate(labels)
    print("Training rows and primes", len(x), y.sum())
    return [fit(x, target, paths, rng) for target in (y, shuffled, planted(x))]


def freeze(block, primes, primorial, paths, models, rng):
    name, rows, offset = block
    digest = sha256()
    batches = []
    timings = np.zeros(4)
    for m in rows:
        begin = process_time()
        group = sieve(m, offset, primes, primorial)
        sieved = process_time()
        x, states = path(m, group)
        observed = process_time()
        primary = score(models[0], x, paths)
        first = np.argsort(-primary, kind="stable")[:PICKS]
        retained = [states[ix] for ix in first]
        ranked = process_time()
        random = rng.permutation(len(group))[:PICKS]
        timings += [sieved-begin, observed-sieved, ranked-observed, process_time()-ranked]
        controls = [score(model, x, paths) for model in models[1:]]
        assert np.all(np.isfinite([primary, *controls])) and len(group) >= PICKS
        other = [np.argsort(-s, kind="stable")[:PICKS] for s in controls]
        picks = np.stack([first, *other, random])
        assert all(len(np.unique(row)) == PICKS for row in picks)
        digest.update(np.asarray([m, *group[picks].flat], dtype="<u4").tobytes())
        batches.append((m, group, picks, planted(x), retained))
    print(name, "frozen SHA256", digest.hexdigest(), flush=True)
    print(name, "sieve, path, primary rank, random rank CPU", timings, flush=True)
    return name, batches, timings


def evaluate(name, batches, timings):
    distribution = np.ones(1)
    trials = []
    random_cpu = 0
    continuation_cpu = 0
    for m, group, picks, control, retained in batches:
        begin = process_time()
        random_hits = proth(m, group[picks[3]])
        random_cpu += process_time()-begin
        begin = process_time()
        power = fmpz(1) << (m-WIDTH//2)
        continued = [pow(r, power, n) == n-1 for r, n in retained]
        continuation_cpu += process_time()-begin
        truth = proth(m, group)
        assert np.array_equal(continued, truth[picks[0]])
        assert np.array_equal(random_hits, truth[picks[3]])
        for ix in np.unique(picks):
            assert bool(fmpz(candidate(m, group[ix])).is_prime()) == bool(truth[ix])
        n, hits = len(group), int(truth.sum())
        distribution = np.convolve(distribution, uniform_pmf(n, hits, PICKS))
        trials.append([n, hits, PICKS*hits/n, *truth[picks].sum(axis=1), control[picks[2]].sum()])
    trials = np.asarray(trials)
    assert abs(distribution.sum()-1) < 1e-12
    print(name, "pool, primes, expected, model, shuffled, planted-model primes, random, control hits")
    print(trials.sum(axis=0))
    print("Random Proth CPU, primary continuation CPU", random_cpu, continuation_cpu)
    costs = [timings[0]+timings[3]+random_cpu, timings[:3].sum()+continuation_cpu]
    return trials, distribution, np.array(costs)


def report(name, result, rng):
    trials, distribution, costs = result
    _, _, expected, observed, _, _, uniform, _ = trials.sum(axis=0)
    assert abs(distribution @ np.arange(len(distribution))-expected) < 1e-8
    samples = rng.integers(len(trials), size=(20000, len(trials)))
    boot = trials[samples, 3].sum(axis=1)/trials[samples, 2].sum(axis=1)
    print(name, "picks, lift, 95% group bootstrap, null upper tail, 95% null interval",
          len(trials)*PICKS, observed/expected, np.quantile(boot, [0.025, 0.975]),
          distribution[int(observed):].sum(), np.searchsorted(distribution.cumsum(), [.025, .975]))
    print("CPU uniform vs model, ratio and prime throughput ratio", costs,
          costs[1]/costs[0], (observed/costs[1])/(uniform/costs[0]))


def main():
    start = process_time()
    ctx.threads = 1
    primes = trial_primes()
    primorial = fmpz.primorial_ui(LIMIT)
    rng = np.random.default_rng(SEED)
    paths = np.asarray([rng.permutation(WIDTH).reshape(6, 4) for _ in range(4)])
    models = train(primes, primorial, paths, rng)
    print("Setup and training including controls CPU", process_time()-start)
    frozen = [freeze(block, primes, primorial, paths, models, rng) for block in BLOCKS]
    parts = [evaluate(*block) for block in frozen]
    for (name, _, _), row in zip(frozen, parts, strict=True):
        report(name, row, rng)
    a, b = parts
    report("Combined", (np.vstack((a[0], b[0])), np.convolve(a[1], b[1]), a[2]+b[2]), rng)
    print("Total CPU including validation", process_time()-start)


if __name__ == "__main__":
    main()
