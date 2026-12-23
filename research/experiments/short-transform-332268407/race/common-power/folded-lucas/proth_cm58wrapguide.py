"""Predict which trial primes eliminate large candidates before solving for their roots."""

from hashlib import sha256
from statistics import median
from time import process_time

from proth_cm58wrapcipolla import BASE, FIRST, M, SIZE, mask as initial_mask
from proth_diffusion_discrete import diffuse
from proth_diffusion_fareyboxzeros import primes
from proth_diffusion_model import ctx, fmpz, np, uniform_pmf

Q = (2, 3, 5, 7, 11, 13, 17, 19, 23, 31, 37, 41, 43, 47, 53, 59)
BITS = len(Q)
SAMPLES = 32768
N = 12_819_098
MASK_HASH = "a40f6bd3de0c8fc07257366ebb626645b804e1c91ebcf077167b11aa022576c7"
GROUP = 128
K = 16
U = (M-1)//2
SEED = 2_026_121_831


def symbols(q, ps):
    """Indicator for (q/p)=1, for primes p=3 mod 4 larger than q."""
    if q == 2:
        return ps % 8 == 7
    table = np.zeros(q, dtype=bool)
    table[[j*j % q for j in range(1, q)]] = True
    return table[ps % q] ^ (q % 4 == 3)


def block(j):
    low = j*SIZE
    ps = primes(low, low+(1 << 22)).astype(np.int64)
    ps = ps[ps % 4 == 3]
    odd = (ps+1)//((ps+1) & -(ps+1))
    ps = ps[(symbols(2, ps) != symbols(29, ps)) & (odd >= 65536)][:SAMPLES]
    assert len(ps) == SAMPLES and ps[0] > max(U, FIRST+6*SIZE)
    return ps


def encode(ps):
    x = np.zeros(len(ps), dtype=np.int64)
    for bit, q in enumerate(Q):
        x |= symbols(q, ps).astype(np.int64) << bit
    return x


def control(x):
    return ((x ^ (x >> 1)) & 1) == 0


def fit(ps, y, rng):
    x = encode(ps)
    counts = np.array([np.bincount(t, minlength=1 << BITS)
                       for t in (x, x[y], x[rng.permutation(y)], x[control(x)])])
    law = diffuse(counts, BITS)
    assert np.array_equal(law.sum(axis=1), counts.sum(axis=1)*4**BITS)
    for target in (0, 7777, 65535):
        h = np.bitwise_count(np.arange(1 << BITS, dtype=np.uint32) ^ target)
        kernel = np.power(3, BITS-h.astype(np.int64))
        assert np.array_equal(law[:, target], counts @ kernel)
    return law[1:]/law[0]


def choose(ps, scores):
    values = scores[encode(ps)].reshape(-1, GROUP)
    order = np.argsort(-values, axis=1, kind="stable")[:, :K]
    return (order+np.arange(len(order))[:, None]*GROUP).ravel()


def freeze(ps, models, rng):
    selected = [choose(ps, scores) for scores in models]
    positions = np.arange(SAMPLES).reshape(-1, GROUP)
    selected += [rng.permuted(positions, axis=1)[:, :K].ravel(), positions[:, :K].ravel()]
    digest = sha256(np.array([ps[t] for t in selected], dtype="<u4").tobytes())
    print("Frozen first, last, SHA-256", ps[0], ps[-1], digest.hexdigest(), flush=True)
    return selected


def solve(ps, live):
    """At most one eligible s per p. Minus one represents a miss."""
    labels = np.full(len(ps), -1, dtype=np.int64)
    for j, p in enumerate(ps.tolist()):
        root = pow(-58, (p-3)//4, p)*pow(2, p-1-U, p) % p
        s = root if root % 2 else p-root
        offset = s-FIRST
        if 0 <= offset < 6*SIZE and offset % 6 == 0 and live[offset//6]:
            labels[j] = offset//6
    return labels


def update(live, ps, labels):
    from proth_cm58lowpart import alternate

    fresh = {}
    for p, i in zip(ps.tolist(), labels.tolist(), strict=True):
        assert fmpz(p).is_prime() and fmpz(BASE).jacobi(p) == 1
        other = [t for t in alternate(p) if live[t]]
        assert other == ([] if i < 0 else [i])
        if i >= 0:
            assert (1+29*(FIRST+6*i)**2*pow(2, M, p)) % p == 0
            fresh.setdefault(i, p)
    for i in fresh:
        live[i] = 0
    print("Hits, distinct, remaining, SHA-256", (labels >= 0).sum(), len(fresh),
          live.count(1), sha256(live).hexdigest())


def timed(ps, live, scores, choices, labels):
    times = [[], [], []]
    results = [labels[choices[0]], labels[choices[-1]], labels]
    for shift in range(6):
        for j in range(3):
            mode = (shift+j) % 3
            start = process_time()
            if mode == 0:
                picked = ps[choose(ps, scores)]
            elif mode == 1:
                picked = ps.reshape(-1, GROUP)[:, :K].ravel()
            else:
                picked = ps
            solved = solve(picked, live)
            times[mode].append(process_time()-start)
            assert np.array_equal(solved, results[mode])
    for name, costs, selected in zip(("Diffuse", "Direct", "All"), times, results):
        n = len(np.unique(selected[selected >= 0]))
        print(name, "median ms, distinct, us per distinct", 1e3*median(costs), n,
              1e6*median(costs)/n)


def report(ps, choices, labels):
    y = labels >= 0
    pmf = np.ones(1)
    for hits in y.reshape(-1, GROUP).sum(axis=1):
        pmf = np.convolve(pmf, uniform_pmf(GROUP, int(hits), K))
    expected = y.sum()*K/GROUP
    assert abs(pmf.sum()-1) < 1e-10
    assert abs(pmf @ np.arange(len(pmf))-expected) < 1e-9
    hits = int(y[choices[0]].sum())
    print("Diffusion, shuffled fit, random, direct", *(y[choices[i]].sum() for i in (0, 1, 3, 4)))
    print("Planted, expected", control(encode(ps[choices[2]])).sum(), control(encode(ps)).sum()*K/GROUP)
    print("Expected, lift, upper tail, central interval", expected, hits/expected,
          pmf[hits:].sum(), np.searchsorted(pmf.cumsum(), [0.025, 0.975]))
    words = encode(ps)
    for j in range(0, len(ps), 53):
        p = int(ps[j])
        assert words[j] == sum((fmpz(q).jacobi(p) == 1) << b for b, q in enumerate(Q))
    return pmf, hits


def mask():
    """Replay the union of verified witnesses on top of the p+1 band."""
    from proth_cm58wrapplus import mask as prior

    live = prior()
    for j in (7, 8, 9):
        ps = block(j)
        labels = solve(ps, live)
        for i, p in zip(labels.tolist(), ps.tolist(), strict=True):
            if i >= 0:
                assert (1+29*(FIRST+6*i)**2*pow(2, M, p)) % p == 0
                live[i] = 0
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    return live


def experiment():
    rng = np.random.default_rng(SEED)
    live = initial_mask()
    train = block(7)
    labels = solve(train, live)
    update(live, train, labels)
    start = process_time()
    models = fit(train, labels >= 0, rng)
    print("Fit including controls CPU", process_time()-start)
    frozen = [(ps, freeze(ps, models, rng)) for ps in map(block, (8, 9))]
    law = np.ones(1)
    selected = 0
    for ps, choices in frozen:
        labels = solve(ps, live)
        pmf, hits = report(ps, choices, labels)
        law = np.convolve(law, pmf)
        selected += hits
        timed(ps, live, models[0], choices, labels)
        update(live, ps, labels)
    print("Combined hits, mean, upper tail, central interval", selected,
          law @ np.arange(len(law)), law[selected:].sum(),
          np.searchsorted(law.cumsum(), [0.025, 0.975]))
    assert live.count(1) == 12_819_963 and selected == 357


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    experiment()
    print("CPU", process_time()-start_time)

