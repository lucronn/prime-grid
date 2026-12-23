"""Class-conditional reverse masking on exact Jacobi symbols of binary blocks."""

from hashlib import sha256
from time import process_time

from proth_diffusion_fareylearn import (
    FIRST, LIMIT, SIZE, candidate, ctx, eligible, fmpz, forms, np, prime_table, truth,
)
from proth_diffusion_fareyheat import K, deeper_mask, report
from proth_diffusion_fareypool import U

SEED = 2_026_121_823
TRAIN = range(11, 27), (1 << 19)+(1 << 15)
SPLITS = (
    ("Test", range(37, 53), (1 << 23)+(1 << 18)+(1 << 14)),
    ("Replication", range(74, 90), (1 << 25)+(1 << 20)+(1 << 16)),
)
PROBES = [(j, a) for j in (1, 2, 3) for a in range(-7, 8, 2)]
WIDTH = len(PROBES)
BATCH = 256


def signs(r, labels):
    """Twice apply reciprocity after reducing n at Y^j = -a."""
    rows = []
    for i in labels:
        d = 928*(FIRST+6*int(i))**2
        row = []
        for j, a in PROBES:
            m = abs(1+d*(-a)**(6//j))
            residue = pow(2, r*j, m)+a
            row.append(fmpz(residue).jacobi(m))
        rows.append(row)
    return np.asarray(rows, dtype=float)


def prepare(r, offset, sieve, primorial):
    u = 3*r+2
    labels = eligible(u, offset, sieve, primorial)
    values = signs(r, labels)
    live = (values != 0).all(axis=1)
    for index in np.union1d(np.arange(0, len(labels), 97), np.flatnonzero(~live)):
        n = fmpz(candidate(u, labels[index]))
        probes = [fmpz((1 << (r*j))+a) for j, a in PROBES]
        assert [int(e.jacobi(n)) for e in probes] == values[index].tolist()
        assert live[index] or any(1 < n.gcd(e) < n for e in probes)
    return u, labels[live], values[live], len(labels)-int(live.sum())


def planted(x):
    return x[:, 0] == x[:, 9]


def fit(x, target, orders, rng):
    """Train two conditional output heads with a shared hidden layer."""
    params = [rng.normal(0, WIDTH**-0.5, (WIDTH, 48)), np.zeros(48),
              rng.normal(0, 0.02, (2, 48, WIDTH)), np.zeros((2, WIDTH))]
    first = [np.zeros_like(w) for w in params]
    second = [np.zeros_like(w) for w in params]
    w, bias, output, offset = params
    pools = [np.flatnonzero(~target), np.flatnonzero(target)]
    position = orders.reshape(4, WIDTH).argsort(axis=1)//4
    losses = []
    for step in range(1, 1+8*((len(x)+BATCH-1)//BATCH)):
        indices = np.stack([rng.choice(pool, BATCH//2) for pool in pools])
        clean = x[indices]
        path = position[rng.integers(4, size=indices.shape)]
        time = rng.integers(6, size=(*indices.shape, 1))
        visible = clean*(path < time)
        next_group = path == time
        hidden = np.tanh(visible@w+bias)
        logits = hidden@output+offset[:, None, :]
        margins = clean*logits
        if step == 1 or step % 50 == 0:
            losses.append(float(np.logaddexp(0, -margins[next_group]).mean()))
        delta = -clean*next_group/((1+np.exp(margins))*BATCH*4)
        back = (delta@output.transpose(0, 2, 1))*(1-hidden**2)
        gradients = (
            (visible.transpose(0, 2, 1)@back).sum(axis=0), back.sum(axis=(0, 1)),
            hidden.transpose(0, 2, 1)@delta, delta.sum(axis=1),
        )
        for p, m, v, grad in zip(params, first, second, gradients, strict=True):
            m *= 0.9
            m += 0.1*grad
            v *= 0.999
            v += 0.001*grad**2
            p -= 0.003*(m/(1-0.9**step))/(np.sqrt(v/(1-0.999**step))+1e-8)
    print("Steps, first and last sampled loss", step, losses[0], losses[-1])
    return params


def score(params, x, orders):
    """Compute both normalized mixture densities, cancelling the common 1/4."""
    w, bias, output, offset = params
    log_mass = np.empty((len(orders), 2, len(x)))
    for k, path in enumerate(orders):
        visible = np.zeros_like(x)
        total = np.zeros((2, len(x)))
        for group in path:
            hidden = np.tanh(visible@w+bias)
            logits = hidden@output[:, :, group]+offset[:, None, group]
            total -= np.logaddexp(0, -x[:, group]*logits).sum(axis=2)
            visible[:, group] = x[:, group]
        log_mass[k] = total
    negative, positive = np.logaddexp.reduce(log_mass, axis=0)
    return positive-negative


def train(rows, primorial, orders, streams):
    data = [prepare(r, TRAIN[1], rows, primorial) for r in TRAIN[0]]
    targets = [truth(u, group) for u, group, _, _ in data]
    shuffled = [streams[0].permutation(y) for y in targets]
    x = np.vstack([values for _, _, values, _ in data])
    y = np.concatenate(targets)
    print("Training size, primes, planted, factor hits",
          len(y), y.sum(), planted(x).sum(), sum(row[-1] for row in data))
    start = process_time()
    models = []
    for label, rng in zip((y, np.concatenate(shuffled), planted(x)), streams[1:], strict=True):
        models.append(fit(x, label, orders, rng))
        print("Fit CPU", process_time()-start)
        start = process_time()
    return models


def freeze(split, rows, extra, primorial, models, orders, rng):
    name, exponents, offset = split
    digest = sha256()
    batch = []
    seconds = np.zeros(5)
    factors = 0
    for r in exponents:
        start = process_time()
        u, group, x, excluded = prepare(r, offset, rows, primorial)
        random = rng.permutation(group)
        factors += excluded
        times = [start, process_time()]
        ranks = []
        for model in models:
            scores = score(model, x, orders)
            assert np.isfinite(scores).all()
            ranks.append(group[np.argsort(-scores, kind="stable")])
            times.append(process_time())
        deep = random[deeper_mask(u, offset, extra)[random-offset]]
        assert len(deep) >= K
        times.append(process_time())
        seconds += np.diff(times)
        for order in (group, *ranks, random, deep):
            digest.update(np.asarray([u, len(order), *order], dtype="<u4").tobytes())
        batch.append((u, group, *ranks, random, deep))
    print(name, "new factors and CPU with sieve, prime, shuffled, planted, deeper", factors, seconds)
    print(name, "ranking SHA-256", digest.hexdigest(), flush=True)
    return batch


def evaluate(name, batch, rng):
    groups = []
    diagnostics = []
    for u, group, order, shuffled, plant, random, deep in batch:
        groups.append((u, group, order, random, deep))
        hit = truth(u, shuffled[:K])
        for i, value in zip(shuffled[:K], hit):
            assert bool(fmpz(candidate(u, i)).is_prime()) == value
        x = signs((u-2)//3, group)
        control = planted(x)
        diagnostics.append((hit.sum(), control[np.searchsorted(group, plant[:K])].sum(),
                            K*control.mean()))
    print(name, "shuffled training, planted, plant expectation", np.sum(diagnostics, axis=0))
    report(name, groups, rng)


def main():
    ctx.threads = 1
    start = process_time()
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(9)]
    orders = np.stack([streams[0].permutation(WIDTH).reshape(6, 4) for _ in range(4)])
    table = prime_table(2*LIMIT)
    sieve = [row for row in forms(2*LIMIT) if table[row[0]] == row[0]]
    rows = [row for row in sieve if row[0] <= LIMIT]
    extra = [row for row in sieve if row[0] > LIMIT]
    primorial = fmpz.primorial_ui(LIMIT)
    models = train(rows, primorial, orders, streams[1:5])
    print("All training and setup CPU", process_time()-start)
    batches = [freeze(split, rows, extra, primorial, models, orders, streams[5+i])
               for i, split in enumerate(SPLITS)]
    for i, batch in enumerate(batches):
        evaluate(SPLITS[i][0], batch, streams[7+i])
    before = process_time()
    assert U == 3*55_365_467+2
    raw = signs(55_365_467, np.arange(SIZE))
    ready = process_time()
    held = raw[(raw != 0).all(axis=1)]
    assert np.isfinite(score(models[0], held, orders)).all()
    print("Prize raw, nonzero, features and scoring CPU", len(raw), len(held),
          ready-before, process_time()-ready)
    print("Total CPU", process_time()-start)


if __name__ == "__main__":
    main()
