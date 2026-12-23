"""Check frozen neural scores against later factors at the actual exponent."""

from hashlib import sha256
from math import gcd
from time import process_time

from proth_diffusion_fareyboxneural import (
    FIRST, K, LIMIT, PROBES, SEED, SIZE, U, WIDTH, ctx, fmpz, np,
    planted, score, signs, train,
)
from proth_diffusion_fareydouble import primes
from proth_diffusion_fareypool import labels
from proth_diffusion_model import uniform_pmf


OFFSETS = ((1 << 23)+(1 << 22)+(1 << 15), (1 << 25)+(1 << 23)+(1 << 19))
LENGTH = 16*SIZE
R = (U-2)//3


def sieve(rows, offset):
    """All struck positions receive an independently checked prime witness."""
    reject = np.zeros(LENGTH, dtype=bool)
    for p, b, c in rows:
        for index in labels(p, b, c, U, FIRST+6*offset):
            if index >= LENGTH:
                continue
            assert fmpz(p).is_prime()
            scale = 29*pow(2, 2*U+1, p)
            for i in range(index, LENGTH, p):
                assert (1+scale*(FIRST+6*(offset+i))**2) % p == 0
            reject[index::p] = True
    return reject


def freeze(models, orders, rows, rng, offset):
    digest = sha256()
    batch = []
    before = process_time()
    early = sieve(rows, offset)
    ready = process_time()
    eligible = np.flatnonzero(~early)
    values = signs(R, offset+eligible)
    assert np.array_equal(values[:, 3]*values[:, 4], values[:, 11])
    nonzero = (values != 0).all(axis=1)
    for t, k in zip(*np.nonzero(values == 0)):
        j, a = PROBES[k]
        d = 928*(FIRST+6*int(offset+eligible[t]))**2
        m = abs(1+d*(-a)**(6//j))
        g = gcd(m, pow(2, R*j, m)+a)
        assert g > 1 and (1+d*pow(2, 6*R, g)) % g == 0
    prep = process_time()
    print("Raw, eligible, zero symbols", LENGTH, len(eligible), (~nonzero).sum())
    print("Initial sieve, feature CPU", ready-before, prep-ready)
    timers = np.zeros(3)
    for i in range(0, LENGTH, SIZE):
        selected = (eligible >= i) & (eligible < i+SIZE) & nonzero
        block, x = eligible[selected], values[selected]
        ranked = []
        for j, model in enumerate(models):
            start = process_time()
            order = np.argsort(-score(model, x, orders), kind="stable")
            timers[j] += process_time()-start
            ranked.append(block[order])
        random = rng.permutation(block)
        batch.append((block, *ranked, random, planted(x)))
        for items in (block, *ranked, random):
            digest.update(np.asarray([len(items), *(items+offset)], dtype="<u4").tobytes())
    overlap = sum(len(set(order[:K]) & set(control[:K])) for _, order, control, *_ in batch)
    print("Overlap with shuffled-training picks", overlap)
    print("Scoring CPU", timers)
    print("Ranking digest", digest.hexdigest(), flush=True)
    return batch


def compare(batch, rng, offset):
    start = process_time()
    deeper = sieve(primes(LIMIT, 2*LIMIT), offset)
    middle = process_time()
    passed = ~(deeper | sieve(primes(2*LIMIT, 1 << 24), offset))
    print("Deeper, rest CPU", middle-start, process_time()-middle)
    law = np.ones(1)
    rows = []
    for block, order, control, plant, random, target in batch:
        deep = random[~deeper[random]]
        picks = [v[:K] for v in (order, control, random, deep)]
        n, live = len(block), int(passed[block].sum())
        law = np.convolve(law, uniform_pmf(n, live, K))
        rows.append([n, live, *passed[picks].sum(axis=1), K*live/n, K*live/len(deep),
                     target[np.searchsorted(block, plant[:K])].sum(), K*target.mean()])
    data = np.array(rows)
    total = data.sum(axis=0)
    assert abs(law.sum()-1) < 1e-12 and abs(law@np.arange(len(law))-total[6]) < 1e-10
    boot = data[rng.integers(0, len(data), (20_000, len(data)))].sum(axis=1)
    print("Initial, survivors, model, shuffled, random, deeper, null, deep null, planted and null")
    print(total.tolist())
    print("Lift, bootstrap, upper tail, null interval", total[2]/total[6],
          np.quantile(boot[:, 2]/boot[:, 6], [0.025, 0.975]),
          law[int(total[2]):].sum(), np.searchsorted(law.cumsum(), [0.025, 0.975]))


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    seeds = np.random.SeedSequence(SEED).spawn(11)
    streams = [np.random.default_rng(s) for s in seeds[:5]]
    orders = np.stack([streams[0].permutation(WIDTH).reshape(6, 4) for _ in range(4)])
    prefix = list(primes(1, LIMIT))
    fitted = train(prefix, fmpz.primorial_ui(LIMIT), orders, streams[1:5])
    for offset in OFFSETS:
        print("Starting index", offset)
        random, boot = [np.random.default_rng(s) for s in seeds[9:]]
        batch = freeze(fitted, orders, prefix, random, offset)
        compare(batch, boot, offset)
    print("CPU", process_time()-begin)
