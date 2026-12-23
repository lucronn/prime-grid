"""Evaluate a masked diffusion ranker on blocks of complete rational rows."""

from hashlib import sha256
from time import process_time

from proth_cm58wraprows import FIRST, ONE, U, X, components, row_bit
from proth_diffusion_fareyboxneural import WIDTH, fit, planted, score
from proth_diffusion_fareyheat import (
    K, LIMIT, candidate, ctx, deeper_mask, eligible, fmpz, forms, np, prime_table,
    report, truth,
)

ROWS = 231
SEED = 2_026_121_827
TRAIN = range(53, 69), 7_214_019
SPLITS = (
    ("Test", range(119, 143), 24_705_037),
    ("Replication", range(211, 235), 52_391_609),
)


def build():
    """Pack each table entry into one word with one bit per group of rows."""
    tables = {}
    base = ONE
    for r in range(1, ROWS+1):
        if r > 1:
            base *= ONE+X**r
        flag = 1 << ((r*WIDTH-1)//ROWS)
        for d, period, bits in components(r, base*(ONE+X**r)*(ONE+X**(r+3))):
            assert (period//d).bit_length() <= 2*TRAIN[0].start-1
            scale = 29*pow(2, 2*U-1, 2*period) % (2*period)
            if d not in tables:
                tables[d] = [0]*d
            table = tables[d]
            cache = {}
            for i in range(d):
                h = scale*(FIRST+6*i)**2 % (2*period)
                if h not in cache:
                    cache[h] = flag*row_bit(r, h, period, bits)
                table[i] ^= cache[h]
    combined = bytes(v.bit_count() % 2 for d in sorted(tables) for v in tables[d])
    assert sha256(combined).hexdigest() == (
        "43a7254168357174ef39bcc9e36050955cf5373a80204fe7c7d46364beb95a25")
    return {d: np.array(row, dtype=np.uint32) for d, row in tables.items()}


def features(u, group, tables):
    """Transport the prize tables by matching the squared multiplier at exponent u."""
    assert u >= TRAIN[0].start and group.dtype == np.int64
    words = np.zeros(len(group), dtype=np.uint32)
    for d, table in tables.items():
        a = pow(-2, u-U, 3*d)
        assert (a-1) % 3 == 0
        b = (a-1)//3*FIRST*pow(2, -1, d) % d
        j = (a*group+b) % d
        assert (pow(4, U, d)*(FIRST+6*int(j[0]))**2 -
                pow(4, u, d)*(FIRST+6*int(group[0]))**2) % d == 0
        words ^= table[j]
    return 2.*((words[:, None] >> np.arange(WIDTH)) & 1)-1.


def train(tables, rows, primorial, paths, streams):
    inputs, labels, shuffled = [], [], []
    for u in TRAIN[0]:
        group = eligible(u, TRAIN[1], rows, primorial)
        inputs.append(features(u, group, tables))
        labels.append(truth(u, group))
        shuffled.append(streams[1].permutation(labels[-1]))
    data = np.vstack(inputs)
    targets = np.concatenate(labels), np.concatenate(shuffled), planted(data)
    print("Training size, positives, counts per bit", len(data), targets[0].sum(),
          (data > 0).sum(axis=0), flush=True)
    return [fit(data, y, paths, rng) for y, rng in zip(targets, streams[2:5], strict=True)]


def freeze(split, tables, rows, extra, primorial, paths, models, rng):
    name, exponents, offset = split
    groups = []
    digest = sha256()
    for u in exponents:
        group = eligible(u, offset, rows, primorial)
        x = features(u, group, tables)
        orders = []
        for model in models:
            scores = score(model, x, paths)
            assert np.isfinite(scores).all()
            orders.append(group[np.argsort(-scores, kind="stable")])
        random = rng.permutation(group)
        deep = random[deeper_mask(u, offset, extra)[random-offset]]
        assert len(deep) >= K
        for order in (group, *orders, random, deep):
            digest.update(np.asarray([u, len(order), *order], dtype="<u4").tobytes())
        parity = (x > 0).sum(axis=1) % 2
        control = planted(x)
        groups.append(((u, group, orders[0], random, deep), parity, orders[1][:K],
                       control[np.searchsorted(group, orders[2][:K])].sum(), K*control.mean()))
    print(name, "SHA-256", digest.hexdigest(), flush=True)
    return groups


def evaluate(name, groups, rng):
    counts = np.zeros((2, 2), dtype=int)
    shuffled = 0
    for (u, group, *_), parity, picks, _, _ in groups:
        actual = truth(u, group)
        counts += np.bincount(2*parity+actual, minlength=4).reshape(2, 2)
        expected = actual[np.searchsorted(group, picks)]
        for i, hit in zip(picks, expected, strict=True):
            assert bool(fmpz(candidate(u, i)).is_prime()) == hit
        shuffled += expected.sum()
    print("Partial parity by label", counts.tolist())
    print("Shuffled training, planted hits, planted expectation", shuffled,
          sum(row[3] for row in groups), sum(row[4] for row in groups))
    report(name, [row[0] for row in groups], rng)


def main():
    ctx.threads = 1
    start = process_time()
    tables = build()
    print("Packed build CPU", process_time()-start, flush=True)
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(9)]
    paths = np.stack([streams[0].permutation(WIDTH).reshape(6, 4) for _ in range(4)])
    small = prime_table(2*LIMIT)
    sieve = [row for row in forms(2*LIMIT) if small[row[0]] == row[0]]
    rows = [row for row in sieve if row[0] <= LIMIT]
    extra = [row for row in sieve if row[0] > LIMIT]
    primorial = fmpz.primorial_ui(LIMIT)
    models = train(tables, rows, primorial, paths, streams)
    print("Through training CPU", process_time()-start)
    batches = [freeze(split, tables, rows, extra, primorial, paths, models, streams[5+i])
               for i, split in enumerate(SPLITS)]
    frozen = process_time()
    print("Through ranking CPU", frozen-start, flush=True)
    for i, groups in enumerate(batches):
        evaluate(SPLITS[i][0], groups, streams[7+i])
    print("Through evaluation CPU", process_time()-start, flush=True)
    from proth_cm58wrapbounds import check_model
    check_model(models[0], paths)
    print("Total CPU", process_time()-start)


if __name__ == "__main__":
    main()
