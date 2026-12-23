"""Independent table indexing, generator scoring and exact matched null counts."""

from bisect import bisect_left
from hashlib import sha256
from math import prod
from time import process_time

from proth_cm58wrapdiffuse import (
    FIRST, K, LIMIT, ONE, ROWS, SEED, SPLITS, TRAIN, U, WIDTH, X, candidate,
    components, ctx, deeper_mask, eligible, fit, fmpz, forms, np, prime_table, truth,
)
from proth_cm58wraprows_check import verify_identity

EXPECTED = (
    "b816464373a8a5fad4eae73729a65a01d843a752a91f3d6d90a84b703e3c9799",
    "d272dca8c1d8437ba052b06edd155f4337619d0a717d700ae76c401b3f1d79d5",
)


def build_by_multiplier():
    """Index by S=2^u s modulo d. Evaluate the original progression literally."""
    tables = {}
    base = ONE
    ends = [j*ROWS//WIDTH for j in range(1, WIDTH+1)]
    for r in range(1, ROWS+1):
        if r > 1:
            base *= ONE+X**r
        pieces = list(components(r, base*(ONE+X**r)*(ONE+X**(r+3))))
        verify_identity(r, pieces)
        slot = bisect_left(ends, r)
        for d, period, bits in pieces:
            if d not in tables:
                tables[d] = np.zeros((d, WIDTH), dtype=np.uint8)
            # n-1 is zero modulo the binary part of 8P and 58*S^2 modulo d.
            power = 8*period//d
            scale = power*(58*pow(power, -1, d) % d)
            residues = 1+scale*np.arange(d)**2 % (8*period)
            n, back = np.unique(residues, return_inverse=True)
            lower = r//4+1
            n += 8*period*(1+lower//(2*period))
            h = (n-1)//4
            lengths = (h-lower) % (2*period)
            m = lower+np.arange(lengths.max())[None, :]
            t = m*n[:, None]-1-r*(h[:, None]+1-m)-r*(r+1)//2
            word = np.unpackbits(np.frombuffer(bits.to_bytes((period+7)//8, "little"),
                                               dtype=np.uint8), bitorder="little")
            values = np.bitwise_xor.reduce(word[t % period], axis=1, where=m < lower+lengths[:, None])
            tables[d][:, slot] ^= values[back]
    combined = sha256()
    for d in sorted(tables):
        j = pow(2, U, d)*(FIRST+6*np.arange(d)) % d
        combined.update(np.bitwise_xor.reduce(tables[d][j], axis=1).tobytes())
    assert combined.hexdigest() == "43a7254168357174ef39bcc9e36050955cf5373a80204fe7c7d46364beb95a25"
    return tables


def inputs(u, group, tables):
    encoded = np.zeros((len(group), WIDTH), dtype=np.uint8)
    for d, table in tables.items():
        encoded ^= table[pow(2, u, d)*(FIRST+6*group) % d]
    return 2.*encoded-1


def likelihood(model, data, paths):
    """Multiply probabilities and add masses instead of working with log scores."""
    w, bias, out, offset = model
    sums = np.zeros((2, len(data)))
    for path in paths:
        probabilities = np.ones_like(sums)
        seen = np.zeros_like(data)
        for coords in path:
            hidden = np.tanh(seen@w+bias)
            margins = (hidden@out[:, :, coords]+offset[:, None, coords])*data[:, coords]
            probabilities /= (1+np.exp(-margins)).prod(axis=2)
            seen[:, coords] = data[:, coords]
        sums += probabilities
    return sums[1]/sums[0]


def count_draws(size, positives):
    """Counts of ordered draws without replacement, via a two-color urn."""
    counts = [1]
    for t in range(K):
        row = [0]*(t+2)
        for j, count in enumerate(counts):
            row[j] += count*(size-positives-t+j)
            row[j+1] += count*(positives-j)
        counts = row
    assert sum(counts) == prod(range(size-K+1, size+1))
    return counts


def main():
    ctx.threads = 1
    start = process_time()
    tables = build_by_multiplier()
    print("Tables and identity checks CPU", process_time()-start, flush=True)
    rng = [np.random.default_rng(seed) for seed in np.random.SeedSequence(SEED).spawn(7)]
    paths = np.array([rng[0].permutation(WIDTH).reshape(6, 4) for _ in range(4)])
    small = prime_table(2*LIMIT)
    rows = [row for row in forms(2*LIMIT) if small[row[0]] == row[0]]
    sieve = [row for row in rows if row[0] <= LIMIT]
    extra = [row for row in rows if row[0] > LIMIT]
    primorial = fmpz.primorial_ui(LIMIT)
    xs, ys, shuffled = [], [], []
    for u in TRAIN[0]:
        group = eligible(u, TRAIN[1], sieve, primorial)
        xs.append(inputs(u, group, tables))
        ys.append(truth(u, group))
        shuffled.append(rng[1].permutation(ys[-1]))
    data = np.vstack(xs)
    targets = np.concatenate(ys), np.concatenate(shuffled), data[:, 0] == data[:, 9]
    models = [fit(data, label, paths, rng[j+2]) for j, label in enumerate(targets)]
    pmf = np.array([1], dtype=object)
    hits = 0
    for k, (name, exponents, offset) in enumerate(SPLITS):
        digest = sha256()
        found = 0
        for u in exponents:
            group = eligible(u, offset, sieve, primorial)
            x = inputs(u, group, tables)
            orders = [group[np.argsort(-likelihood(model, x, paths), kind="stable")]
                      for model in models]
            random = rng[5+k].permutation(group)
            deep = random[deeper_mask(u, offset, extra)[random-offset]]
            for order in (group, *orders, random, deep):
                digest.update(np.asarray([u, len(order)], dtype="<u4").tobytes())
                digest.update(order.astype("<u4").tobytes())
            successes = sum(int(fmpz(candidate(u, i)).is_prime()) for i in orders[0][:K])
            found += successes
            positive = int(truth(u, group).sum())
            pmf = np.convolve(pmf, np.array(count_draws(len(group), positive), dtype=object))
        print(name, found, digest.hexdigest(), flush=True)
        assert digest.hexdigest() == EXPECTED[k] and found == [31, 18][k]
        hits += found
    total = sum(pmf)
    cdf = np.cumsum(pmf)
    interval = [next(j for j, count in enumerate(cdf) if count*40 >= q*total) for q in (1, 39)]
    mean = sum(j*count for j, count in enumerate(pmf))/total
    print("Total, expectation, lift, upper tail, central 95%", hits, mean, hits/mean,
          sum(pmf[hits:])/total, interval)
    print("CPU", process_time()-start)


if __name__ == "__main__":
    main()
