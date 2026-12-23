"""Preregistered exact bit-flip ranking on three disjoint determinant-58 blocks."""

from fractions import Fraction
from hashlib import sha256
from time import process_time

# Sets one-thread limits before loading NumPy and FLINT.
from proth_diffusion_model import PERIODS, ctx, fmpz, np, planted_bit
from proth_diffusion_discrete import diffuse, evaluate
from proth_diffusion_fareypool import FIRST, LIMIT, forms, labels, prime_table


BITS = 12
SIZE = 1 << BITS
TRAIN = range(32, 48)
TESTS = (("First test", range(64, 80), 1 << 24),
         ("Replication", range(96, 112), 1 << 25))


def candidate(u, t):
    s = FIRST+6*int(t)
    multiplier = 29*s*s
    assert multiplier < 1 << (2*u+1)
    return 1+(multiplier << (2*u+1))


def eligible(u, offset, prime_rows, primorial):
    """Sieve a complete block using the two archive progressions per split prime."""
    live = bytearray([1])*SIZE
    for p, b, c in prime_rows:
        for start in labels(p, b, c, u, FIRST+6*offset):
            if start < SIZE:
                live[start::p] = bytes((SIZE-1-start)//p+1)
    for j in [*range(0, SIZE, 127), SIZE-1]:
        assert bool(live[j]) == (primorial.gcd(candidate(u, offset+j)) == 1)
    return offset+np.flatnonzero(np.frombuffer(live, dtype=np.uint8))


def truth(u, indices):
    """The base-three Proth criterion is necessary and sufficient on this family."""
    hits = np.empty(len(indices), dtype=bool)
    for j, t in enumerate(indices):
        n = fmpz(candidate(u, t))
        assert n % 24 == 17
        hits[j] = pow(fmpz(3), (n-1)//2, n) == n-1
        if j % 101 == 0:
            assert bool(n.is_prime()) == hits[j]
    return hits


def train(rows, primorial):
    counts = np.zeros((3, len(TRAIN), SIZE), dtype=np.uint8)
    for j, u in enumerate(TRAIN):
        group = eligible(u, 0, rows, primorial)
        counts[0, j, group] = 1
        counts[1, j, group] = truth(u, group)
        counts[2, j, group] = planted_bit(u, group)
    model = diffuse(counts, BITS)
    assert np.array_equal(model.sum(axis=2), counts.sum(axis=2)*4**BITS)
    for target in (0, 3141, SIZE-1):
        kernel = np.array([3**(BITS-(target ^ i).bit_count()) for i in range(SIZE)])
        assert np.array_equal(model[:, :, target], counts @ kernel)
    print("Train eligible, primes and odd labels", counts.sum(axis=(1, 2)))
    return model


def predict(model, u, group):
    """Compute the two exact weighted posteriors using m=2u+1."""
    weights = np.array([1 << sum(2*(u-v) % p == 0 for p in PERIODS) for v in TRAIN])
    mass, hits, planted = (model[:, :, group % SIZE]*weights[None, :, None]).sum(axis=1)
    for positives in (hits, planted):
        scores = [Fraction(int(h), int(n)) for h, n in zip(positives, mass)]
        order = sorted(range(len(group)), key=scores.__getitem__, reverse=True)
        yield group[order]


def rankings(name, exponents, offset, model, rows, primorial):
    ranked = [[], []]
    digests = [sha256(), sha256()]
    for u in exponents:
        group = eligible(u, offset, rows, primorial)
        for i, order in enumerate(predict(model, u, group)):
            ranked[i].append((u, order))
            digests[i].update(np.asarray([u, len(order), *order], dtype="<u4").tobytes())
    print(name, "SHA-256 primes and planted", *(d.hexdigest() for d in digests), flush=True)
    return name, ranked


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    table = prime_table(LIMIT)
    rows = [(p, b, c) for p, b, c in forms(LIMIT) if table[p] == p]
    assert len(rows) == len({p for p, b, c in rows})
    primorial = fmpz.primorial_ui(LIMIT)
    model = train(rows, primorial)
    trained = process_time()
    batches = [rankings(*split, model, rows, primorial) for split in TESTS]
    ranked = process_time()
    for name, (prime_order, planted_order) in batches:
        evaluate(prime_order, truth, name+" primes")
        evaluate(planted_order, planted_bit, name+" planted")
    end = process_time()
    print("CPU seconds setup and train, ranking with sieve, evaluation, total",
          *(round(v, 4) for v in (trained-start, ranked-trained, end-ranked, end-start)))
