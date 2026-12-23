"""Diffuse known primality labels through small quadratic characters."""

from fractions import Fraction
from hashlib import sha256
from time import process_time

# Apply single-thread limits before importing numerical backends.
from proth_diffusion_model import (
    LIMIT, TRAIN, candidate, ctx, fmpz, np, survivors, trial_primes, truth, uniform_pmf,
)
from proth_diffusion_cm import cm_mask
from proth_diffusion_discrete import diffuse
from proth_eta import EXPONENT


MODULI = tuple(p for p in trial_primes() if p <= 59)
BITS = len(MODULI)
CELLS = 1 << BITS
PICKS = 32
FRESH = range(811, 874, 2)
OFFSET = 1 << 22


def signatures(m, multipliers):
    """Bit i records a nonzero square modulo the corresponding prime."""
    result = np.zeros(len(multipliers), dtype=np.uint16)
    for i, p in enumerate(MODULI):
        squares = np.zeros(p, dtype=np.uint16)
        squares[np.arange(1, p)**2 % p] = 1 << i
        residues = (1 + multipliers * pow(2, m, p)) % p
        assert residues.all()
        result |= squares[residues]
    return result


def planted(codes):
    return (codes % 4 == 0) | (codes % 4 == 3)


def fit(primes, primorial, rng):
    counts = np.zeros((4, CELLS), dtype=np.int64)
    for m in TRAIN:
        labels = survivors(m, primes, primorial)
        codes = signatures(m, 6*labels+5)
        target = truth(m, labels)
        counts[0] += np.bincount(codes, minlength=CELLS)
        for row, mask in enumerate((target, rng.permutation(target), planted(codes)), 1):
            counts[row] += np.bincount(codes[mask], minlength=CELLS)
    print("Training counts", counts.sum(axis=1))
    masses = diffuse(counts, BITS)
    assert np.array_equal(masses.sum(axis=1), counts.sum(axis=1) * 4**BITS)
    for center in (0, 167, CELLS-1):
        assert np.array_equal(masses[:, center], counts @ weights(center))
    return masses


def weights(center):
    return np.array([3**(BITS-(center ^ code).bit_count()) for code in range(CELLS)])


def rank(masses, primorial, rng):
    frozen = []
    digest = sha256()
    sieve_cpu = rank_cpu = 0
    for m in FRESH:
        start = process_time()
        labels = np.array([t for t in range(OFFSET, OFFSET+2048)
                           if primorial.gcd(candidate(m, t)) == 1])
        assert 6*int(labels[-1])+5 < 1 << m and len(labels) >= PICKS
        sieve_cpu += process_time()-start
        start = process_time()
        codes = signatures(m, 6*labels+5)
        ties = rng.permutation(len(labels))
        selected = []
        for row in masses[1:]:
            scores = [Fraction(int(row[x]), int(masses[0, x])) for x in codes]
            order = sorted(ties, key=scores.__getitem__, reverse=True)
            selected.append(order[:PICKS])
        digest.update(np.asarray([m, *labels[np.ravel(selected)]], dtype="<u4").tobytes())
        frozen.append((m, labels, codes, selected))
        rank_cpu += process_time()-start
    print("Held-out sieve, ranking CPU", sieve_cpu, rank_cpu)
    print("Selections SHA-256", digest.hexdigest(), flush=True)
    return frozen


def evaluate(frozen, rng):
    data = [[], [], []]
    for m, labels, codes, selected in frozen:
        positives = truth(m, labels)
        for i in selected[0]:
            assert bool(fmpz(candidate(m, labels[i])).is_prime()) == positives[i]
        for rows, pick, target in zip(data, selected, (positives, positives, planted(codes))):
            rows.append((len(labels), int(target.sum()), int(target[pick].sum())))
    draws = rng.integers(len(frozen), size=(20000, len(frozen)))
    for name, rows in zip(("Prime", "Shuffled", "Planted"), data):
        pmf = np.ones(1)
        for n, hits, _ in rows:
            pmf = np.convolve(pmf, uniform_pmf(n, hits, PICKS))
        n, hits, found = np.array(rows).T
        actual = int(found.sum())
        expected = PICKS*hits/n
        assert abs(pmf.sum()-1) < 1e-12
        assert abs(pmf @ np.arange(len(pmf))-expected.sum()) < 1e-9
        lifts = found[draws].sum(axis=1)/expected[draws].sum(axis=1)
        print(name, "survivors, total positives, selected, hits, expected",
              n.sum(), hits.sum(), len(rows)*PICKS, actual, expected.sum())
        print("Lift, interval, upper tail, recall", actual/expected.sum(),
              np.quantile(lifts, [0.025, 0.975]), pmf[actual:].sum(), actual/hits.sum())


def archive():
    """Count the actual 2+3t multipliers, including those that are even."""
    packed = np.frombuffer(cm_mask(), dtype=np.uint8)
    counts = np.zeros(CELLS, dtype=np.int64)
    step = 1 << 16
    for i in range(0, len(packed), step):
        labels = 8*i + np.flatnonzero(np.unpackbits(packed[i:i+step], bitorder="little"))
        codes = signatures(EXPONENT, 2+3*labels)
        counts += np.bincount(codes, minlength=CELLS)
        # Direct Euler-criterion spot checks with Python integers.
        for t, code in zip(labels[:2], codes[:2]):
            n = 2+3*int(t)
            for j, p in enumerate(MODULI):
                symbol = pow(1+n*pow(2, EXPONENT, p), (p-1)//2, p)
                assert symbol == (1 if int(code) >> j & 1 else p-1)
    total = int(counts.sum())
    assert total == 4_798_585 and counts.min() > 0
    print("Sizes, sparsest code and clean lift bound",
          counts.min(), counts.max(), counts.argmin(), total/int(counts.min()))
    mass = diffuse(counts, BITS)
    assert int(mass.sum()) == total * 4**BITS
    center = int(mass.argmin())
    assert mass[center] == counts @ weights(center)
    print("Noisy center, minimum mass, lift bound",
          center, mass[center], (total*3**BITS)/int(mass[center]))


if __name__ == "__main__":
    ctx.threads = 1
    assert BITS == 15
    start = process_time()
    shuffle, ties, resample = map(np.random.default_rng, np.random.SeedSequence(20261220).spawn(3))
    primorial = fmpz.primorial_ui(LIMIT)
    model = fit(trial_primes(), primorial, shuffle)
    print("Training CPU", process_time()-start)
    frozen = rank(model, primorial, ties)
    before = process_time()
    evaluate(frozen, resample)
    print("Evaluation CPU", process_time()-before)
    before = process_time()
    archive()
    print("Archive CPU, total CPU", process_time()-before, process_time()-start)
