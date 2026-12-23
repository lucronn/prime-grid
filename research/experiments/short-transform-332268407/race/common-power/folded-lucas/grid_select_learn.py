"""Fit separate Fourier numerator weights, then freeze them on disjoint prime grids."""

from collections import Counter
from math import gcd, isqrt, prod, sqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_select_fourier import PRIMES, coefficients, reduced_grid, small_primes


def unit_spectrum(denominators):
    """Compute the local unit Gram matrix from pairwise frequency differences."""
    a, d = np.array([(a, d) for d in denominators for a in range(d) if gcd(a, d) == 1]).T
    denominator = np.outer(d, d)
    numerator = np.outer(a, d)-np.outer(d, a)
    period = denominator//np.gcd(numerator, denominator)
    table = np.zeros(period.max()+1)
    for k in np.unique(period):
        value = fmpz(int(k))
        table[k] = int(value.moebius_mu())/int(value.euler_phi())
    gram = table[period]
    if d.max() <= 15:
        length = prod(p for p in PRIMES if p in denominators)
        units = np.arange(length)
        units = units[np.gcd(units, length) == 1]
        waves = np.exp(2j*np.pi*(np.outer(units, a) % d)/d)
        explicit = waves.conj().T@waves/len(units)
        assert np.max(abs(gram-explicit)) < 1e-12

    phi = Counter(map(int, d))
    eigenvalues = np.linalg.eigvalsh(gram)
    predicted = []
    for t in denominators:
        value = t*sum(1/phi[m] for m in denominators if m % t == 0)
        multiplicity = prod(p-2 for p in PRIMES if t % p == 0)
        predicted.extend([value]*multiplicity)
    rank = len(predicted)
    predicted.extend([0.0]*(len(d)-rank))
    error = np.max(abs(np.sort(predicted)-eigenvalues))
    assert error < 1e-11
    assert abs(eigenvalues[-1]-sum(1/v for v in phi.values())) < 1e-11
    print("Unit spectrum: D, tags, rank, top, largest error",
          max(denominators), len(d), rank, eigenvalues[-1], error)
    return rank


def screened(labels):
    mask = np.ones(len(labels), dtype=bool)
    for p in PRIMES:
        mask &= labels % p != 0
    return mask


def classify(labels, step):
    """Independent progression sieve and direct primality test for each label."""
    alive = np.ones(len(labels), dtype=bool)
    for p in small_primes(isqrt(int(labels[-1]))):
        if step % p:
            alive[-int(labels[0])*pow(step, -1, p) % p::p] = False
    direct = np.fromiter((fmpz(int(n)).is_prime() for n in labels), bool)
    assert np.array_equal(alive, direct)
    return direct


def basis(d):
    """Real orthonormal change of coordinates on conjugate pairs."""
    if d == 1:
        return np.ones((1, 1))
    a = [i for i in range(1, d//2+1) if gcd(i, d) == 1]
    phase = 2*np.pi*(np.outer(np.arange(d), a) % d)/d
    return sqrt(2)*np.hstack((np.cos(phase), np.sin(phase)))


def symmetric(tables, weights):
    pieces = []
    for d, table in tables.items():
        v = np.zeros(table.shape[1])
        if d == 1:
            v[0] = weights[d]
        else:
            v[:len(v)//2] = sqrt(2)*weights[d]
        pieces.append(v)
    coeff = np.concatenate(pieces)
    return coeff/np.linalg.norm(coeff)


def synthesize(tables, labels, coeff):
    out = np.zeros((len(labels), coeff.shape[1]))
    pos = 0
    for d, table in tables.items():
        stop = pos+table.shape[1]
        out += (table@coeff[pos:stop])[labels % d]
        pos = stop
    assert pos == len(coeff)
    return out


def whiten(matrix):
    values, vectors = np.linalg.eigh(matrix)
    keep = values > values.max()*1e-10
    result = vectors[:, keep]/np.sqrt(values[keep])
    assert np.max(abs(result.T@matrix@result-np.eye(keep.sum()))) < 1e-8
    return result


def optimum(transform, target, reference):
    values, vectors = np.linalg.eigh(transform.T@target@transform)
    coeff = transform@vectors[:, -1]
    coeff /= np.linalg.norm(coeff)
    if coeff@reference < 0:
        coeff *= -1
    return coeff, values[-1]


def fit(tables, labels, primes, units, reference, expected_rank):
    size = len(reference)
    all_rows, screen, actual, null = [np.zeros((size, size)) for _ in range(4)]
    rng = np.random.default_rng(20261218)
    for start in range(0, len(labels), 1024):
        sub = slice(start, start+1024)
        data = np.hstack([table[labels[sub] % d] for d, table in tables.items()])
        all_rows += data.T@data
        valid = data[units[sub]]
        screen += valid.T@valid
        hits = data[primes[sub]]
        actual += hits.T@hits
        fake = valid[rng.choice(len(valid), len(hits), replace=False)]
        null += fake.T@fake

    raw = whiten(all_rows)
    survivors = whiten(screen)
    assert raw.shape[1] == size and survivors.shape[1] == expected_rank
    learned = {}
    for name, transform, target, base in (
        ("actual", raw, actual, all_rows),
        ("shuffle", raw, null, all_rows),
        ("screen fit", raw, screen, all_rows),
        ("conditional", survivors, actual, screen),
    ):
        coeff, value = optimum(transform, target, reference)
        assert abs((coeff@target@coeff)/(coeff@base@coeff)-value) < 1e-10
        print("Fit, objective, overlap with complete", name, value, coeff@reference)
        learned[name] = coeff
    return learned


def reallocate(step, capacity):
    """Select the cheapest complete groups while the tag budget permits."""
    ordered = sorted((int(fmpz(d).euler_phi()), d) for d in range(1, 3601, 2)
                     if gcd(d, step) == 1 and fmpz(d).moebius_mu())
    tables, weights = {}, {}
    for cost, d in ordered:
        if cost > capacity:
            assert cost <= 60
            break
        tables[d] = basis(d)
        capacity -= cost
        weights[d] = int(fmpz(d).moebius_mu())/cost
    print("Repacked count, maximum d, spare tags, control gain",
          len(tables), max(tables), capacity, sum(abs(v) for v in weights.values()))
    return tables, symmetric(tables, weights)


def projector(tables, step, length, limit):
    """Original radius, nearest supported frequency, and highest-energy tag for each bin."""
    a, d = np.array([(i, d) for d in tables for i in range(d) if gcd(i, d) == 1]).T
    beta = (a*step % d)/d
    order = np.argsort(beta)
    grid = np.arange(length)/length
    right = np.searchsorted(beta[order], grid)
    hi, lo = order[right % len(a)], order[right-1]
    bins = np.arange(length)
    residue = a*step % d
    gap_right = (residue[hi]*length-bins*d[hi]) % (length*d[hi])
    gap_left = (bins*d[lo]-residue[lo]*length) % (length*d[lo])
    idx = np.where(gap_right*d[lo] < gap_left*d[hi], hi, lo)
    delta = beta[idx]-grid
    assert max(tables) <= limit
    near = np.minimum(abs(delta), 1-abs(delta)) < 0.5/limit**2
    kernel = np.zeros(length, dtype=complex)
    nz = a[idx] != 0
    numerator = (a[idx[nz]]*step*length) % d[idx[nz]]
    kernel[nz] = np.expm1(2j*np.pi*numerator/d[idx[nz]])/(length*np.expm1(2j*np.pi*delta[nz]))
    kernel[0] = 1
    assert idx[0] == 0 and len(np.unique(idx)) == len(a)
    assert len(np.unique(idx[near])) == len(a)
    largest = np.zeros(length)
    best_idx = np.zeros(length, dtype=int)
    best_kernel = np.zeros(length, dtype=complex)
    phi = Counter(d)
    for j in range(len(a)):
        wave = np.exp(2j*np.pi*((bins*residue[j]) % d[j])/d[j])
        exact = np.fft.fft(wave)/length
        keep = idx == j
        assert np.max(abs(kernel[keep]-exact[keep])) < 1e-10
        magnitude = abs(exact)/phi[d[j]]
        better = magnitude > largest
        best_idx[better] = j
        best_kernel[better] = exact[better]
        largest[better] = magnitude[better]
    return a, d, idx, kernel, near, best_idx, best_kernel


def project(tables, transform, coeff, first):
    a, d, idx, kernel, near, best_idx, best_kernel = transform
    tags = np.empty(len(a), complex)
    pos = 0
    for q, table in tables.items():
        size = table.shape[1]
        if q == 1:
            tags[pos] = coeff[pos]
        else:
            mid = pos+size//2
            values = (coeff[pos:mid]-1j*coeff[mid:pos+size])/sqrt(2)
            tags[pos:mid] = values
            tags[mid:pos+size] = values[::-1].conj()
        pos += size
    assert abs(np.linalg.norm(tags)-1) < 1e-12
    phase = np.exp(2j*np.pi*((first*a) % d)/d)
    data = (tags*phase)[idx]*kernel
    largest = (tags*phase)[best_idx]*best_kernel
    waves = np.fft.ifft(np.stack([data*near, data, largest]), norm="ortho", axis=1)
    return abs(waves)**2


def summarize(name, samples, methods, projected):
    print(name, "labels, survivors, primes", *(sum(s[i] for s in samples) for i in (0, 1, 2)))
    stats = np.sum([s[3] for s in samples], axis=0)
    total, surviving, prime, excess, variance = stats
    print("Method, all-label probability, survivor probability, conditional excess z")
    for i, method in enumerate(methods):
        z = excess[i]/sqrt(variance[i]) if variance[i] > 1e-16 else 0
        print(method, *(round(x, 7) for x in (prime[i]/total[i], prime[i]/surviving[i], z)))
    print("Projected joint/returned pairs: radius, nearest, complete-energy map")
    rates = np.mean([s[4] for s in samples], axis=0)
    for method, (returned, hits) in zip(projected, rates, strict=True):
        print(method, np.round(np.column_stack([hits, hits/returned]).ravel(), 7))


def experiment():
    labels, step, primes = reduced_grid()
    assert np.array_equal(primes, classify(labels, step))
    for bits in (3, 4, 5, 6):
        pairs, _, reference, _, _ = coefficients(bits, step, labels)
        weights = {d: w for _, d, w in pairs}
        rank = unit_spectrum(list(weights))

    tables = {d: basis(d) for d in weights}
    original = symmetric(tables, weights)
    exact = symmetric(tables, {d: int(fmpz(d).moebius_mu())/int(fmpz(d).euler_phi())
                               for d in weights})
    assert np.max(abs(synthesize(tables, labels, original[:, None])[:, 0]-reference)) < 1e-10
    learned = fit(tables, labels, primes, screened(labels), exact, rank)
    packed_tables, packed = reallocate(step, len(original))
    transforms = [projector(tables, step, len(labels), 63),
                  projector(packed_tables, step, len(labels), max(packed_tables))]

    def block(offset):
        values = labels+offset*len(labels)*step
        return values, classify(values, step)

    tune, truth = block(1)
    mix = np.linspace(0, 1, 17)
    candidates = np.outer(exact, 1-mix)+np.outer(learned["actual"], mix)
    power = synthesize(tables, tune, candidates)**2
    chosen = np.argmax(power[truth].sum(axis=0)/power.sum(axis=0))
    blend = candidates[:, chosen]/np.linalg.norm(candidates[:, chosen])
    print("Selected blend, learned share before normalization", mix[chosen])
    methods = ["uniform", "original", "complete", *learned, "blend", "repacked"]
    matrix = np.column_stack([original, exact, *learned.values(), blend])
    projected = {"original": original, "complete": exact, "actual": learned["actual"],
                 "blend": blend, "repacked": packed}

    def measure(values, truth):
        units = screened(values)
        assert units[truth].all()
        power = np.column_stack([np.ones(len(values)), synthesize(tables, values, matrix),
                                 synthesize(packed_tables, values, packed[:, None])])**2
        n, h = units.sum(), truth.sum()
        total = power.sum(axis=0)
        surviving = power[units].sum(axis=0)
        prime = power[truth].sum(axis=0)
        excess = prime-(h/n)*surviving
        centered = power[units]-power[units].mean(axis=0)
        variance = h*(n-h)/(n*(n-1))*(centered**2).sum(axis=0)
        stats = np.array([total, surviving, prime, excess, variance])
        finite = []
        for method, coeff in projected.items():
            is_packed = method == "repacked"
            waves = project(packed_tables if is_packed else tables, transforms[is_packed],
                            coeff, int(values[0]))
            assert np.max(waves.sum(axis=1)) <= 1+1e-10
            if method in ("complete", "repacked"):
                assert waves[2].sum() >= waves[1].sum() >= waves[0].sum()
            finite.append([waves.sum(axis=1), waves[:, truth].sum(axis=1)])
        return len(values), n, h, stats, np.array(finite)

    train = measure(labels, primes)
    assert abs(train[4][0, 1, 0]-0.3254) < 0.0001
    summarize("Training", [train], methods, projected)
    near = [measure(*block(i)) for i in range(2, 6)]
    far = [measure(*block(i)) for i in range(16, 20)]
    for name, samples in (("Adjacent", near), ("Distant", far), ("All held out", near+far)):
        summarize(name, samples, methods, projected)


if __name__ == "__main__":
    start = process_time()
    ctx.threads = 1
    experiment()
    print("CPU seconds", round(process_time()-start, 3))
