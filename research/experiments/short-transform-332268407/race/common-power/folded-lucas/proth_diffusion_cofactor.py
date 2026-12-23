"""Test factor replacement diffusion on archived and reduced Proth numbers."""

from fractions import Fraction
from hashlib import sha256
from time import process_time

from proth_diffusion_model import candidate, ctx, fmpz, np, trial_primes, truth, uniform_pmf
from proth_diffusion_signheat import CELLS, MODULI, signatures
from proth_cm58wrapwalsh import walsh
from proth_diffusion_graph import chunks, random_reference
from proth_eta import COUNT, EXPONENT
from proth_eta_band31 import DIGEST, FILE, LIVE, current_mask

SIZE = 8192
PICKS = 32
BLOCKS = (
    ("Test", range(151, 215, 2), 142_700_317),
    ("Replication", range(341, 405, 2), 168_012_881),
)


def products(m, k):
    # signatures() encodes squares as one. Nonsquares as one make the map additive.
    return signatures(m, k.astype(np.int64)) ^ (CELLS - 1)


def divisors(primes):
    result = np.zeros(len(primes), dtype=np.uint16)
    for bit, modulus in enumerate(MODULI):
        lookup = np.full(modulus, 1 << bit, dtype=np.uint16)
        lookup[np.arange(1, modulus)**2 % modulus] = 0
        residues = primes % modulus
        assert residues.all()
        result |= lookup[residues]
    return result


def unequal(x):
    return ((x ^ (x >> 9)) & 1).astype(bool)


def counts(values):
    result = np.zeros(CELLS, dtype=np.int64)
    for piece in chunks(len(values)):
        result += np.bincount(values[piece], minlength=CELLS)
    return result


def convolve(left, right):
    """XOR convolution via exact Walsh arithmetic, checked in individual cells."""
    assert int(left.sum()) * int(right.sum()) * CELLS < 1 << 62
    a, b = left.copy(), right.copy()
    walsh(a)
    walsh(b)
    result = a * b
    walsh(result)
    assert not (result % CELLS).any()
    result //= CELLS
    cells = np.arange(CELLS)
    for x in (0, 1, 513, 12345, result.argmin(), result.argmax()):
        assert result[x] == left @ right[cells ^ x]
    assert result.min() >= 0 and result.sum() == left.sum() * right.sum()
    return result


def mixing(factors):
    spectrum = factors.copy()
    walsh(spectrum)
    size = int(spectrum[0])
    rho = int(abs(spectrum[1:]).max()) / size
    twice = convolve(factors, factors)
    error = (CELLS * int(twice[0]) - size**2) / size**2
    assert twice[0] == twice.max()
    print("Factor noise: peak nonconstant eigenvalue", rho,
          "max relative error after two draws", error,
          "bound after three", rho * error)


def reverse_limits(total, events):
    """Exact ceilings for arbitrary endpoint choice followed by exact reversal."""
    rows = np.fromfile(FILE, dtype="<u4").reshape(-1, 2)
    assert sha256(rows).hexdigest() == DIGEST
    step = counts(divisors(rows[:, 1])).astype(object)
    # Arbitrary precision keeps the weighted sums exact through three steps.
    delta = np.zeros(CELLS, dtype=np.int64)
    delta[0] = 1
    signal = np.stack((delta, total, total-events)).astype(object)
    for row in signal:
        walsh(row)
    walsh(step)
    n, remaining = int(total.sum()), int(total.sum()-events.sum())
    assert total.min() > 0
    for depth in range(1, 4):
        signal *= step
        outputs = signal.copy()
        for row in outputs:
            walsh(row)
        assert not (outputs % CELLS).any()
        kernel, population, survive = outputs // CELLS
        assert kernel.sum() == len(rows)**depth and min(population) > 0
        # All clean signatures occur. For the biggest individual mass choose
        # the least populated endpoint and a signature at the peak of the kernel.
        peak = Fraction(n*max(kernel), min(population))
        # An oracle allowed to know the whole band can pick the best endpoint.
        best = max(range(CELLS), key=lambda j: Fraction(survive[j], population[j]))
        oracle = Fraction(n*survive[best], remaining*population[best])
        assert 1 <= oracle <= peak
        for z in (best, population.argmin()):
            weights = kernel[np.arange(CELLS) ^ z]
            assert weights @ total == population[z]
            assert weights @ (total-events) == survive[z]
        print("Reverse depth, max lift for any event, best band survival lift",
              depth, float(peak), float(oracle), "exact peak", peak)


def fit(total, first):
    second = total ^ first
    factors = counts(first)
    mixing(factors)
    risk = convolve(factors, counts(second))
    relative = risk / risk.mean()
    print("Training rows, recombined density relative to uniform",
          len(total), relative.min(), relative.max())
    keep = ~unequal(first) & ~unequal(second)
    control = convolve(counts(first[keep]), counts(second[keep]))
    assert not control[unequal(np.arange(CELLS))].any()
    return risk, control


def ranks(scores):
    return np.argsort(scores, kind="stable").argsort().astype(np.uint16)


def archive_model():
    raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    t, p = np.frombuffer(raw, dtype="<u4").reshape(-1, 2).T
    risk, control = fit(products(EXPONENT, 2 + 3*t), divisors(p))
    for pos in range(0, len(p), 101):
        q = int(p[pos])
        assert (1 + (2 + 3*int(t[pos])) * pow(2, EXPONENT, q)) % q == 0
    return risk, control


def extract(packed, size, start=0):
    """Decode a packed candidate mask in order, retaining the original index."""
    labels = np.empty(size, dtype="<u4")
    offset = 0
    for piece in chunks(len(packed)):
        local = np.flatnonzero(np.unpackbits(packed[piece], bitorder="little"))
        labels[offset:offset+len(local)] = start + local + 8*piece.start
        offset += len(local)
    assert offset == size
    codes = np.empty(size, dtype=np.uint16)
    for piece in chunks(size):
        codes[piece] = products(EXPONENT, 2 + 3*labels[piece])
    return labels, codes


def archive_freeze():
    risk, control = archive_model()
    packed = np.frombuffer(current_mask(), dtype=np.uint8)
    labels, codes = extract(packed, LIVE)
    digest = sha256(labels)
    for scores in (risk, control):
        digest.update(scores.astype("<i8"))
    digest.update(codes.astype("<u2"))
    assert digest.hexdigest() == "4d73e6ed0923001554067ff455642a19f224aff024c31068898cb0f224c09d2b"
    print("Archive freeze SHA-256", digest.hexdigest())
    return labels, codes, risk, control


def archive_evaluate(labels, codes, risk, control):
    from proth_eta_band34 import DIGEST as expected_hash, FILE as later_file

    raw = later_file.read_bytes()
    assert sha256(raw).hexdigest() == expected_hash
    words = np.frombuffer(raw, dtype="<u8")
    later = np.unique((words % COUNT).astype("<u4"))
    index = np.searchsorted(labels, later)
    hit = np.zeros(len(labels), dtype=bool)
    inside = index < len(labels)
    match = labels[index[inside]] == later[inside]
    hit[index[inside][match]] = True
    h = int(hit.sum())
    assert h == 463_838
    score_actual(codes, hit, risk, control)


def score_actual(codes, hit, risk, control):
    n, h = len(codes), int(hit.sum())
    total, events = counts(codes), counts(codes[hit])
    order = np.argsort(risk, kind="stable")
    misses = (total - events)[order]
    earlier = misses.cumsum() - misses
    wins = events[order] @ (2*earlier + misses)
    print("Hits, size, AUC (ties by code)", h, n, wins / (2*h*(n-h)))
    print("Cell population min/max", total.min(), total.max())
    print("Lowest score population", total[order[0]])
    for k in (n//100, n//110_000):
        pos = int(np.searchsorted(total[order].cumsum(), k))
        cutoff = order[pos]
        whole = int(total[order[:pos]].sum())
        edge = np.flatnonzero(codes == cutoff)[:k-whole]
        observed = int(events[order[:pos]].sum() + hit[edge].sum())
        values, pmf, limits = random_reference(n, h, k)
        print("Safest", k, "observed", observed, "expected", k*h/n,
              "central 95%", limits, "lower tail", pmf[values <= observed].sum())
    safe = unequal(np.arange(CELLS))
    first_wrong = int(np.flatnonzero(~safe[np.argsort(control, kind="stable")])[0])
    assert total[np.argsort(control, kind="stable")[:first_wrong]].sum() >= n//100
    print("Planted safe in first 1%", n//100)
    reverse_limits(total, events)


def sieve(m, offset, primes):
    """Keep all interval witnesses on the population surviving the first cutoff."""
    early = bytearray([1])*SIZE
    records = []
    for p in primes:
        root = (-(5 + pow(2, -m, p))*pow(6, -1, p) - offset) % p
        if root >= SIZE:
            continue
        if p <= 4096:
            early[root::p] = bytes(1 + (SIZE-1-root)//p)
        else:
            records.extend((i, p) for i in range(root, SIZE, p) if early[i])
    local, factors = np.asarray(records, dtype=np.int64).T
    remaining = np.frombuffer(early, dtype=np.uint8)
    remaining[local] = 0
    labels = offset + np.flatnonzero(remaining)
    full = products(m, 6*(offset + local) + 5)
    first = divisors(factors)
    for j in range(0, len(records), 47):
        cofactor, remainder = divmod(candidate(m, offset + local[j]), int(factors[j]))
        check = sum((pow(cofactor, (p-1)//2, p) == p-1) << i
                    for i, p in enumerate(MODULI))
        assert remainder == 0 and check == int(full[j] ^ first[j])
    return labels, full, first


def freeze(block, primes):
    name, exponents, offset = block
    groups, totals, factors = [], [], []
    for m in exponents:
        labels, full, first = sieve(m, offset, primes)
        groups.append((m, labels))
        totals.append(full)
        factors.append(first)
    risk, control = fit(np.concatenate(totals), np.concatenate(factors))
    order, planted = ranks(risk), ranks(control)
    digest = sha256()
    frozen = []
    for m, labels in groups:
        codes = products(m, 6*labels + 5)
        picks = np.argsort(order[codes], kind="stable")[:PICKS]
        checks = np.argsort(planted[codes], kind="stable")[:PICKS]
        assert unequal(codes[checks]).all()
        digest.update(np.array([m, *labels[picks], *labels[checks]], dtype="<u4"))
        frozen.append((m, labels, picks))
    print(name, "frozen SHA-256", digest.hexdigest(), "planted", PICKS*len(groups))
    return name, frozen


def evaluate(name, groups):
    law = np.array([1.0])
    observed = positives = population = 0
    for m, labels, indices in groups:
        prime = truth(m, labels)
        for index in indices:
            assert bool(fmpz(candidate(m, labels[index])).is_prime()) == prime[index]
        successes = int(prime.sum())
        law = np.convolve(law, uniform_pmf(len(labels), successes, PICKS))
        observed += int(prime[indices].sum())
        positives += successes
        population += len(labels)
    mean = float(law @ np.arange(len(law)))
    assert abs(law.sum() - 1) < 1e-10
    print(name, "primes/population", positives, population, "picks", PICKS*len(groups),
          "selected primes", observed, "expected", mean, "upper tail", law[observed:].sum())
    return law, observed


def main():
    ctx.threads = 1
    start = process_time()
    archive = archive_freeze()
    primes = trial_primes()
    frozen = [freeze(block, primes) for block in BLOCKS]
    print("CPU through freeze", process_time()-start, flush=True)
    archive_evaluate(*archive)
    combined, n = np.array([1.0]), 0
    for name, groups in frozen:
        law, observed = evaluate(name, groups)
        combined = np.convolve(combined, law)
        n += observed
    expected = combined @ np.arange(len(combined))
    limits = np.searchsorted(combined.cumsum(), [0.025, 0.975])
    print("Combined", n, "expected", expected, "central 95%", limits,
          "upper tail", combined[n:].sum(), "CPU", process_time()-start)


if __name__ == "__main__":
    main()

