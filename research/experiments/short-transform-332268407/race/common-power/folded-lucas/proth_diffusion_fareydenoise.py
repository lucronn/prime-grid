"""Exact denoising for linear group indices with noisy parity answers."""

from hashlib import sha256
from time import process_time

from proth_diffusion_fareyrounds import N, arb, coefficient, ctx, even, false_bound, lower, np, singleton

BITS = 18
CHECKS = 16
WIDTH = BITS+CHECKS
PARITY = [int.from_bytes(sha256(f"prime-batch-v1-{j}".encode("ascii")).digest()[:2], "little")
          for j in range(BITS)]
COLUMNS = PARITY + [1 << j for j in range(CHECKS)]


def syndrome(word):
    result = 0
    while word:
        lowest = word & -word
        result ^= COLUMNS[lowest.bit_length()-1]
        word ^= lowest
    return result


def encode(index):
    assert 0 <= index < 1 << BITS
    return index | (syndrome(index) << BITS)


def leaders():
    """Minimum-weight flip mask for every syndrome, keeping the first minimizer."""
    rows = np.arange(1 << CHECKS, dtype=np.uint32)
    masks = np.zeros(rows.size, dtype=np.uint64)
    cost = np.full(rows.size, WIDTH+1, dtype=np.uint8)
    cost[0] = 0
    for j, col in enumerate(COLUMNS):
        source = rows ^ col
        use = cost[source]+1 < cost
        masks[use] = masks[source[use]] | (1 << j)
        cost[use] = cost[source[use]]+1
    assert np.all(cost <= CHECKS)
    assert np.array_equal(np.bitwise_count(masks), cost)
    for target, word in enumerate(masks):
        assert syndrome(int(word)) == target
    return masks, [int(v) for v in np.bincount(cost)]


def decode(word, masks):
    return word ^ int(masks[syndrome(word)])


def routed(m, p, flip):
    """Probability of a singleton in the selected quarter, allowing routing errors."""
    x = even(m, p)
    z = 1-2*flip
    factor = 1+z**2*x+2*z*(1-z)*x**2+2*z**2*x**3
    return singleton(m, p)*factor


def probability(hist):
    # Total MAP success at flip rate 1/20. Each syndrome contributes one error vector.
    numerator = sum(count*19**(WIDTH-j) for j, count in enumerate(hist))
    rate = arb(numerator)/20**WIDTH
    print("Syndromes by distance", hist)
    print("Correct final word", rate.str(16), "exact numerator", numerator)
    k = 12
    m = k << BITS
    clean_bit = arb(19)/20
    for mean in ("1.5", "1.78825", "2.2"):
        good = lower(m, arb(mean)/N)
        debt = false_bound(4*m)
        coded = good*clean_bit**2*rate-debt
        plain = good*clean_bit**20-debt
        print("Mean, uncoded and coded guarantees", mean, plain.str(14), coded.str(14))
        picked = routed(m, arb(mean)/N, 1-clean_bit)
        assert routed(m, arb(mean)/N, arb(0)).overlaps(good)
        full = picked*rate-debt
        assert full > arb("0.5")
        print("Counting successful routing errors, uncoded and coded",
              (picked*clean_bit**BITS-debt).str(14), full.str(14))
    assert COLUMNS[7] == COLUMNS[33]
    per_term = (1-(arb(9)/10)**(arb(2)/m))/2
    p = arb("1.78825")/N
    need = 1-(arb(1)/2)**(arb(1)/k)
    ratio = p*(1-need)/(need*(1-p))
    print("Per-contribution error limit, false-positive per sensitivity cap",
          per_term.str(15), ratio.str(15))
    print("T4 seconds per answer if charged individually", 1_635_000/(WIDTH+2))


def controls(masks):
    # True parity evaluated by direct series on the reduced arithmetic examples.
    rng = np.random.default_rng(2026121791)
    raw = []
    for u, length in ((8, 8), (9, 16), (10, 32)):
        raw.extend(coefficient(29*((1+6*i) << (u-1))**2) for i in range(length))
    flags = np.array(raw, dtype=bool)
    assert flags.sum() == 12
    words = np.array([encode(int(v)) for v in rng.integers(0, 1 << BITS, size=len(raw))],
                     dtype=np.uint64)
    batch = int(np.bitwise_xor.reduce(words[flags]))
    assert encode(batch % (1 << BITS)) == batch
    # Toggling one input gives another valid codeword, undetectable in every case here.
    for item in words:
        assert item and decode(batch ^ int(item), masks) == batch ^ int(item)
    n = 4096
    errors = np.zeros(n, dtype=np.uint64)
    step = (1-0.9**0.25)/2
    for _ in range(4):
        for j in range(WIDTH):
            errors ^= (rng.random(n) < step).astype(np.uint64) << j
    trials = [batch ^ int(z) for z in errors]
    corrected = [decode(y, masks) for y in trials]
    hits = sum(result == batch for result in corrected)
    # Direct posterior mode via enumeration, allowing equal-probability ties.
    book = np.arange(1 << BITS, dtype=np.uint64)
    for j, value in enumerate(PARITY):
        book ^= ((book >> j) & 1)*(value << BITS)
    for y, result in zip(trials[:16], corrected[:16], strict=True):
        assert syndrome(result) == 0
        assert (result ^ y).bit_count() == int(np.bitwise_count(book ^ y).min())
    print("Four-step trials, decoded exactly, shared flips missed, exhaustive modes",
          n, hits, len(raw), 16)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    leaders_by_syndrome, counts = leaders()
    built = process_time()
    probability(counts)
    controls(leaders_by_syndrome)
    print("Table CPU and total CPU", built-start, process_time()-start)
