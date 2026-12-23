"""Rank Proth sieve survivors by the denoised geometry of their neighbors."""

import argparse
from hashlib import sha256
from time import process_time

from proth_diffusion_model import LIMIT, candidate, ctx, fmpz, np, trial_primes, uniform_pmf
from proth_diffusion_discrete import diffuse
from proth_diffusion_graph import random_reference
from proth_diffusion_prothpath import PICKS, proth, report, sieve
from proth_eta_band31 import LIVE, current_mask

SEED = 202612170913
TRAIN = range(115, 179, 2), 19_402_871
BLOCKS = (
    ("Test", range(231, 327, 2), 47_406_949),
    ("Replication", range(459, 555, 2), 93_104_557),
)
RADIUS = 7
BITS = 2*RADIUS
CELLS = 1 << BITS
CONFIRM_ROWS = (*range(181, 231, 2), *range(327, 459, 2))
CONFIRM_OFFSETS = (126_487_039, 148_505_371, 170_884_013, 193_748_549, 218_401_223)
REPEAT_OFFSETS = tuple(250_147_303 + j*10_000_019 for j in range(16))


def neighborhoods(labels, threshold):
    """The fourteen successive inter-survivor gaps centered on each interior label."""
    gaps = (np.diff(labels) > threshold).astype(np.uint16)
    codes = np.zeros(len(labels)-BITS, dtype=np.uint16)
    for j in range(BITS):
        codes |= gaps[j:j+len(codes)] << j
    for i in (0, len(codes)//2, len(codes)-1):
        word = sum(1 << k for k in range(BITS)
                   if int(labels[i+k+1])-int(labels[i+k]) > threshold)
        assert int(codes[i]) == word
    return codes


def planted(codes):
    return ((codes >> (RADIUS-1)) & 1) == ((codes >> RADIUS) & 1)


def train(primes, primorial, rng):
    rows, offset = TRAIN
    hist = np.zeros((4, CELLS), dtype=np.int64)
    for m in rows:
        group = sieve(m, offset, primes, primorial)
        codes = neighborhoods(group, 4)
        target = proth(m, group[RADIUS:-RADIUS])
        for h, selected in zip(hist, (codes, codes[target], codes[rng.permutation(target)],
                                      codes[planted(codes)]), strict=True):
            h += np.bincount(selected, minlength=CELLS)
    print("Training totals", hist.sum(axis=1))
    smooth = diffuse(hist, BITS)
    assert np.array_equal(smooth.sum(axis=1), hist.sum(axis=1)*4**BITS)
    for word in (0, 1, 1234, CELLS-1):
        weights = np.array([3**(BITS-(word^j).bit_count()) for j in range(CELLS)])
        assert np.array_equal(smooth[:, word], hist @ weights)
    return smooth[1:]/smooth[0]


def freeze(block, model, primes, primorial, rng):
    name, rows, offset = block
    batches = []
    times = np.zeros(3)
    digest = sha256()
    for m in rows:
        start = process_time()
        labels = sieve(m, offset, primes, primorial)
        group = labels[RADIUS:-RADIUS]
        sieved = process_time()
        codes = neighborhoods(labels, 4)
        first = np.argsort(-model[0, codes], kind="stable")[:PICKS]
        scored = process_time()
        random = rng.permutation(len(group))[:PICKS]
        times += [sieved-start, scored-sieved, process_time()-scored]
        controls = [np.argsort(-p[codes], kind="stable")[:PICKS] for p in model[1:]]
        picks = np.stack([first, *controls, random])
        assert picks.shape == (4, PICKS)
        digest.update(np.asarray([m, *group[picks].flat], dtype="<u4"))
        batches.append((m, group, picks, planted(codes)))
    print(name, "hash, CPU sieve / rank / shuffle", digest.hexdigest(), times, flush=True)
    return batches, times


def evaluate(name, batches, times):
    rows = []
    null = np.ones(1)
    costs = np.array([times[0]+times[2], times[0]+times[1]])
    for j, (m, group, picks, control) in enumerate(batches):
        # Alternate timing order to distribute any cache effects across the arms.
        timed = {}
        for arm in (j % 2, 1-j % 2):
            ix = picks[0 if arm else 3]
            start = process_time()
            timed[arm] = proth(m, group[ix])
            costs[arm] += process_time()-start
        truth = proth(m, group)
        assert np.array_equal(timed[0], truth[picks[3]])
        assert np.array_equal(timed[1], truth[picks[0]])
        for ix in np.unique(picks):
            assert bool(fmpz(candidate(m, group[ix])).is_prime()) == truth[ix]
        n, count = len(group), int(truth.sum())
        null = np.convolve(null, uniform_pmf(n, count, PICKS))
        rows.append([n, count, PICKS*count/n, *truth[picks].sum(axis=1),
                     control[picks[2]].sum(), PICKS*control.mean()])
    print(name, "n, primes, expected, model, shuffled, control primes, random, planted, expected")
    print(np.sum(rows, axis=0))
    # The shared throughput report takes the first eight columns.
    return np.asarray(rows)[:, :8], null, costs


def ceiling(codes):
    """Bound any picker uniform within a code, and unguided exact reversal."""
    freq = np.bincount(codes, minlength=CELLS)
    n = len(codes)
    minimum = int(freq.min())
    assert minimum > 0
    smooth = diffuse(freq, BITS)
    assert int(smooth.sum()) == n*4**BITS
    light = int(smooth.argmin())
    check = sum(int(v)*3**(BITS-(light^j).bit_count()) for j, v in enumerate(freq))
    assert check == int(smooth[light])
    print("All codes present, minimum population, max arbitrary code lift", minimum, n/minimum)
    print("Least mass, max exact one-step reverse lift", check, n*3**BITS/check)


def prize(model):
    """Use the archived 31-bit mask and assess only the subsequent factor interval."""
    start = process_time()
    raw = np.frombuffer(current_mask(), dtype=np.uint8)
    labels = np.flatnonzero(np.unpackbits(raw, bitorder="little")).astype(np.uint32)
    assert len(labels) == LIVE
    group = labels[RADIUS:-RADIUS]
    ready = process_time()
    codes = neighborhoods(labels, 8)
    k = len(group)//100
    # Stable ordering by discrete code ranks avoids a large floating-point sort.
    rank = np.argsort(-model[0], kind="stable").argsort().astype(np.uint16)
    assert np.unique(model[0]).size == CELLS
    best = np.argsort(rank[codes], kind="stable")[:k].copy()
    print("Prize pool, selections SHA256, CPU load / rank", len(group),
          sha256(group[best].astype("<u4")).hexdigest(), ready-start, process_time()-ready,
          flush=True)
    ceiling(codes)
    from proth_eta_band34 import mask34

    final = np.frombuffer(mask34(), dtype=np.uint8)
    hit = ((final[group//8] >> (group % 8)) & 1) == 0
    print("Later factors in interior", int(hit.sum()))
    for count in (k, len(group)//110_000):
        observed = int(hit[best[:count]].sum())
        values, pmf, interval = random_reference(len(group), int(hit.sum()), count)
        print("Picks, factors, expected, interval, lower tail, survival lift",
              count, observed, count*hit.mean(), interval, pmf[values <= observed].sum(),
              (1-observed/count)/(1-hit.mean()))


def confirm(model, primes, primorial, offsets, seed):
    """Fresh windows, unchanged scores and 32 picks per window. Resample by exponent."""
    rng = np.random.default_rng(seed)
    frozen = [freeze((str(offset), CONFIRM_ROWS, offset), model, primes, primorial, rng)
              for offset in offsets]
    grouped = np.zeros((len(CONFIRM_ROWS), 8))
    null = np.ones(1)
    costs = np.zeros(2)
    for offset, data in zip(offsets, frozen, strict=True):
        rows, distribution, seconds = evaluate(str(offset), *data)
        grouped += rows
        null = np.convolve(null, distribution)
        costs += seconds
    assert abs(null.sum()-1) < 1e-11
    expected, observed = grouped.sum(axis=0)[2:4]
    assert abs(null @ np.arange(len(null))-expected) < 1e-8
    sample = rng.integers(len(grouped), size=(20_000, len(grouped)))
    lift = grouped[sample, 3].sum(axis=1)/grouped[sample, 2].sum(axis=1)
    print("Confirmation totals and picks", grouped.sum(axis=0), len(null)-1)
    print("Lift, 95% by exponent, upper tail, 95% random range", observed/expected,
          np.quantile(lift, [.025, .975]), null[int(observed):].sum(),
          np.searchsorted(null.cumsum(), [.025, .975]))
    print("Uniform and ranked CPU", costs)
    if offsets == REPEAT_OFFSETS:
        print("Pass final replication", bool(null[int(observed):].sum() < 0.01
              and np.quantile(lift, .025) > 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--confirm", action="store_true")
    mode.add_argument("--repeat", action="store_true")
    args = parser.parse_args()
    start = process_time()
    ctx.threads = 1
    rng = np.random.default_rng(SEED)
    primes = trial_primes()
    primorial = fmpz.primorial_ui(LIMIT)
    model = train(primes, primorial, rng)
    print("Training and setup including controls CPU", process_time()-start)
    if args.confirm or args.repeat:
        offsets = REPEAT_OFFSETS if args.repeat else CONFIRM_OFFSETS
        confirm(model, primes, primorial, offsets, SEED+1+int(args.repeat))
        print("Total CPU", process_time()-start)
        return
    frozen = [freeze(block, model, primes, primorial, rng) for block in BLOCKS]
    prize(model)
    parts = []
    for (name, _, _), data in zip(BLOCKS, frozen, strict=True):
        result = evaluate(name, *data)
        report(name, result, rng)
        parts.append(result)
    a, b = parts
    report("Combined", (np.vstack((a[0], b[0])), np.convolve(a[1], b[1]), a[2]+b[2]), rng)
    print("Total CPU", process_time()-start)


if __name__ == "__main__":
    main()
