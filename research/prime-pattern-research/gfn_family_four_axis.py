"""Test whether excess prime counts transfer through shared fourth-power grid axes."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from time import process_time

import numpy as np

from gfn_family_four_even import SIZE, axes
from gfn_family_four_lines import coordinates, random_control, summary
from gfn_family_four_sign_temporal import direct_screen
from gfn_family_four_transfer import member
from gfn_family_four_yield import REFERENCE, load
from prime_thirteen_four_gaps import half_groups, recover, reduced_panel, select_half
from prime_thirteen_four_rank import PROVED, euler


SEED = 20261224800
SELECTIONS = "83f655b0a3c8c998a25e717d23a9f4e547609f85e43011f78abe8940972012c3"
EVALUATION_TWO = "531273376c5f3685526252b6fd7ae5dbd1a55023652d8e1eeb6ebb4790ecc8a0"


def addresses(source):
    x, y = (np.array(list(axis), dtype="<u8") for axis in axes())
    assert len(x) == len(y) == SIZE
    first = coordinates(x, y, source)
    lookup = {int(v): j for j, v in enumerate(y)}
    for i in range(0, len(source), 4096):
        z = int(source[i])
        row = np.flatnonzero(z % x == 0)
        expected = next(int(r)*SIZE + lookup[z//int(x[r])] for r in row
                        if z//int(x[r]) in lookup)
        assert expected == first[i]
    print("Address digest", sha256(first).hexdigest())
    return first


def fit(train, cells, hit):
    group, parts, _ = half_groups(train, SEED)
    size = np.bincount(group)
    count = np.bincount(group[hit], minlength=len(size))
    rates = count / size
    shuffled = np.empty_like(hit)
    for part in parts:
        shuffled[np.sort(part)] = hit[part]
    assert np.array_equal(np.bincount(group[shuffled], minlength=len(size)), count)

    def axis_score(key):
        # Check both sums independently via counts in each (axis key, stratum).
        p = rates[group]
        variance = np.bincount(key, weights=p*(1-p), minlength=SIZE)
        index = key*len(size) + group
        histogram = np.bincount(index, minlength=SIZE*len(size)).reshape(SIZE, -1)
        denominator = np.sqrt(1 + histogram @ (rates*(1-rates)))
        assert np.allclose(denominator, np.sqrt(1+variance), rtol=0, atol=1e-10)
        means = histogram @ rates
        answers = []
        for label in (hit, shuffled):
            residual = np.bincount(key, weights=label-p, minlength=SIZE)
            direct = np.bincount(key[label], minlength=SIZE) - means
            assert np.allclose(residual, direct, rtol=0, atol=1e-10)
            answers.append(residual / np.sqrt(1+variance))
        return np.array(answers)

    return tuple(axis_score(key) for key in np.divmod(cells, SIZE))


def freeze(z, cells, model, n, bits, passed, digest):
    start = process_time()
    group, parts, half = half_groups(z, SEED+100*n+bits)
    size = np.bincount(group)
    row, column = np.divmod(cells, SIZE)
    left, right = model
    scores = np.rint(1e6*(left[:, row]+right[:, column])).astype(np.int64)
    masks = {}
    for percent, quota in ((50, half), (90, 9*size//10)):
        keys = {"axis": -scores[0], "shuffled": -scores[1], "uniform": None}
        if bits == 14 and percent == 50:
            keys["direct"] = ~passed
        picks = {}
        for name, key in keys.items():
            chosen = select_half(parts, quota, group, key)
            if name == "direct":
                expected = np.minimum(quota, np.bincount(group[passed], minlength=len(size)))
                assert np.array_equal(np.bincount(group[chosen & passed], minlength=len(size)), expected)
            digest.update(sha256(z[chosen]).digest())
            picks[name] = chosen
        masks[percent] = (quota, picks)
    print("Power, cut, eligible, strata, ranking CPU", n, bits, len(z), len(size),
          process_time()-start)
    return z, cells, group, masks


def evaluate(panel, positives, n, bits):
    z, cells, group, masks = panel
    hit = member(z, positives)
    assert hit.sum() == len(positives)
    size = np.bincount(group)
    counts = np.bincount(group[hit], minlength=len(size))
    _, block = np.unique(z >> 30, return_inverse=True)
    qualified = {}
    for percent, (quota, picks) in masks.items():
        seed = SEED+2000+100*n+2*bits+(percent == 90)
        expected = hit * (quota/size)[group]
        exact = sum(Fraction(int(k)*int(h), int(m))
                    for k, h, m in zip(quota, counts, size, strict=True))
        assert abs(expected.sum()-float(exact)) < 1e-8
        draws, samples = random_control(size, counts, quota, int(block.max())+1, seed)
        print("Power, cut, %, slots, primes, matched, shuffle mean, SD",
              n, bits, percent, quota.sum(), len(positives), float(exact), draws.mean(), draws.std())
        found = {}
        for name, mask in picks.items():
            selected = hit & mask
            number = int(selected.sum())
            found[name] = number
            lift, low, high, prob = summary(block, samples, selected, expected, draws >= number)
            saving = 1-1/lift
            print(name, number, len(positives)-number, number/len(positives),
                  number/quota.sum(), lift, low, high, prob, 100*saving)
            if name == "axis":
                passes = saving >= .01 and low > 1 and prob < .025
                excess = selected-expected
                for key in np.divmod(cells, SIZE):
                    remaining = excess.sum()-np.bincount(key, weights=excess, minlength=SIZE)
                    print("Excess after omitting one key, range", remaining.min(), remaining.max())
        qualified[percent] = bool(passes and found["axis"] > max(found["shuffled"], found["uniform"]))
    return qualified[90]


def split_panels(path):
    source = load(path, "<u8", REFERENCE[40][2])
    assert len(source) == 4_093_353 and np.all(source[1:] > source[:-1])
    assert source[-1] < 2*int(source[0])  # Distinct products also have distinct odd parts.
    two, four = reduced_panel(source, 2), reduced_panel(source[::8], 4)
    index = source.searchsorted(two)
    train = two[index % 2 == 1]
    tests = {2: two[np.isin(index % 8, [2, 4, 6])], 4: four}
    combined = np.concatenate([train, *tests.values()])
    assert len(combined) == len(np.unique(combined))
    return source, train, tests, two[index % 2 == 0]


def experiment(path, score):
    start = process_time()
    source, train, tests, rest = split_panels(path)
    cells = addresses(source)
    print("Load, addresses, screens and partition CPU", process_time()-start, flush=True)

    start = process_time()
    label = np.fromiter((euler(x, 2) for x in memoryview(train)), dtype=bool, count=len(train))
    print("Training rows, prime flags, recovery CPU", len(train), label.sum(), process_time()-start)
    start = process_time()
    model = fit(train, cells[source.searchsorted(train)], label)
    print("Fit and check CPU", process_time()-start)
    digest = sha256()
    panels = {}
    for n, z in tests.items():
        position = cells[source.searchsorted(z)]
        start = process_time()
        passed = direct_screen(z, n)
        print("Direct 14 to 16 CPU", n, process_time()-start)
        panels[n, 14] = freeze(z, position, model, n, 14, passed, digest)
        panels[n, 16] = freeze(z[passed], position[passed], model, n, 16, None, digest)
    print("Frozen selection digest", digest.hexdigest(), flush=True)
    assert digest.hexdigest() == SELECTIONS
    if not score:
        return

    # Join the held-out labels only after every ranking is fixed.
    start = process_time()
    remaining = np.fromiter((v for v in memoryview(rest) if euler(v, 2)), dtype="<u8")
    proved = np.sort(np.concatenate([train[label], remaining]))
    assert sha256(proved).hexdigest() == PROVED[2]
    answers = {2: remaining[member(remaining, tests[2])], 4: recover(tests[4], 4)}
    assert sha256(answers[2]).hexdigest() == EVALUATION_TWO
    print("Power two evaluation digest", EVALUATION_TWO)
    print("Verified counts, remaining recovery CPU", len(proved), len(answers[4]),
          process_time()-start, flush=True)
    qualify = []
    for n, positives in answers.items():
        evaluate(panels[n, 14], positives, n, 14)
        qualify.append(evaluate(panels[n, 16], positives, n, 16))
    print("Advance", qualify, all(qualify))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all consistency checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Released sorted 40-bit inventory")
    parser.add_argument("--labels", action="store_true", help="Score the frozen masks")
    args = parser.parse_args()
    experiment(args.live, args.labels)
