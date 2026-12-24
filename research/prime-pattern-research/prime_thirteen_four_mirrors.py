"""Test opposite pixels on 13-cell lines using released reduced-power prime panels."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from time import process_time

import numpy as np

from gfn_family_four_axis import EVALUATION_TWO, split_panels
from gfn_family_four_lines import DIRECTIONS, random_control, summary
from gfn_family_four_sign_temporal import direct_screen
from gfn_family_four_square_lines import strata
from gfn_family_four_transfer import member
from prime_thirteen_four_alias import RADIUS, grid
from prime_thirteen_four_gaps import select_half
from prime_thirteen_four_rank import PROVED, euler


SEED = 20261224931
SCALE = 10**9


def reflections(board, passed, cells):
    """Pack one bit for each axis and radius in row, column, down, up order."""
    flat = board.ravel()
    center = flat[cells]
    bits = np.zeros(len(cells), dtype="<u4")
    for axis, (dr, dc) in enumerate(DIRECTIONS.values()):
        for radius in range(1, RADIUS+1):
            step = radius*(dr*len(board)+dc)
            left, right = flat[cells-step], flat[cells+step]
            pair = passed[left] & passed[right]
            pair &= (left != center) & (right != center) & (left != right)
            bits |= pair.astype(np.uint32) << (axis*RADIUS+radius-1)
    for i in range(0, len(cells), 1024):
        r, c = divmod(int(cells[i]), len(board))
        expected = 0
        for j in range(1, 7):
            offsets = ((0, j), (j, 0), (j, j), (j, -j))
            for axis, (u, v) in enumerate(offsets):
                a, b = board[r-u, c-v], board[r+u, c+v]
                if len({a, b, board[r, c]}) == 3 and passed[a] and passed[b]:
                    expected |= 1 << (6*axis+j-1)
        assert expected == bits[i]
    return bits


def prepare(path):
    sample = np.full((13, 13), 3, dtype=np.int32)
    sample[6, 6] = sample[6, 8] = 0
    sample[6, 5] = sample[6, 4] = sample[5, 5] = sample[7, 7] = 1
    sample[6, 7] = sample[0, 12] = 2
    sample[12, 0] = 1
    flags = np.array([True, True, True, False])
    assert reflections(sample, flags, np.array([84])).item() == 1+(1 << 23)

    initial, passed, board = grid()
    copies = np.bincount(board.ravel(), minlength=len(passed)).astype(np.int32)
    interior = np.ones(len(passed), dtype=bool)
    for view in (board, board.T):
        interior[view[:RADIUS]] = interior[view[-RADIUS:]] = False
    first = np.full(len(passed), board.size, dtype=np.int32)
    np.minimum.at(first, board.ravel(), np.arange(board.size, dtype=np.int32))
    _, _, tests, _ = split_panels(path)
    digest = sha256()
    panels = {}
    for n, rows in tests.items():
        screened = rows[direct_screen(rows, n)]
        ranks = initial.searchsorted(screened)
        assert np.array_equal(initial[ranks], screened) and passed[ranks].all()
        ranks = ranks[interior[ranks]]
        assert len(ranks) == {2: 383075, 4: 191740}[n]
        z = initial[ranks]
        cells = first[ranks]
        assert np.array_equal(board.ravel()[cells], ranks)
        started = process_time()
        bits = reflections(board, passed, cells)
        print("Power, eligible, count histogram, feature CPU", n, len(z),
              np.bincount(np.bitwise_count(bits)).tolist(), process_time()-started)
        digest.update(z)
        digest.update(bits)
        assert np.all((1 <= copies[ranks]) & (copies[ranks] <= 9))
        _, group = np.unique(10*strata(z)+copies[ranks], return_inverse=True)
        panels[n] = screened, z, group, bits
    print("Frozen overlay digest", digest.hexdigest(), flush=True)
    assert digest.hexdigest() == "3b01a6e710361802d9075574fdacdc78cbabbafc69423f2a2cc0e18d47b2a573"
    return panels


def literal(n, z, group, bits, prime):
    size = np.bincount(group)
    hits = np.bincount(group[prime], minlength=len(size))
    parts = np.split(np.argsort(group, kind="stable"), size.cumsum()[:-1])
    rng = np.random.default_rng(SEED+n)
    for part in parts:
        rng.shuffle(part)
    quota = 9*size//10
    expected = prime*(quota/size)[group]
    blocks, region = np.unique(z >> 30, return_inverse=True)
    samples, bootstrap = random_control(size, hits, quota, len(blocks), SEED+100+n)
    print("Power, strata, tests, primes, matched, draw mean and SD", n, len(size),
          quota.sum(), prime.sum(), expected.sum(), samples.mean(), samples.std())
    totals = {}
    for name, order in (("uniform", None), ("reflections", -np.bitwise_count(bits).astype(int))):
        chosen = select_half(parts, quota, group, order)
        found = prime & chosen
        total = found.sum()
        totals[name] = total
        ratio, low, high, tail = summary(region, bootstrap, found, expected, samples >= total)
        saving = 1-1/ratio
        print(name, "hits, misses, recall, lift, interval, p, saving %", total,
              prime.sum()-total, total/prime.sum(), ratio, low, high, tail, 100*saving)
    return bool(saving >= .01 and low > 1 and tail < .025 and totals["reflections"] > totals["uniform"])


def best_ratio(bins):
    """Minimize matched hits divided by hits with at most one tenth omitted."""
    total = sum(m for m, _, _ in bins)
    assert 10*sum(m for m, h, _ in bins if h) > total
    full_hits = sum(h for _, h, _ in bins)
    full_cost = sum(e for _, _, e in bins)
    current = Fraction(full_cost, full_hits)
    while True:
        # Fractional knapsack at a fixed exchange rate. Capacities are in tenths.
        values = [(e*current.denominator-h*current.numerator) for _, h, e in bins]
        gains = [Fraction(value, m) for value, (m, _, _) in zip(values, bins, strict=True)]
        budget = total
        omitted = [0]*len(bins)
        for i in sorted(range(len(bins)), key=gains.__getitem__, reverse=True):
            if gains[i] <= 0 or not budget:
                break
            omitted[i] = min(10*bins[i][0], budget)
            budget -= omitted[i]
        hits, cost = Fraction(full_hits), Fraction(full_cost)
        for (m, h, e), drop in zip(bins, omitted, strict=True):
            if drop:
                cost -= Fraction(drop*e, 10*m)
                hits -= Fraction(drop*h, 10*m)
        assert hits > 0 and cost <= current*hits
        if cost == current*hits:
            # Dual certificate, independent of tie order and fractional bin.
            price = Fraction(0)
            if not budget:
                price = min(g for g, d in zip(gains, omitted, strict=True) if d)
            bound = total*price + 10*sum(max(0, v-price*m)
                                         for v, (m, _, _) in zip(values, bins, strict=True))
            assert bound == 10*sum(values)
            probabilities = tuple(1-Fraction(d, 10*m)
                                  for d, (m, _, _) in zip(omitted, bins, strict=True))
            return current/SCALE, probabilities
        current = cost/hits


def ceilings(group, bits, prime):
    """Enclose every matched bin expectation from both sides before optimizing."""
    size = np.bincount(group)
    hits = np.bincount(group[prime], minlength=len(size))
    weights = ((SCALE*hits)//size)[group]
    # Weighted bincount accumulates in binary64. Every partial sum is an exact integer.
    assert len(bits)*SCALE < 2**53
    passing = set()
    results = []
    winner = None
    for axes in range(1, 16):
        columns = sum(1 << (6*i) for i in range(4) if axes & (1 << i))
        for radii in range(1, 64):
            count = np.bitwise_count(bits & (columns*radii))
            amounts = np.bincount(count)
            found = np.bincount(count[prime], minlength=len(amounts))
            expected = np.bincount(count, weights=weights, minlength=len(amounts)).astype(np.int64)
            assert amounts.sum() == len(bits) and found.sum() == prime.sum()
            assert expected.sum() <= SCALE*found.sum() < expected.sum()+len(bits)
            bins = [(int(m), int(h), int(e)) for m, h, e in zip(amounts, found, expected, strict=True) if m]
            ratio, probabilities = best_ratio(bins)
            high = 1-ratio
            low = 1-best_ratio([(m, h, e+m) for m, h, e in bins])[0]
            if winner is None or high > winner[0]:
                policy = dict(zip(np.flatnonzero(amounts), probabilities, strict=True))
                winner = high, columns*radii, policy
            assert low <= high and (100*low >= 1 or 100*high < 1)
            if 100*low >= 1:
                passing.add((axes, radii))
            results.append((high, low, axes, radii))
    assert len(results) == 945
    high, low, axes, radii = max(results)
    lower = max(row[1] for row in results)
    print("Best axes, radii, saving % (bounds), passing", axes, radii,
          float(100*lower), float(100*high), len(passing))
    all_high, all_low, _, _ = results[-1]
    print("All axes and radii optimum %", float(100*all_low), float(100*all_high))
    # Both rounded versions identify the same strict winner for the transfer.
    assert low > max(row[0] for row in results if row[2:] != (axes, radii))
    return passing, winner[1:]


def transfer(n, policy, panel):
    """Apply the fitted count probabilities, with exact destination weights."""
    mask, keep = policy
    group, bits, prime = panel
    count = np.bitwise_count(bits & mask)
    size = np.bincount(group)
    hits = np.bincount(group[prime], minlength=len(size))
    base = [Fraction(int(h), int(m)) for h, m in zip(hits, size, strict=True)]
    weights = np.ones(len(bits))
    selected = Fraction(len(bits))
    actual = expected = Fraction(int(prime.sum()))
    for k, rate in keep.items():
        if rate == 1:
            continue
        match = count == k
        weights[match] = float(rate)
        omitted = 1-rate
        selected -= omitted*int(match.sum())
        actual -= omitted*int((match & prime).sum())
        freq = np.bincount(group[match], minlength=len(size))
        expected -= omitted*sum(int(freq[i])*base[i] for i in np.flatnonzero(freq))
    # Exchangeable labels within independent destination strata, fixed weights.
    sums = np.bincount(group, weights=weights)
    centered = weights-(sums/size)[group]
    spread = np.bincount(group, weights=centered**2)
    h, m, ss = (values[size > 1] for values in (hits, size, spread))
    variance = np.sum(ss*h*(m-h)/(m*(m-1)))
    assert abs(weights[prime].sum()-float(actual)) < 1e-9
    assert abs(np.sum(sums*hits/size)-float(expected)) < 1e-9
    print("Transferred excess, permutation SD, standardized",
          float(actual-expected), np.sqrt(variance), float(actual-expected)/np.sqrt(variance))
    print("Source power, count rule, target retention, hits, matched, saving %",
          n, {int(k): str(v) for k, v in keep.items() if v < 1}, float(selected/len(bits)),
          float(actual), float(expected), float(100*(1-expected/actual)))


def evaluate(n, screened, z, group, bits):
    started = process_time()
    positives = np.fromiter((v for v in memoryview(screened) if euler(v, n)), dtype="<u8")
    digest = sha256(positives).hexdigest()
    assert digest == (EVALUATION_TWO if n == 2 else PROVED[4])
    prime = member(z, positives)
    print("Power, archived positive digest, recovery CPU", n, digest, process_time()-started)
    started = process_time()
    advance = literal(n, z, group, bits, prime)
    print("Literal statistics CPU", process_time()-started)
    started = process_time()
    passing, policy = ceilings(group, bits, prime)
    print("Ceilings CPU", process_time()-started, flush=True)
    return advance, passing, policy, (group, bits, prime)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable consistency checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Public sorted 40-bit inventory")
    parser.add_argument("--labels", action="store_true", help="Recover the published reduced primes")
    args = parser.parse_args()
    panels = prepare(args.live)
    if args.labels:
        results = {n: evaluate(n, *data) for n, data in panels.items()}
        print("Advance literal, count choices passing both", results[2][0] and results[4][0],
              len(results[2][1] & results[4][1]))
        for source, target in ((2, 4), (4, 2)):
            transfer(source, results[source][2], results[target][3])
