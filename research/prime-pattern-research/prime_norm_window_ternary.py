"""Ternary tangents, shared angular clips and a prime-selection ceiling."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, factorial
from random import Random
from sys import argv
from time import process_time

import numpy as np
from flint import fmpz

from prime_cube_compact import LOG_HI, LOG_LO, log_interval
from prime_norm_half_jump import first, second
from prime_norm_hidden_window import menu_bound
from prime_norm_window_floors import quadratic_clip
from structure import primes_through


def square_root(label, exponent):
    """The root congruent to one modulo three, using an inverse square root."""
    assert label % 3 == 1 and exponent > 0
    y = precision = 1
    modulus = 3
    while precision < exponent:
        precision = min(precision*2, exponent)
        modulus = 3**precision
        error = (3 - (label % modulus)*(y*y % modulus)) % modulus
        if error % 2:
            error += modulus
        y = y*(error//2) % modulus
    root = label*y % modulus
    assert root % 3 == 1 and (root*root-label) % modulus == 0
    return root


def digit_root(label, exponent):
    root = 1
    power = 3
    for _ in range(1, exponent):
        root, = (x for x in (root, root+power, root+2*power)
                 if (x*x-label) % (power*3) == 0)
        power *= 3
    return root


def roots(target, exponent, scale=1):
    """Normal classes for c=scale*3**exponent, including small scaled centers."""
    label = 32*target + 31
    modulus = 3**(exponent+1)
    root = square_root(label, exponent+1)
    inverse = pow(8, -1, modulus)
    residues = [((sign*root-2)*inverse) % modulus for sign in (1, -1)]
    if scale == 1:
        return residues
    scale = abs(scale)
    return [r + k*modulus for r in residues for k in range(scale)
            if ((8*(r+k*modulus)+2)**2-label) % scale == 0]


def axis(size, divisor):
    return range(-((size+divisor-1)//divisor), size//divisor)


def normal_indices(residues, period, domain):
    for residue in residues:
        first_value = domain.start + (residue-domain.start) % period
        yield from range(first_value, domain.stop, period)


def intervals(target, step, slots, c, residues, normal, free, angular=False):
    """All accepted slot intervals. Each normal index has one affine free coordinate."""
    center = (c-3)//16
    slope = 3*c
    assert c % 16 == 3 and step % slope == 0
    delta = step//slope
    for r in normal_indices(residues, abs(slope), normal):
        t, remainder = divmod(target-first(r)+24*center**2, slope)
        assert remainder == 0
        # Clip the two orientations separately, including constant sequences.
        lo, hi = free.start, free.stop-1
        if free.start >= free.stop:
            continue
        if delta == 0:
            if t not in free or angular and (2*second(t) > target or 2*first(r) < target):
                continue
            yield r, 0, slots
            continue
        if delta > 0:
            start, stop = -((t-lo)//delta), (hi-t)//delta+1
        else:
            start, stop = -((hi-t)//(-delta)), (t-lo)//(-delta)+1
        start, stop = max(start, 0), min(stop, slots)
        if angular:
            stop = min(stop, (2*first(r)-target)//step + 1)
            live = quadratic_clip(48*delta**2, (96*t+18)*delta-step,
                                  2*second(t)-target, start, stop)
            start, stop = live.start, live.stop
        if start < stop:
            yield r, start, stop


def parity_spans(records):
    changes = Counter()
    for _, start, stop in records:
        changes[start] ^= 1
        changes[stop] ^= 1
    edges = sorted(i for i, odd in changes.items() if odd)
    assert len(edges) % 2 == 0
    return list(zip(edges[::2], edges[1::2], strict=True))


def direct(target, c, normal, free, angular):
    start = (c-3)//16
    result = []
    for r in normal:
        offset, rem = divmod(target-first(r)-second(start), 48*start+9)
        t = start+offset
        if rem == 0 and t in free:
            if not angular or 2*second(t) <= target <= 2*first(r):
                result.append(r)
    return result


def arithmetic():
    rng = Random(230)
    stats = Counter()
    for exponent, scale in ((1, 1), (5, 1), (9, 1), (0, -13), (4, -13)):
        c = scale*3**exponent
        for case in range(36):
            size = rng.randrange(60, 400)
            normal = axis(size, 2)
            free = axis(size, 4)
            anchor = rng.randrange(0, size**2//6)*3
            if case % 3 == 0:
                r = 3*rng.randrange(-size//8, size//8)
                t = rng.choice((free.start, free.stop-1, free.stop))
                anchor = first(r) + 3*c*t - 24*((c-3)//16)**2
            if case % 9 == 1:
                anchor = 3*c*(free.stop-1)-24*((c-3)//16)**2
                stats["tips"] += 1
            step = 3*abs(c)*rng.randrange(1, 5)
            label = 32*anchor+31
            assert square_root(label, exponent+1) == digit_root(label, exponent+1)
            residues = roots(anchor, exponent, scale)
            oracle = [r for r in range(abs(3*c)) if ((8*r+2)**2-label) % (3*c) == 0]
            assert sorted(residues) == oracle
            stats["lifts"] += 1
            for angular in (False, True):
                records = list(intervals(anchor, step, 9, c, residues, normal, free, angular))
                spans = parity_spans(records)
                for j in range(9):
                    target = anchor+j*step
                    expected = direct(target, c, normal, free, angular)
                    observed = sorted(r for r, lo, hi in records if lo <= j < hi)
                    assert observed == expected
                    assert (len(expected) % 2) == sum(lo <= j < hi for lo, hi in spans)
                    stats["addresses"] += 1
                    stats["hits"] += len(expected)
                    stats["multiple"] += len(expected) > 1
                    stats["negative"] += c < 0 and bool(expected)
                    stats["lost root"] += any(r % abs(3*c) not in residues[:1] for r in expected)
                    if j == 0:
                        stats["endpoint"] += expected != direct(
                            target, c, normal, range(free.start, free.stop+1), angular)
            stats["misaligned"] += residues != roots(anchor+3, exponent, scale)
    assert all(stats[key] for key in ("tips", "lost root", "endpoint", "negative", "misaligned"))
    print("arithmetic", dict(stats))


def changes():
    """Exhaustive small-word checks of translation, cell counts, and hidden proposals."""
    stats = Counter()
    for exponent, size, stride, raw in ((1, 80, 12, 128), (5, 150, 24, 512)):
        c = 3**exponent
        normal, free = axis(size, 2), axis(size, 4)
        base = 3*(size**2//12)
        for step in (raw, c*ceil(F(raw, c))):
            for angular in (False, True):
                tables = []
                for a in range(raw):
                    rows = []
                    for j in range(4):
                        target = base+stride*(a+step*j)
                        rows.append(tuple(direct(target, c, normal, free, angular)))
                    tables.append(tuple(rows))
                cells = c
                for u in range(c):
                    seen = tables[u::c]
                    cells += sum(x != y for x, y in zip(seen, seen[1:]))
                assert cells <= c + 2*len(normal)
                stats["cells"] += cells
                for multiple in (1, 2, 5):
                    shift = multiple*c
                    failures = 0
                    for a in range(raw):
                        b = (a+shift) % raw
                        stats["wraps"] += a+shift >= raw
                        if a+shift >= raw:
                            continue
                        assert roots(base+stride*a, exponent) == roots(base+stride*b, exponent)
                        failures += tables[a] != tables[b]
                        stats["sites"] += 1
                    assert failures <= 2*multiple*len(normal)
                    stats["changes"] += failures

    # Along common shifts a deterministic choice is fixed until the observed data change.
    size, copies = 19, 4
    labels = [[bool(fmpz(127+96*(a+i*size)).is_prime()) for i in range(3)]
              for a in range(size+3*copies)]
    successes = upper = wraps = 0
    for a, b in product(range(size), repeat=2):
        policy = (b-a) % 6
        scores = [sum(labels[origin+3*x][i] for x in range(copies))
                  for origin in (a, b) for i in range(3)]
        upper += max(scores)
        for x in range(copies):
            u, v = (a+3*x) % size, (b+3*x) % size
            shifted = (v-u) % 6
            wraps += max(a, b)+3*x >= size
            if max(a, b)+3*x < size:
                assert shifted == policy
            successes += labels[(u, v)[shifted//3]][shifted % 3]
    assert successes <= upper+wraps
    stats["joint vertices"] = size*size*copies

    # Revealing a free coordinate and one normal hit recovers the full anchor.
    for a in range(200):
        target = 3+12*a
        for r in direct(target, 3, range(-50, 51), range(-50, 51), False):
            t = (target-first(r))//9
            assert (first(r)+9*t-3)//12 == a
            stats["inversions"] += 1
    assert stats["inversions"] and stats["changes"]
    print("translation", dict(stats))


def strong(label):
    """Independent consistency check. FLINT supplies the definitive positive label."""
    odd = label-1
    depth = 0
    while odd % 2 == 0:
        odd //= 2
        depth += 1
    for base in (2, 3, 5, 7, 11, 13, 17):
        x = pow(base, odd, label)
        if x in (1, label-1):
            continue
        for _ in range(depth-1):
            x = x*x % label
            if x == label-1:
                break
        else:
            return False
    return True


def first_allowed(size, stride, h, wheel):
    lo = (size*size+3)//4
    candidate = lo + (-1-lo) % (1 << h)
    for t in range(candidate, candidate+stride, 1 << h):
        label = 32*t+31
        if t % 3 == 0 and all(wheel % p or label % p == value for p, value in ((5, 2), (7, 3))):
            return t
    raise AssertionError("empty wheel")


def scores(target, c, exponent, stride, length, aligned):
    normal, free = axis(3*c, 2), axis(3*c, 4)
    if aligned:
        records = intervals(target, stride, length, c, roots(target, exponent), normal, free)
        flags = [0]*length
        for lo, hi in parity_spans(records):
            flags[lo:hi] = [1]*(hi-lo)
        return flags
    flags = []
    for j in range(length):
        current = target+j*stride
        records = intervals(current, 0, 1, c, roots(current, exponent), normal, free)
        flags.append(sum(1 for _ in records) % 2)
    return flags


def panel(exponent, aligned, timings):
    c = 3**exponent
    size = 3*c
    h = (size.bit_length()-1)//3
    wheel = {5: 3, 9: 15}.get(exponent, 105)
    stride = wheel << h
    base = first_allowed(size, stride, h, wheel)
    length = 8 if exponent == 5 else 16
    count = {5: 64, 9: 128, 13: 128}.get(exponent, 512)
    low = 1 << (c.bit_length()-1)
    start = base + (stride*length*low if aligned else 0)
    distance = stride*(c if aligned else low)
    assert 4*start >= size*size and 2*(start+distance*length) <= size*size
    seed = 230000 + 10*exponent + int(aligned)
    rng, control = Random(seed), Random(seed+10000)
    records = []
    small = primes_through(97)
    for a in rng.sample(range(low), count):
        target = start+stride*a
        order = list(range(length))
        rng.shuffle(order)
        tick = process_time()
        flags = scores(target, c, exponent, distance, length, aligned)
        pick = next((i for i in order if flags[i]), order[0])
        timings["aligned" if aligned else "original"] += process_time()-tick
        if aligned:
            assert flags == scores(target, c, exponent, distance, length, False)
        labels = [32*(target+i*distance)+31 for i in range(length)]
        tick = process_time()
        screened = next((i for i in order if all(labels[i] % p for p in small)), order[0])
        timings["sieve"] += process_time()-tick
        tick = process_time()
        truth = [int(bool(fmpz(y).is_prime())) for y in labels]
        assert all(x == strong(y) for x, y in zip(truth, labels, strict=True))
        timings["labels"] += process_time()-tick
        shuffled = truth.copy()
        control.shuffle(shuffled)
        marked = sum(x*y for x, y in zip(flags, truth, strict=True))
        records.append((sum(truth), truth[pick], truth[order[0]], truth[screened], shuffled[pick],
                        sum(flags), marked, int(min(flags) != max(flags)), int(pick != order[0])))
    matrix = np.array(records, dtype=np.int64)
    print("panel", exponent, int(aligned), count, length, matrix.sum(axis=0).tolist())
    return matrix


def ratios(panels, aligned):
    rng = np.random.default_rng(230 + int(aligned))
    trials = 8192
    samples = np.zeros((trials, 4), dtype=np.int64)
    for panel_data in panels:
        groups, counts = np.unique(panel_data[:, :4], axis=0, return_counts=True)
        samples += rng.multinomial(len(panel_data), counts/len(panel_data), size=trials) @ groups
    totals = sum(panel_data.sum(axis=0) for panel_data in panels)
    n = sum(len(row) for row in panels)
    truth, top, random, sieve, shuffled, flags, flagged, changed, moved = map(int, totals)
    assert np.all(samples[:, [0, 2, 3]] > 0)
    endpoints = [.00625, .99375]
    intervals_out = []
    passed = True
    for i, reference in ((2, random), (3, sieve)):
        bounds = np.quantile(samples[:, 1]/samples[:, i], endpoints)
        intervals_out.append((top/reference, bounds.tolist()))
        passed &= top/reference > 1.10 and bool(bounds[0] > 1)
    print("transfer", int(aligned), n, totals.tolist(), "recall", top/truth,
          "exact uniform", 16*top/truth, "paired", intervals_out, "shuffled", shuffled/n,
          "flag recall", flagged/truth, "flag enrichment", 16*n*flagged/(truth*flags))
    if aligned:
        # Markov at 3^(-switches), sampling each stratum without replacement.
        limit = F(".011")
        assert 3**changed * (1-2*limit/3)**n < F(".025")
        print("aligned change probability upper", float(limit))
    return passed


def experiment(transfer):
    timings = Counter()
    exponents = (17, 21, 25) if transfer else (5, 9, 13)
    passed = []
    for aligned in (False, True):
        data = [panel(e, aligned, timings) for e in exponents]
        if transfer:
            passed.append(ratios(data, aligned))
    print("panel CPU", dict(timings))
    if transfer:
        print("confirmation gate", all(passed))


def loss_budget(bits):
    # 2^67 per address charges the full root multiplicity of each clip.
    positions = 15*2**22
    capacity = positions*2**67
    small = 2*capacity*(F(1, 2**396) + 16*F(2**49, 2**205))
    lines = 15*F(5*2**bits, 2**396)
    large = lines * 2*capacity*(2**205+1)
    switches = lines*2**300
    total = small + large + switches + lines
    assert total < F(1, 2**53)
    return total


def prime_moments(bits):
    positions = 15*2**22
    rate = F("30.865")/(83048000 * F(".69314718"))
    copies = 1 << bits
    inflation = 1 + F(1, 2**700)
    assert 2*83048000 + 700 < 166096420+378
    bounds = {}
    for order in range(2, 33):
        collision = F(0)
        if bits > 25:
            collision = F(comb(order, 2)*bits, 25*(2**25-1))
        bounds[order] = (positions*comb(copies, order)*factorial(order)*rate**order
                         * inflation/(1-collision))
    return bounds


def sieve_bound(bits):
    positions = 15*2**22
    copies = 1 << bits
    bounds = prime_moments(bits)
    loss = loss_budget(bits)

    def price(guesses):
        prob, order, pivot = menu_bound(bounds, guesses, copies)
        return prob+loss, order, pivot

    lo, hi = 1, positions
    while hi-lo > 1:
        mid = (lo+hi)//2
        if price(mid)[0] < F(1, 2):
            lo = mid
        else:
            hi = mid
    assert price(lo)[0] < F(1, 2) <= price(hi)[0]
    gain = price(1)[0] * 2**21 / F(".2811038975")
    assert gain < 100
    print("sieve", bits, "loss", float(loss), "gain", float(gain))
    for count in (1, 4, 5, 10, 1000, lo, hi):
        value, order, pivot = price(count)
        print("  list", count, float(value), order, pivot)
    return hi


def reciprocal_band(start, end):
    """Enclose sum 1/p on (2^start,2^end] from two Mertens estimates."""
    lo, hi = log_interval(F(end+start, end-start))
    for power in (start, end):
        eta = 1/(2*(power*LOG_LO)**2)
        lo -= eta/(1-eta)
        hi += eta/(1-eta)
    return F(int((lo-F(1, 2**start))*10**7), 10**7), F(ceil(hi*10**7), 10**7)


def lower_score(y):
    return 1-y+comb(y, 2)-comb(y, 3)


def penalty(y):
    return 1-y+comb(y, 2)


def binomial_coefficients(values):
    row = list(values)
    coefficients = []
    while row:
        coefficients.append(row[0])
        row = [y-x for x, y in zip(row, row[1:])]
    return coefficients


def expectation(function, degree, band):
    lower, upper = band
    coeff = binomial_coefficients(function(i) for i in range(degree+1))
    lo = hi = F(coeff[0])
    for i, value in enumerate(coeff[1:], 1):
        repeated = comb(i, 2)*upper**(i-1)/2**25
        small = value*(lower**i-repeated)/factorial(i)
        large = value*upper**i/factorial(i)
        lo += min(small, large)
        hi += max(small, large)
    return lo, hi


def skip_cost(split, stop, mixed, count, bits, attempts, mixture=False):
    low = reciprocal_band(25, split)
    high = reciprocal_band(split, stop)
    def constant_penalty(_):
        return 1

    penalty_fn = penalty if mixed else constant_penalty
    score = lower_score
    if mixture:
        score, penalty_fn = mixed_cubic, mixed_penalty
    main = expectation(score, 3, low)
    drop = expectation(penalty_fn, 2, low)
    mean = main[0]-high[1]*drop[1]
    assert 0 < mean < 1
    cross = expectation(lambda y: score(y)*penalty_fn(y), 5, low)
    square = expectation(lambda y: score(y)**2, 6, low)
    drop_square = expectation(lambda y: penalty_fn(y)**2, 4, low)
    negative = min(high[0]*cross[0], high[1]*cross[0])
    variance = (square[1]-2*negative+(high[1]+high[1]**2)*drop_square[1]-mean**2)
    # L1 coefficient count of a centered score as a sum of strike monomials.
    def prime_cap(bits):
        return ceil(F("1.25506")*2**bits/(bits*LOG_LO))

    low_count = prime_cap(split)
    weight = 2+sum(comb(low_count, j) for j in range(1, 4))
    weight += prime_cap(stop) * (sum(comb(low_count, j) for j in range(3)) if mixed else 1)
    assert high[1] < 1 and low[1]+high[1] < F("1.25")
    rounding = F(weight**2, 2**bits)
    threshold = mean-F(attempts-1, count)
    assert threshold > 0
    bad = (variance/count+rounding) / threshold**2
    return mean, variance, rounding, bad


def skip_controls():
    stats = Counter()
    assert binomial_coefficients(lower_score(x)**2 for x in range(7)) == [1, -1, 1, -1, 2, 10, 20]
    for mixed in (False, True):
        def score(x, y):
            return lower_score(x)-y*(penalty(x) if mixed else 1)

        for x, y in product(range(16), repeat=2):
            assert score(x, y) <= int(x+y == 0)
            assert score(x, y) >= score(x, y+1)
            stats["nonmonotone"] += score(x, y) < score(x+1, y)
            for average in (0, F(1, 3), 1):
                assert score(x, average) >= score(x+1, average)
            stats["minorants"] += 1
        primes = (5, 7, 11, 13)
        period = 5*7*11*13
        for distance in (1, 2, 3, 4, period):
            def row(t):
                return score(sum(t % p == 0 for p in primes[:3]), int(t % 13 == 0))

            values = [(row(x), row(x+distance)) for x in range(period)]
            mean = F(sum(x for x, _ in values), period)
            pair = F(sum(x*y for x, y in values), period)
            assert (pair > mean**2) == (distance == period)
            stats["covariances"] += 1
            for span in (149, 701, 4066):
                second = sum((F(x+y, 2)-mean)**2 for x, y in values[:span])/span
                expected = sum((F(x+y, 2)-mean)**2 for x, y in values)/period
                assert abs(second-expected) <= (9+7*int(mixed)+abs(mean))**2 / span
                stats["partial"] += 1

    # Compare observed prime choices with the two charged events for each list.
    for offset, jump in product(range(10), (2, 6, 10)):
        values = [101+2*offset+jump*i for i in range(10)]
        primes = {v for v in values if fmpz(v).is_prime()}
        survivors = [v for v in values if all(v % p for p in (5, 7, 11, 13))]
        for size in range(2, 9):
            prefix = values[:size]
            assert (not primes.intersection(survivors[:2]) or primes.intersection(prefix)
                    or len(set(prefix).intersection(survivors)) < 2)
            stats["skips"] += 1
    assert stats["nonmonotone"]
    print("skip controls", dict(stats))


def mixed_cubic(y):
    return 1-y+F(17, 20)*comb(y, 2)-F(11, 20)*comb(y, 3)


def mixed_penalty(y):
    return 1-F(4, 5)*y+F(3, 5)*comb(y, 2)


def variation():
    # At most one active fixed-endpoint boundary away from the tip.
    c_lo, c_hi = F(".3396"), F(".3397")
    assert F(1, 4)+3*c_lo/4 > F(1, 2)
    assert F(1, 4)-3*c_hi/4+24*((c_lo-F(1, 2**60))/16)**2 > F(".005")
    frequency = 1/c_lo+F(1, 2**396)
    flat = (F(10, 2**24)+F(2, 2**60))*frequency
    tip = (F(1415, 1000*2**12)+F(2, 2**60))*frequency
    assert flat < F(".00000176") and tip < F(".00102")
    print("aligned variation", float(flat), "per endpoint at tip", float(tip))


def extra_controls():
    tests = Counter()
    for y in range(20):
        assert mixed_cubic(y) == (lower_score(y)+9*F((1-y)*(y-3)*(y-4), 12))/10
        assert mixed_penalty(y) == (2*penalty(y)+3*F((y-2)*(y-3), 6))/5
        for h in range(20):
            assert mixed_cubic(y)-h*mixed_penalty(y) <= int(y+h == 0)
            tests["mixtures"] += 1

    # Fixed free-coordinate bins along an exposed root fiber. Count switch locations.
    size, c, length = 128, 9*3**3, 1024
    low = 12
    for high, bins in product((length, 5*c), (2, 4, 8)):
        records = []
        for a in range(length):
            obs = []
            for j in range(6):
                target = 3+low*(a+high*j)
                for r in normal_indices(roots(target, 5), 3*c, axis(size, 2)):
                    t = (target-first(r)+24*((c-3)//16)**2)//(3*c)
                    if -32 <= t < 32:
                        obs.append((j, r, t % (low//3), (t+32)*bins//64))
            records.append(obs)
        changes = sum(x != y for x, y in zip(records, records[c:]))
        assert changes <= size*(bins+1)
        tests["bins"] += changes

    # Shared prime classes on small two-row translations.
    primes = (5, 7, 11)
    period = 5*7*11
    values = [lower_score(sum(x % p == 0 for p in primes)) for x in range(period)]
    for gap in range(1, period+1):
        covariance = F(sum(a*b for a, b in zip(values, values[gap:]+values[:gap])), period)
        covariance -= F(sum(values), period)**2
        # Dropping all degree restrictions only increases the absolute bound.
        mass = F(1)
        loss = F(0)
        centered = F(1)
        for p in primes:
            overlap = F(1, p) if gap % p == 0 else F(1, p*p)
            mass *= 1+F(2, p)+overlap
            loss += overlap
            centered *= 1+overlap
        assert abs(covariance) <= mass*loss
        assert abs(covariance) <= centered-1
        tests["shared gaps"] += 1
        tests["positive"] += covariance > 0
    assert tests["bins"] and tests["positive"]
    print("extra controls", dict(tests))


def shared_shift(moments, copies):
    slots = 15*2**22
    _, rate = reciprocal_band(25, 68)
    assert rate < F("1.01")
    exception = 2*slots**2*rate**32/factorial(32)
    assert 68*32 < 166096798
    # If at most 31 shared primes occur, the absolute product is below eight.
    log_mass = 2*rate+F(32, 2**25)
    assert log_mass < 3*LOG_LO
    covariance = F(8*32, 2**25)
    centered = F(33, 2**25)
    exposure = F(32, 2**25)
    assert exposure/(1-exposure) < centered
    for split in (55, 56):
        low = reciprocal_band(25, split)
        high = reciprocal_band(split, 68)
        assert low[1] < 1 and high[1] < 1 and low[1]+high[1] < F("1.01")
    stability = 15*F(copies, 2**396)*(2**24+4)
    for count, attempt in ((1024, 5), (3500, 700)):
        prime = menu_bound(moments, count, copies)[0]
        mean, variance, error, miss = skip_cost(55, 68, True, count, 350, attempt)
        margin = mean - F(attempt-1, count)
        additional = covariance / margin**2 + exception
        print("larger selection", count, attempt, "prime", float(prime), "stable", float(stability),
              "independent", float(prime+miss+stability),
              "common", float(prime+miss+stability+additional),
              "centered", float(prime+miss+stability+centered/margin**2+exception))
    count = 720
    prime = menu_bound(moments, count, copies)[0]
    mean, variance, error, miss = skip_cost(56, 68, True, count, 350, 5, True)
    covariance_cost = F(9, 2**25)/(mean-F(4, count))**2
    assert reciprocal_band(25, 68)[1] < F("1.01")
    result = prime+miss+covariance_cost+stability
    common = prime+miss+stability+centered/(mean-F(4, count))**2+exception
    print("mixture", *(float(x) for x in
                       (mean, variance, error, miss, prime, covariance_cost, result, common)))
    assert result < common < F(".01")


def combined():
    bits = 350
    count = 1024
    copies = 1 << bits
    moments = prime_moments(bits)
    prime, order, pivot = menu_bound(moments, count, copies)
    # The order-13 Hölder check avoids floating-point roots.
    holder = F(".007268")
    assert (holder-count*F(12, copies))**13 >= count**12*factorial(13)*moments[13]/copies**13
    assert prime <= holder
    # Each macroscopic tangent has at most two normals, one interval per normal.
    unstable = 15*F(2**bits, 2**396)*F(".3397")*(1+4*2**22)
    print("combined prime", float(prime), order, float(F(pivot, copies)), "changes", float(unstable))
    for split, stop, mixed in ((54, 60, False), (54, 68, False), (55, 68, False),
                               (55, 80, False), (50, 68, True), (51, 68, True),
                               (61, 68, False), (55, 68, True), (58, 68, True)):
        mean, variance, error, failure = skip_cost(split, stop, mixed, count, bits, 5)
        bound = failure+prime+unstable
        if stop == 68:
            assert bound < F(".03")
        print("combination", split, stop, mixed, *(float(x) for x in
              (mean, variance, error, failure, bound)))
    shared_shift(moments, copies)


def physical():
    m, k, exponent = 166096402, 166096420, 104795161
    log3_low, log3_high = log_interval(2)
    lower = exponent*log3_low-m*LOG_HI
    upper = exponent*log3_high-m*LOG_LO
    # Bound log(3^e/M) by comparison with rational endpoints.
    for bound, side in ((F(".3396"), -1), (F(".3397"), 1)):
        q = (1+bound)/(1-bound)
        log_inv_lo, log_inv_hi = log_interval(q)
        if side < 0:
            assert -log_inv_lo < lower
        else:
            assert -log_inv_hi > upper
    assert exponent % 4 == 1 and lower + 4*log3_low > 0
    assert 3*F(".3396") > 1 and 1 < 4*F(".3396") < 4*F(".3397") < 2
    b = k+378
    assert b == m+396 and k-461+b+22+1+5 == 2*k-55
    assert 3*(110944625+4)-2*k == 641047
    stages = exponent.bit_length()
    assert 2**(stages-1) < exponent+1 <= 2**stages
    print("root stages", stages, stages*15, stages*15*2**22)
    cell = F("30.865")/(190*LOG_LO)*(1+F(45, 2**16))
    assert cell < F(".235")
    print("cell", float(cell))
    sieve_bound(25)
    count = sieve_bound(32)
    positions = 15*2**22
    overhead = 75*86400+3*3600+15*22+F(4*positions, 1000)
    for unit in (0, F(".001")):
        proof = 553440983*F(".0066899224")+774689161*unit
        remaining = 365*86400-overhead-2*proof
        primaries = (365*86400-overhead)//proof-1
        years = (overhead + (count+1)*proof)/(365*86400)
        print("calendar", float(proof), int(remaining), primaries, float(years))


if __name__ == "__main__":
    if argv[1:] == ["transfer"]:
        experiment(True)
    elif argv[1:] == ["development"]:
        experiment(False)
    else:
        assert not argv[1:]
        arithmetic()
        changes()
        physical()
        skip_controls()
        variation()
        extra_controls()
        combined()
