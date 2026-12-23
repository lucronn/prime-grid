"""Coprime tangent walks, prime-selection bounds and window transfer tests."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, log, prod
from random import Random
from sys import argv
from time import process_time

import numpy as np
from flint import fmpz

from prime_cube_compact import LOG_HI, LOG_LO, log_interval
from prime_norm_hidden_window import menu_bound
from prime_norm_window_ternary import (
    axis, direct, first, intervals, reciprocal_band, roots, skip_cost, strong,
)
from structure import primes_through


DEV = ((41, 17), (49, 21), (57, 25))
TRANSFER = ((69, 29), (77, 33), (85, 37))
SLOTS = 2**22
POSITIONS = 15*SLOTS
RATE = F("30.865")/(83048000*F(".69314718"))
ROUNDING = 1+F(1, 2**700)


def lift(label, p, depth):
    assert depth > 0 and label % p == 1
    modulus = p
    y = precision = 1
    while precision < depth:
        precision = min(2*precision, depth)
        modulus = p**precision
        error = (3 - label % modulus * (y*y % modulus)) % modulus
        y = y*((error + (error % 2)*modulus)//2) % modulus
    z = label*y % modulus
    assert (y*z) % modulus == 1 and z % p == 1
    return z, y


def by_digits(label, p, depth):
    z, power = 1, p
    for _ in range(1, depth):
        z, = (x for x in range(z, power*p, power) if (x*x-label) % (power*p) == 0)
        power *= p
    return z


def with_three(value, power, residue):
    return value + power*((residue-value)*pow(power, -1, 3) % 3)


def walk(target, step, p, depth):
    """Return intercept and slot increment for every normal class."""
    modulus = p**depth
    label, delta = 32*target+31, 32*step
    assert delta % p**((depth+1)//2) == 0
    z, y = lift(label, p, depth)
    motions = []
    for sign in (1, -1):
        start = (sign*z-2)*pow(8, -1, modulus) % modulus
        speed = sign*delta*y*pow(16, -1, modulus) % modulus
        if p == 3:
            motions.append((start, speed))
        else:
            increment = with_three(speed, modulus, 0)
            for residue in (0, 1):
                motions.append((with_three(start, modulus, residue), increment))
    return motions


def classes(motions, j, period):
    return [(a+j*b) % period for a, b in motions]


def hits(target, c, residues, size):
    return sorted(r for r, _, _ in intervals(
        target, 0, 1, c, residues, axis(size, 2), axis(size, 4)))


def flags(target, step, length, size, e, v, shared):
    rows = []
    for c, p, depth in ((3**e, 3, e+1), (-13**v, 13, v)):
        if shared:
            motions = walk(target, step, p, depth)
        row = []
        for j in range(length):
            current = target + j*step
            if not shared:
                motions = walk(current, 0, p, depth)
            row.append(len(hits(current, c, classes(motions, j, 3*abs(c)), size)) % 2)
        rows.append(row)
    return rows


def parameters(e, v, shared):
    c = 3**e
    size = 4*(25000*c//33965)
    low = 1 << (c.bit_length()+3)
    h = (size.bit_length()-1)//3
    stride = 1365 << h
    origin = size**2//4
    start = origin + (-1-origin) % (1 << h)
    for target in range(start, start+stride, 1 << h):
        if all((32*target+31) % p == a for p, a in ((3, 1), (5, 2), (7, 3), (13, 1))):
            break
    else:
        raise AssertionError("wheel has no solution")
    high = low
    if shared:
        high = 3**((e-1)//2) * 13**((v-1)//2)
        while high < low:
            high *= 2
        target += 16*low*stride
    assert low <= high < 2*low
    assert 4*target >= size**2 and 2*(target+16*high*stride) < size**2
    return size, low, stride, target, high


def ranges():
    end = 0
    for e, v in DEV + TRANSFER:
        for shared in (False, True):
            size, low, stride, start, high = parameters(e, v, shared)
            assert start >= end
            end = start + stride*(15*high+low)
            print("band", e, v, int(shared), (32*start+31).bit_length(), high/low,
                  3**e/size, 13**v/size, end/size**2)


def panel(e, v, shared, timings):
    size, low, stride, base, high = parameters(e, v, shared)
    seed = 231000+10*e+int(shared)
    rng, control = Random(seed), Random(seed+10000)
    small = primes_through(97)
    count = 64 if (e, v) in DEV else 384
    used, records = set(), []
    while len(records) < count:
        word = rng.randrange(low)
        if word in used:
            continue
        used.add(word)
        order = list(range(16))
        rng.shuffle(order)
        target, step = base+stride*word, stride*high
        tick = process_time()
        a, b = flags(target, step, 16, size, e, v, shared)
        score = [x+y for x, y in zip(a, b, strict=True)]
        pick = max(order, key=score.__getitem__)
        timings["shared" if shared else "original"] += process_time()-tick
        if shared:
            assert [a, b] == flags(target, step, 16, size, e, v, False)
        labels = [32*(target+i*step)+31 for i in range(16)]
        tick = process_time()
        survivors = [i for i in order if all(labels[i] % p for p in small)]
        first_sieved = survivors[0] if survivors else order[0]
        timings["sieve"] += process_time()-tick
        tick = process_time()
        both = max(survivors, key=score.__getitem__, default=order[0])
        timings["joint after sieve"] += process_time()-tick
        tick = process_time()
        truth = [int(bool(fmpz(y).is_prime())) for y in labels]
        assert all(x == strong(y) for x, y in zip(truth, labels, strict=True))
        timings["labels"] += process_time()-tick
        shuffled = truth.copy()
        control.shuffle(shuffled)
        records.append((sum(truth), truth[pick], truth[order[0]], truth[first_sieved],
                        truth[both], shuffled[pick], shuffled[both], score.count(2),
                        sum(truth[i] for i in order if score[i] == 2),
                        truth[max(order, key=a.__getitem__)], truth[max(order, key=b.__getitem__)],
                        int(2 in score), len(survivors)))
    data = np.array(records, dtype=np.int64)
    print("panel", e, v, int(shared), count, data.sum(axis=0).tolist())
    return data


def ratios(data, shared):
    rng = np.random.default_rng(231+int(shared))
    draws = np.zeros((8192, 5), dtype=np.int64)
    for sample in data:
        groups, counts = np.unique(sample[:, :5], axis=0, return_counts=True)
        draws += rng.multinomial(len(sample), counts/len(sample), size=len(draws)) @ groups
    totals = sum(sample.sum(axis=0) for sample in data)
    n = sum(map(len, data))
    truth, top, _, _, both, _, _, flags_count, marked = totals[:9]
    print("transfer", int(shared), n, totals.tolist(), "recall", top/truth, both/truth,
          "uniform", 16*top/truth, "intersection enrichment", 16*n*marked/(truth*flags_count))
    passed = True
    for choice, reference in ((1, 2), (1, 3), (4, 3)):
        assert np.all(draws[:, reference] > 0)
        ratio = totals[choice]/totals[reference]
        endpoints = np.quantile(draws[:, choice]/draws[:, reference], [1/240, 239/240])
        print("paired", choice, reference, ratio, endpoints.tolist())
        passed &= bool(ratio > 1.10 and endpoints[0] > 1)
    return passed


def experiment(transfer):
    panels = TRANSFER if transfer else DEV
    timings = Counter()
    passed = []
    for shared in (False, True):
        data = [panel(e, v, shared, timings) for e, v in panels]
        if transfer:
            passed.append(ratios(data, shared))
    if transfer:
        print("confirmation gate", all(passed))
    print("CPU", dict(timings))


def bin_read(target, step, c, start, speed, j, size, bits):
    scale = 1 << bits
    d = 3*abs(c)
    assert d < 3*size
    phase = (scale*start//d + j*(scale*speed//d) + scale//2) % scale - scale//2
    if phase+j+1 >= scale//2:
        return None
    x = phase*(scale*d//size)//scale
    error = 3*(j+1)+2
    if x-error >= scale//2 or x+error < -scale//2:
        return False
    if x-error < -scale//2 or x+error >= scale//2:
        return None
    g = 2*x*x//scale + x//size
    # Include a bound for the two floors and the linear term.
    margin = 4*error+2
    ends = []
    for t in (-size//4, size//4-1):
        value = target+24*((c-3)//16)**2-3*c*t
        ends.append(scale*value//size**2 + j*(scale*step//size**2))
    lo, hi = sorted(ends)
    if g-margin >= lo+j+1 and g+margin <= hi:
        return True
    if g+margin < lo or g-margin >= hi+j+1:
        return False
    return None


def controls():
    rng = Random(731)
    stats = Counter()
    for p, depth in product((3, 13), range(1, 13)):
        for _ in range(20):
            label = 1+p*rng.randrange(p**depth)
            z, _ = lift(label, p, depth)
            assert z == by_digits(label, p, depth)
            stats["lifts"] += 1
    for e, v, m in ((5, 1, 9), (5, 5, 10), (9, 5, 9), (1141, 489, 1810)):
        size = 1 << m
        stride = 39*4
        high = 3**((e-1)//2)*13**((v-1)//2)
        base = size**2//4
        base += next(t for t in range(39) if (32*(base+t)+31) % 39 == 1)
        for _ in range(24 if m < 100 else 2):
            target = base+stride*rng.randrange(size)
            step = stride*high*rng.randrange(1, 4)
            for c, p, depth in ((3**e, 3, e+1), (-13**v, 13, v)):
                moves = walk(target, step, p, depth)
                d = 3*abs(c)
                for j in range(12):
                    current = target+j*step
                    values = classes(moves, j, d)
                    assert sorted(values) == sorted(classes(walk(current, 0, p, depth), 0, d))
                    assert all(((8*r+2)**2-32*current-31) % d == 0 for r in values)
                    if p == 3:
                        assert sorted(values) == sorted(roots(current, e))
                    stats["sets"] += 1
                    stats["frozen failures"] += set(values) != set(classes(moves, 0, d))
                    accepted = hits(current, c, values, size)
                    if m < 100:
                        assert accepted == direct(current, c, axis(size, 2), axis(size, 4), False)
                        stats["direct sites"] += size
                    if d < 3*size and d > size:
                        for (start, speed), r in zip(moves, values, strict=True):
                            actual = any(a % d == r for a in accepted)
                            for bits in (12, 96):
                                answer = bin_read(target, step, c, start, speed, j, size, bits)
                                assert answer is None or answer == actual
                                stats["bin reads"] += 1
                                stats[f"fallback {bits}"] += answer is None
    # Plant legal boundary coordinates for both slope orientations.
    for c in (243, -13):
        size = 640 if c > 0 else 36
        d = 3*abs(c)
        for r in (-size//2-1, -size//2, 0, size//2-1, size//2):
            for t in (-size//4-1, -size//4, size//4-1, size//4):
                target = first(r)+3*c*t-24*((c-3)//16)**2
                expected = r in axis(size, 2) and t in axis(size, 4)
                assert (r in hits(target, c, [r % d], size)) == expected
                if r in axis(size, 2):
                    verdict = bin_read(target, 0, c, r % d, 0, 0, size, 96)
                    assert verdict is None or verdict == expected
                    stats["edge fallback"] += verdict is None
                stats["edge"] += 1
    for e, v in ((5, 5), (9, 5)):
        u, w = 3**e, 13**(v-1)
        for a in range(300):
            target = 21+39*a
            assert (32*target+31) % 39 == 1
            residues = []
            for c, p, depth, period in ((u, 3, e+1, u), (-13*w, 13, v, w)):
                r = walk(target, 0, p, depth)[0][0]
                difference = ((8*r+2)**2-32*21-31) % (3*abs(c))
                factor = 32*39
                common = 3 if p == 3 else 39
                residues.append(difference//common*pow(factor//common, -1, period) % period)
            a0, a1 = residues
            assert a0+u*((a1-a0)*pow(u, -1, w) % w) == a
            assert (a+u*w) % w == a1 and (a+u*w) % u == a0
            stats["inversions"] += 1
    for p, n in ((3, 6), (13, 5)):
        delta = p**((n-1)//2)
        predicted = (1+delta*pow(2, -1, p**n)) % p**n
        assert (predicted**2-1-delta) % p**n
    assert stats["frozen failures"] and stats["fallback 12"] and stats["edge fallback"]
    print("controls", dict(stats))



def physical():
    m, e, v = 166096402, 104795161, 44885585
    log3_lo, log3_hi = log_interval(2)
    aux_lo, aux_hi = log_interval(F(29, 3))
    log13_lo, log13_hi = 4*LOG_LO-aux_hi, 4*LOG_HI-aux_lo
    c_lo, c_hi = F(".3396"), F(".3397")
    d_lo, d_hi = F(".71005"), F(".71006")
    for depth, lo, hi, left, right in ((e, log3_lo, log3_hi, c_lo, c_hi),
                                       (v, log13_lo, log13_hi, d_lo, d_hi)):
        lower, upper = depth*lo-m*LOG_HI, depth*hi-m*LOG_LO
        assert -log_interval((1+left)/(1-left))[0] < lower
        assert upper < -log_interval((1+right)/(1-right))[1]
        assert depth % 4 == 1 and lower+4*lo > 0
    assert F(".0786")**2 < c_lo*d_lo/39 < c_hi*d_hi/39 < F(".079")**2
    assert 1 < 16*F(".0786") < 16*F(".079") < 2
    assert e+1 <= 2**27 and v <= 2**26 and e+1 > 2**26 and v > 2**25
    assert 2*83048000+700 < m+396
    assert -443+396+1+22 == -24
    assert F(1, 4)+F(1, 2**24)+F(1, 2**100) < F(".250001")
    # The signed free interval for -D covers every on-axis normal.
    tiny = F(1, 2**60)
    assert F(".250001")+24*((d_hi+tiny)/16)**2 < 3*d_lo/4-tiny
    assert F(1, 2)+tiny < F(1, 4)+3*d_lo/4
    # For C, only the upper free endpoint restricts the normal.
    assert F(1, 4)+3*c_lo/4 > F(1, 2)+tiny
    lower = F(1, 4)+24*((c_lo-tiny)/16)**2-3*c_hi/4
    upper = F(".250001")+24*(c_hi/16)**2-3*c_lo/4+tiny
    assert F(".005") < lower < upper < F(".0065")
    assert 2*(F(".052")*3*c_hi)**2+tiny < lower
    assert F(".488")*3*c_hi+tiny < F(1, 2)
    assert F(".236")*3*d_lo-tiny > F(1, 2)
    assert F(".11")*3*d_hi < F(1, 2)
    # Conservative guard widths for the two fixed-point tests.
    error = 3*SLOTS+2
    assert error < 2**24
    assert 2*(4*error+2)+SLOTS < 2**27
    assert 10*(F(1, 2**68)+F(1, 2**111))+tiny**2 < F(1, 2**64)
    fallback = POSITIONS*(22*F(1, 2**67)+3*F(1, 2**64))
    assert fallback < F(1, 2**35)
    print("walk", 15*(27+26), POSITIONS*(27+26), "fallback", float(fallback))
    print("physical thresholds", float(lower), float(upper))


def exponential_cap(x):
    assert 0 < x < 32
    return sum(x**j/factorial(j) for j in range(96)) + 2*x**96/factorial(96)


def upper_root(value, degree):
    """Twelve-place outward rounding, certified by raising back to the power."""
    scale = 10**12
    guess = int(scale*2**((log(value.numerator, 2)-log(value.denominator, 2))/degree))
    while F(guess, scale)**degree < value:
        guess += 1
    return F(guess, scale)


def rectangles():
    b = 166096402+257
    assert reciprocal_band(25, 40)[1]+F(1, 2**25) < F(".474")
    gaps = comb(64, 2)
    tail = F(gaps*b, 40*(2**40-1))
    assert tail < F(".007614") and F(800*gaps, 2**25) < F(".05")
    bad = gaps*(1+F(1, 2**16))*F(".474")**6/prod(range(795, 801))
    mean = exponential_cap(tail)*(exponential_cap(F(".05"))
                                +bad*exponential_cap(63*F(".474")))
    assert mean < F("1.061")
    assert RATE > F(1, 2**21)
    assert ROUNDING*mean*(1+F(8**16, 2**(256-8*21))) < F("1.062")
    loss = 15*F(1, 2**140)*(2+12*SLOTS)
    assert loss < F(1, 2**110)
    print("corners", float(bad), float(mean), "loss", float(loss))
    for guesses, bits in ((1, 33), (5, 31), (100, 26), (17846, 18)):
        for r in (2, 5, 8):
            count = guesses+POSITIONS*loss
            moment = F("1.062")*factorial(r*r)*RATE**(r*r)
            raised = POSITIONS**r*moment
            power = r*(r-1)
            rect = upper_root(raised*count**power, r*r)
            charge = (1+r*bits*LOG_HI)**(r-1)
            threshold = upper_root(raised*(count+F(POSITIONS, 2**bits))**power*charge, r*r)
            print("list", guesses, r, float(rect+loss), float(threshold+loss))
            if guesses == 5 and r == 8:
                assert rect+loss < F(".000511") and threshold+loss < F(".000903")


def dense_ties():
    # Per bump, Fourier absolute mass one and average at least .020*.014.
    area = F(".020")*F(".014")
    discrepancy = (1+22*LOG_HI)/SLOTS + F(1, 2**85)
    fail = 2*discrepancy/area
    per_word = int(8*SLOTS*area)
    short = comb(15, 6)*fail**6
    success = short + 5*POSITIONS*RATE*ROUNDING/(10*per_word)
    print("uniform ties", per_word, float(fail), float(short), float(success))
    assert success < F(".002")


def fiber_bounds():
    for bits, t, every_bin, energy, orders in (
        (32, 152, False, True, (64, 128, 192)),
        (25, 149, False, True, (192, 214, 217, 220, 222)),
        (25, 174, True, False, (192, 247, 251, 254, 255)),
        (20, 156, True, True, (146, 148, 149)),
    ):
        copies = 2**bits
        drift = F(copies, 2**t)
        span = F(".079")*F(copies*2**(2*t), 2**396)
        phase_loss = (POSITIONS if every_bin else 15)*13*2**96*drift
        target_loss = 15*span*(1+int(energy)*4*(2**49+1))
        mask_loss = POSITIONS*(300*drift+60*span/2**47+F(1, 2**99))
        loss = phase_loss+target_loss+mask_loss
        print("shift", bits, t, float(phase_loss), float(target_loss), float(mask_loss))
        caps = {}
        for s in orders:
            extra = (s-1)*2*t
            if bits > 25:
                extra += comb(s, 2)*bits
            singular = F(extra, 25*(2**25-1))
            caps[s] = (POSITIONS * 2**(2*t)*comb(copies, s)
                       * factorial(s)*RATE**s*ROUNDING/(1-singular))
        for count in (1, 5, 100, 3500):
            bound, order, pivot = menu_bound(caps, count, copies)
            print("  proposal", count, float(bound+loss), order, pivot)
            if count == 5:
                assert bound+loss < F(".003")
                if t == 149:
                    assert bound+loss < F(".000625")
        if t == 149:
            lo, hi = 3500, 5000
            while hi-lo > 1:
                mid = (lo+hi)//2
                if menu_bound(caps, mid, copies)[0]+loss < F(1, 2):
                    lo = mid
                else:
                    hi = mid
            print("boundary", lo, hi, float(menu_bound(caps, lo, copies)[0]+loss),
                  float(menu_bound(caps, hi, copies)[0]+loss))



def grid_controls():
    stats = Counter()
    # Check complete bipartite densities and the exact discrete weights.
    n = 3
    for order in (2, 3):
        subsets = [set(k for k in range(n) if mask >> k & 1) for mask in range(1 << n)]
        tuples = list(product(range(n), repeat=order))
        factor = sum(F(1, (1+max(t))**order) for t in tuples)
        assert factor < 1+order*log_interval(2)[0]
        for rows in product(subsets, repeat=n):
            density = F(sum(len(set.intersection(*(rows[k] for k in t)))**order
                            for t in tuples), n**(2*order))
            for lengths in ((0, 1, 3), (2, 2, 1), (3, 1, 2), (3, 3, 3)):
                mass = F(sum(len(row.intersection(range(length))) for row, length
                             in zip(rows, lengths, strict=True)), n*n)
                weight = F(sum(max(1, k) for k in lengths), n*n)
                assert mass**(order**2) <= density*weight**(order*(order-1))*factor**(order-1)
                stats["nested"] += 1
            for width in (1, 2, 3):
                mass = F(sum(len(row.intersection(range(width))) for row in rows[:2]), n*n)
                assert mass**(order**2) <= density*F(2*width, n*n)**(order*(order-1))
                stats["rectangles"] += 1
    size = 8
    for x, y in product(range(size), repeat=2):
        best = max(range(2*size-1), key=lambda j: 2*j*x+2*j*y-j*j)
        assert best == x+y
        stats["argmax"] += 1
    # A diagonal indicator cannot be treated as a single rectangle.
    assert F(1, size)**4 > F(1, size)**2 * F(1, size**3)
    print("grid controls", dict(stats))


def simultaneous_step(derivatives, bins):
    seen = {}
    for i in range(bins*bins+1):
        key = tuple((i*a % d)*bins//d for a, d in derivatives)
        if key in seen:
            return i-seen[key]
        seen[key] = i
    raise AssertionError("pigeonhole")


def fiber_controls():
    stats = Counter()
    rng = Random(231)
    s = 3**2 * 13**2
    d3, d13 = 3**6, 3*13**5
    bins, copies = 32, 8
    length = 2**24+1
    shifted = 39*s
    for _ in range(24):
        q = rng.randrange(s)
        count = (length-1-q)//s+1
        origin = 21+39*q
        derivatives = [(walk(origin, shifted, p, depth)[0][1], modulus)
                       for p, depth, modulus in ((3, 6, d3), (13, 5, d13))]
        h = simultaneous_step(derivatives, bins)
        assert all(min(a*h % d, -a*h % d)*bins < d for a, d in derivatives)
        for x in range(copies):
            assert len({(y+x*h) % count for y in range(count)}) == count
            stats["permutations"] += 1
            for y in (0, count-1, rng.randrange(count)):
                new = (y+x*h) % count
                if new < y:
                    stats["wraps"] += 1
                    continue
                for j, (p, depth, d) in product((0, 1, 7), ((3, 6, d3), (13, 5, d13))):
                    before = walk(origin+(y+3*j)*shifted, shifted, p, depth)
                    after = walk(origin+(new+3*j)*shifted, shifted, p, depth)
                    for (u, speed), (v, changed) in zip(before, after, strict=True):
                        assert speed == changed and (v-u-x*h*speed) % d == 0
                        assert min((v-u) % d, (u-v) % d)*bins <= x*d
                        stats["phases"] += 1
                        for levels in (2, 4, 8):
                            if u*levels//d != v*levels//d:
                                assert min(u*levels % d, -u*levels % d)*bins <= levels*x*d
                                stats["changed bins"] += 1
    # Price an adaptively chosen multiplier by summing fixed-multiplier moments.
    for order in (2, 3, 4):
        totals = Counter()
        adaptive = 0
        for a in range(128):
            scores = []
            for h in range(1, 7):
                count = sum(bool(fmpz(127+96*(a+x*h)).is_prime()) for x in range(8))
                scores.append(comb(count, order))
                totals[h] += scores[-1]
            adaptive += max(scores)
        assert max(totals.values()) < adaptive <= sum(totals.values())
        stats["adaptive"] += 1
    assert stats["wraps"] and stats["changed bins"]
    print("fiber controls", dict(stats))



def weighted_controls():
    # Independent rational mesh coordinates, denominator larger than the shift length.
    n, p, q = 61, 67, 71
    r, s = 22, 24
    u, v = np.indices((p, q), dtype=np.int64)
    grid = np.arange(1-n, n, dtype=np.int64)[:, None, None]

    def bump(direction, modulus, width):
        offset = direction*grid % modulus
        return np.maximum(0, width-np.minimum(offset, modulus-offset))

    weights = (n-np.abs(grid))*bump(u, p, r)*bump(v, q, s)
    totals = weights.sum(axis=0)
    assert int(totals.min())*p*q >= n**2*r**2*s**2
    worst = []
    for modulus in (2, 3, 5, 7, 11, 35):
        freq = np.array([weights[residue::modulus].sum(axis=0)
                         for residue in range(modulus)])
        assert np.array_equal(freq.sum(axis=0), totals)
        delta = np.max(np.abs(modulus*freq-totals), axis=0)
        zero = (n-1) % modulus
        assert np.array_equal(delta, modulus*freq[zero]-totals)
        # Unnormalized discrepancy averaged over all grids, including the zero mode.
        assert int(delta.sum()) <= 2*n*r*s*modulus*p*q
        bound = F(2*p*q, n*r*s)
        deviations = delta/(modulus*totals)
        assert deviations.mean() < float(bound)
        worst.append((deviations.mean(), deviations.max()))
    assert max(b for _, b in worst) > float(bound)
    print("weighted grids", p*q, "classes", sum((2, 3, 5, 7, 11, 35)),
          "mean", max(a for a, _ in worst), "worst", max(b for _, b in worst),
          "cap", float(bound))


def after_sieve(bits, t=48):
    copies = 2**25
    span = F(".079")*F(2**bits, 2**396)
    movement = 15*span+POSITIONS*(300*F(1, 2**t)+60*span/2**47+F(1, 2**99))
    assert 4*F(2**t, 2**512) < F(1, 2**bits)
    assert 512+bits < min(52397580, 22442791)
    for count in (250, 350):
        # First price a stronger observation, then only slopes and masks.
        precision = 149
        orders = (214, 217, 220)
        debit = F(".00000101")
        if t == 47:
            precision = 71 if count == 250 else 70
            orders = (109, 110, 111)
            length = F(".079")*F(copies*2**(2*precision), 2**396)
            debit = 15*length+POSITIONS*(300*F(copies, 2**precision)
                                          +60*length/2**47+F(1, 2**99))
        caps = {}
        for order in orders:
            singular = F((order-1)*2*precision, 25*(2**25-1))
            caps[order] = (POSITIONS*2**(2*precision)*comb(copies, order)*factorial(order)
                           *RATE**order*ROUNDING/(1-singular))
        prefix = menu_bound(caps, count, copies)[0]+debit
        for split in ((39, 40, 41) if t == 48 else (41,)):
            mean, variance, rounding, _ = skip_cost(split, 68, True, count, bits-2*t, 5)
            crt = 90*rounding
            miss = (variance/count+crt)/(mean-F(4, count))**2
            upper = prefix+movement+miss
            print("sieve", bits, t, count, split, *(float(x) for x in
                  (prefix, movement, mean, variance, crt, miss, upper)))
            if bits == 384 and split == 40:
                assert upper < F(".1")
            if t == 47:
                # Random-box proof bounds the expected cost by (1+2^-300)
                # per involved row, with at most two rows in a product.
                assert 2*bits+312 < 22442791
                assert 30*(1+F(1, 2**300)) < 31
                refined = (variance/count+31*rounding)/(mean-F(4, count))**2
                print("box", count, float(refined), float(prefix+movement+refined))
                if count == 350:
                    assert prefix+movement+refined < F(".04")



def strike_information():
    # Log wheel product error after the higher powers are removed.
    coeff = 1/(2*LOG_LO**2)
    assert coeff/(1-coeff/25**2)+F(25**2, 2**25) < F("1.05")
    margin = F("2.1")/25
    assert 6*(1+7+68+22) < 166096798
    for stop in (64, 65, 68):
        lo, hi = (SLOTS*(stop-25+sign*margin) for sign in (-1, 1))
        gap = 166096798-hi if stop == 64 else lo-166096798
        assert gap > 0
        variance = stop*hi
        fourth = 3*variance**2 + stop**2*variance + 1
        sixth = 15*variance**3 + 25*stop**2*variance**2 + stop**4*variance + 1
        print("labeled", stop, *(float(x) for x in
              (lo, hi, gap, 15*fourth/gap**4, 15*sixth/gap**6)))
        if stop == 68:
            assert 15*fourth/gap**4 < F(".000000356")
    stats = Counter()
    bitmaps = {}
    for a in range(256):
        value, modulus, mask = 0, 1, 0
        for p in primes_through(29):
            if p < 5:
                continue
            struck = [j for j in range(4) if (127+96*(a+8*j)) % p == 0]
            if not struck:
                continue
            j, = struck
            mask |= 1 << j
            residue = (-127*pow(96, -1, p)-8*j) % p
            value += modulus*((residue-value)*pow(modulus, -1, p) % p)
            modulus *= p
        assert value == a % modulus
        if modulus >= 256:
            assert value == a
            stats["covered"] += 1
            stats["same bits"] += mask in bitmaps
            bitmaps[mask] = a
        else:
            stats["short"] += value+modulus < 256
    assert min(stats.values()) > 0
    print("labeled controls", dict(stats))



if __name__ == "__main__":
    if argv[1:] == ["development"]:
        experiment(False)
    elif argv[1:] == ["transfer"]:
        experiment(True)
    else:
        assert not argv[1:]
        ranges()
        controls()
        physical()
        rectangles()
        dense_ties()
        fiber_bounds()
        grid_controls()
        fiber_controls()
        weighted_controls()
        after_sieve(374)
        after_sieve(384)
        after_sieve(384, 47)
        strike_information()
