"""Complete primitive waves, signed branch pairing and cross-row isolation."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from math import isqrt
from random import Random

import numpy as np
from flint import fmpz

from prime_norm_half_lottery_carries import centered
from prime_norm_half_lottery_euler import HIGH, LOW, log_bounds
from prime_norm_half_lottery_lifts import centered as centered_lattice
from prime_norm_half_lottery_lifts import metric, reduce_basis
from prime_norm_half_lottery_plateaus import brackets, high_root, inverse
from prime_norm_half_lottery_lines import first, interval, second


def sites(target):
    """Direct discriminant test on ordinary integers, including both branches."""
    for t in interval(8, 3, -target):
        remainder = target-second(t)
        disc = 1+24*remainder
        root = isqrt(disc)
        if root*root == disc:
            for e, sign in product((0, 1), (1, -1)):
                v, rem = divmod(1-6*e+sign*root, 12)
                if rem == 0:
                    assert first(v, e) == remainder
                    yield v, t, e


def geometry(target, size):
    domain = interval(8, 3, -target)
    start = (domain.start+size//2)//size
    stop = (domain.stop-1+size//2)//size+1
    return tuple((e, y, low, end) for e in (0, 1) for y in range(start, stop)
                 for low, end in brackets(target, e, size, y))


def cells(geometry_rows):
    return [(e, x, y) for e, y, low, end in geometry_rows for x in range(low, end)]


def branch_data(target, size, s):
    r = centered(inverse(s, target, 0, size), size)
    other = centered(inverse(s, target, 1, size), size)
    delta = 1 if size % 3 == 1 else -1
    shift = (delta*size-1)//3-r-other
    assert shift in (0, delta*size)
    return r, other, delta-3*(shift//size)


def shift_value(numerator, period):
    return numerator*pow(3, -1, period) % period


def residues(target, size, s, bins, period):
    """Collapse both branches with orientation measured from the first root."""
    r, other, numerator = branch_data(target, size, s)
    offset = shift_value(numerator, period)
    heights = {y for e, x, y in bins}
    roots = {y: high_root(size*y+s, target, 0, size, period) for y in heights}
    for e, x, y in bins:
        v = size*x+(other if e else r)
        t = size*y+s
        value = (-x-offset if e else x)-roots[y]
        yield value % period, (v, t, e)


def pulse(counter):
    half = len(counter)//2
    return counter[:half]-counter[half:]


def projection_checks(target, size, bins, stats):
    period = 4*size
    arrays = np.zeros((2, period, period), dtype=np.int64)
    for e, x, y in bins:
        arrays[e, y % period, (x if not e else -x) % period] += 1
    spectra = np.fft.fft2(arrays)
    odd = np.arange(1, period, 2)
    slopes = set()
    plane = np.zeros_like(arrays[0])
    heights = np.arange(period)
    first_energy = 0
    for s in range(-size//2, size//2):
        intercept = high_root(s, target, 0, size, period)
        slope = (high_root(s+size, target, 0, size, period)-intercept) % period
        assert slope % 4 == 3 and slope not in slopes
        slopes.add(slope)
        plane[heights, (intercept+slope*heights) % period] ^= 1
        _, _, numerator = branch_data(target, size, s)
        shift = shift_value(numerator, period)
        hist = np.zeros((2, period), dtype=np.int64)
        for e, x, y in bins:
            address = (-x-shift if e else x)-slope*y-intercept
            hist[e, address % period] += 1
        rays = spectra[:, (-odd*slope) % period, odd]
        for e in (0, 1):
            phase = np.exp(2j*np.pi*odd*(intercept+shift*e)/period)
            assert np.max(np.abs(rays[e]*phase-np.fft.fft(hist[e])[odd])) < 1e-8
        first = pulse(hist[0])
        folded = pulse(hist.sum(axis=0))
        first_energy += int(first @ first)
        stats["rays"] += 1
        stats["active rays"] += int(np.any(folded))
        stats["nonzero traces"] += int(folded[0] != 0)
        stats["branch cancellation"] += int(not np.any(folded) and np.any(first))
    # Project onto odd horizontal frequencies and slopes 3 mod 4 by eight translations.
    quarter = period//4
    mask = sum(np.roll(arrays[0], (j*quarter, 3*j*quarter), axis=(0, 1)) for j in range(4))
    mask -= np.roll(mask, period//2, axis=1)
    assert int((mask*mask).sum())*period == 32*first_energy
    for offset in (1, shift_value(1, period), shift_value(-2, period)):
        moved = (arrays[0]+np.roll(arrays[1], -offset, axis=1)) % 2
        diff = moved ^ np.roll(moved, 1, axis=1)
        stats["moved support"] += int(moved.sum())
        stats["difference support"] += int(diff.sum())
        # Move the difference to the test plane before evaluating the scalar.
        adjoint = plane ^ np.roll(plane, -1, axis=1)
        assert (diff*plane).sum() % 2 == (moved*adjoint).sum() % 2
        stats["adjoints"] += 1


def scalar_checks():
    stats = Counter()
    for h in range(1, 6):
        size = 2**h
        targets = [0, 1, 13, 31, 47, 516, 12345, 147*size**2//16+11,
                   (14*size)**2+31, (28*size)**2+13]
        for target in targets:
            bins = cells(geometry(target, size))
            projection_checks(target, size, bins, stats)
            exact = set(sites(target))
            for q in range(4):
                period = 4*size*2**q
                found = set()
                totals = Counter()
                for s in range(-size//2, size//2):
                    hist = np.zeros(period, dtype=np.int64)
                    for value, point in residues(target, size, s, bins, period):
                        v, t, e = point
                        delta = first(v, e)+second(t)-target
                        assert (value == 0) == (delta % (size*period) == 0)
                        assert (value % (period//2) == 0) == (delta % (size*period//2) == 0)
                        if not delta:
                            found.add(point)
                        hist[value] += 1
                        stats["cells"] += 1
                    wave = np.fft.fft(hist)[1::2]
                    diff = pulse(hist)
                    assert abs(wave.sum()*2/period-diff[0]) < 1e-8
                    assert (np.abs(wave).max() < 1e-8) == (not np.any(diff))
                    parent = int(hist[0]+hist[period//2])
                    trace = int(diff[0])
                    assert parent+trace == 2*hist[0]
                    totals["parent"] += parent
                    totals["trace"] += trace
                    totals["child"] += int(hist[0])
                    stats["waves"] += len(wave)
                    stats["orbits"] += 1
                    stats["active with zero trace"] += int(np.any(diff) and not trace)
                assert found == exact
                assert totals["parent"]+totals["trace"] == 2*totals["child"]
                wrong = (totals["parent"]//2-totals["child"]) % 2
                stats["omission errors"] += wrong
                stats["lost carries"] += totals["parent"] % 2
                stats["wrong at level "+str(q)] += (totals["child"]-len(exact)) % 2
                stats["panels"] += 1
    print("scalar", dict(stats))


def pair_checks():
    for size in (2, 4, 8):
        step = 4*size**2
        # Compare consecutive targets within each low residue.
        previous = {}
        stats = Counter()
        for target in range(8192):
            rows = geometry(target, size)
            key = target % step
            if key in previous and previous[key] == rows:
                stats["equal"] += 1
                counts = []
                for item in (target-step, target):
                    parent = child = 0
                    for s in range(-size//2, size//2):
                        for value, _ in residues(item, size, s, cells(rows), 8*size):
                            parent += value % (4*size) == 0
                            child += value == 0
                    counts.append((parent, child, len(list(sites(item)))))
                a, b = counts
                assert a[0] == b[0] == a[1]+b[1]
                for i, test in ((1, "next"), (2, "exact")):
                    if (a[i]-b[i]) % 2:
                        stats[test] += 1
                        if stats[test] == 1:
                            print("pair", size, test, target-step, target, counts)
            previous[key] = rows
        print("equal geometry", size, dict(stats))


def collision(size, radius, rows, stride, s, r, numerator):
    """Check differences only, with no absolute coordinate or anchor scan."""
    modulus = 2*size
    offset = shift_value(numerator, modulus)
    unit = pow(12*r-1, -1, modulus)
    slope = -(16*s+3)*unit
    for gap in range(rows):
        for dy in range(-2*radius, 2*radius+1):
            base = slope*dy+stride*gap*unit
            for relative in (0, offset, -offset):
                if not (gap or dy or relative):
                    continue
                if abs(centered(base-relative, modulus)) <= 2*radius:
                    return True
    return False


def box_checks():
    stats = Counter()
    for size, radius, stride, target in product((64, 256, 1024), (2, 4), (1, 3, 19), (0, 13)):
        rows = 3
        grid = np.arange(-radius, radius+1)
        for s in range(-size//2, size//2):
            r, other, numerator = branch_data(target, size, s)
            v = np.array([r, other])[:, None]+grid*size
            t = s+grid*size
            values = first(v, np.arange(2)[:, None])[:, :, None]+second(t)-target
            assert np.all(values % size == 0)
            anchors = values.ravel()[:, None]//size-stride*np.arange(rows)
            keys = anchors % (2*size)
            bad = len(np.unique(keys)) != keys.size
            assert bad == collision(size, radius, rows, stride, s, r, numerator)
            stats["addresses"] += 1
            stats["good"] += not bad
            stats["anchors"] += keys.size
    print("box", dict(stats))


def check_site(target, size, radius, q, side, site, stats):
    v, t, e = site
    s = centered(t, size)
    x = (v+size//2)//size
    y = (t+size//2)//size
    r, _, numerator = branch_data(target, size, s)
    bad = collision(size, radius, 1, 1, s, r, numerator)
    period = 4*size*2**q
    bins = cells(geometry(target, size))
    inside = (e, x, y) in bins
    assert max(abs(x), abs(y)) <= radius
    trace = 0
    for value, _ in residues(target, size, s, bins, period):
        trace += (value == 0)-(value == period//2)
    if inside and not bad:
        assert trace == (-1)**side
    stats["sites"] += 1
    stats["isolated"] += not bad
    stats["inside"] += inside
    stats["certified"] += inside and not bad
    stats["expected sign"] += trace == (-1)**side
    return inside, bad


def neighbor_checks():
    stats = Counter()
    for size, radius, q, side in product((256, 1024, 4096), (4, 8), (0, 1), (0, 1)):
        period = 4*size*2**q
        target = 49*radius**2*size**2//16+13
        neighbor = target+(2+side)*size*period//2
        prime = bool(fmpz(96*neighbor+31).is_prime())
        stats["prime labels"] += prime
        points = list(sites(neighbor))
        if prime:
            assert len(points) == 1
        for point in points:
            check_site(target, size, radius, q, side, point, stats)
    print("neighbors", dict(stats))


def planted_checks():
    rng = Random(175)
    stats = Counter()
    size = 2**30
    for radius, e, q, side in product((64, 256, 1024), (0, 1), range(4), (0, 1)):
        period = 4*size*2**q
        v = (7*radius//12)*size+rng.randrange(-size//4, size//4)
        t = (radius//3)*size+rng.randrange(-size//4, size//4)
        for mode in ("interior", "edge", "corner"):
            if mode == "edge":
                v = (v+size//2)//size*size-size//2
            if mode == "corner":
                t = (t+size//2)//size*size-size//2
            target = first(v, e)+second(t)-(2+side)*size*period//2
            inside, bad = check_site(target, size, radius, q, side, (v, t, e), stats)
            if mode == "corner":
                assert not inside
            stats[mode] += inside and not bad
    print("planted", dict(stats))


def decode(target, size, s, radius, rows, stride):
    """Round once in one lattice for both branches and the whole row range."""
    r, _, numerator = branch_data(target, size, s)
    modulus = 2*size
    unit = pow(12*r-1, -1, modulus)
    scale = radius//rows
    basis = [(modulus, 0, 0), (-3*(16*s+3)*unit % modulus, 1, 0),
             (3*stride*unit % modulus, 0, scale)]
    basis, swaps = reduce_basis(basis, Counter())
    certified = metric(basis[0], basis[0]) > (128*radius)**2
    initial = 3*high_root(s, target, 0, size, modulus) % modulus
    point, _, _ = centered_lattice((initial, 0, 0), basis)
    u, y, height = point
    row, rem = divmod(height, scale)
    assert not rem
    hits = set()
    if abs(y) <= radius and 0 <= row < rows:
        for e, coord in enumerate((u, -u-numerator)):
            x, rem = divmod(coord, 3)
            if not rem and abs(x) <= radius:
                hits.add((e, x, y, row))
    return certified, hits, swaps


def scan(target, size, s, radius, rows, stride):
    hits = set()
    modulus = 2*size
    for e, row in product((0, 1), range(rows)):
        value = target+row*stride*size
        intercept = high_root(s, value, e, size, modulus)
        slope = high_root(s+size, value, e, size, modulus)-intercept
        for y in range(-radius, radius+1):
            x = centered(intercept+slope*y, modulus)
            if abs(x) <= radius:
                hits.add((e, x, y, row))
    return hits


def lattice_checks():
    rng = Random(175)
    for h in (18, 26, 34):
        size = 2**h
        stats = Counter()
        for radius, rows, factor in product((16, 64), (4, 16), (1, 2, 4)):
            for trial in range(12):
                s = rng.randrange(-size//2, size//2)
                stride = factor*(2*rng.randrange(size)+1)
                if trial % 3:
                    e, row = rng.randrange(2), rng.randrange(rows)
                    x = rng.randint(-radius, radius)
                    y = rng.randint(-radius, radius)
                    v = size*x+rng.randrange(-size//2, size//2)
                    target = first(v, e)+second(size*y+s)-row*stride*size
                else:
                    target = rng.randrange(2*size**2)
                strong, got, swaps = decode(target, size, s, radius, rows, stride)
                expected = scan(target, size, s, radius, rows, stride)
                if trial % 3:
                    assert (e, x, y, row) in expected
                assert got <= expected and len(got) <= 1
                if strong:
                    assert got == expected
                stats["bases"] += 1
                stats["swaps"] += swaps
                stats["scanned"] += 2*rows*(2*radius+1)
                stats["certified hits"] += strong and bool(got)
                stats["certified empty"] += strong and not got
                stats["weak"] += not strong
                stats["lost by discard"] += (not strong)*len(expected)
                stats["lost by rounding"] += len(expected-got)
        print("lattice", h, dict(stats))


def physical():
    lo, _ = log_bounds(Fr(2))
    for b in (110_730_997, 166_096_015):
        k = 166_096_420
        start = 2*k-63-b
        for h in (b, 110_730_990):
            rho = k-h-21
            spare = b-h
            assert start == h+2*rho-21-spare and start-36 >= h
            assert h-2*rho >= 172 and rho-spare >= 384
            assert 2*k-59 >= 2*h+130
            assert 26+30+4+21+2*rho-h <= -91
            print("split", b, h, "rho", rho, "count exponent", rho-312,
                  "lattice loss exponent", 81+2*rho-h)
        assert 2**17*75*44+2**15 < 2**30
        assert 2*Fr(9, 4)*(Fr(9, 4)**2+Fr(9, 4)) < 64
        assert 2*75+3 < 159
        assert k-b-21-290 >= 94
        level = start//2-110
        reciprocal = Fr(1, 2**94)
        within = 18*Fr("1.12")*(1+Fr(1, 2**190))/(level*lo)**2
        across = HIGH**2*(1+Fr("106.325")*reciprocal)+Fr(1, 2**200)
        ratio = (HIGH*reciprocal+within+1023*across)/(1024*LOW**2)
        excess = ratio-1
        fail = excess/(excess+Fr(15, 16)**2)
        loss = 64*(Fr(1, 2**48)+Fr(1, 2**91))/LOW
        both = 1-2*fail-loss
        assert 1024*LOW/32 > Fr(1, 2**22)
        assert both > Fr(".925")
        print("physical", b, "moment ratio", float(ratio), "both signs", float(both))


if __name__ == "__main__":
    scalar_checks()
    pair_checks()
    box_checks()
    neighbor_checks()
    planted_checks()
    lattice_checks()
    physical()
