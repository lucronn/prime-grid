"""Separate Lambert endpoints, two-wave smoothing, and rank-cost checks."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, gcd, isqrt, prod

import numpy as np
from flint import ctx, fmpz, nmod_poly

from quadratic_line_radius_code import Decoder


def target(tags):
    k = 83_048_208
    wheel_bits = 755_450
    index_bits = k-wheel_bits-36
    height = 2*k+1
    n = 8192
    bins = 32*n
    active_xor = 0
    occupied = set()
    usable = 0
    for count in range(1, 3*n//4+1):
        active_xor ^= tags[count-1]
        if count < n//2:
            continue
        # Round sqrt(1-(count/n)^2) down to the bin grid.
        start = isqrt(32**2*(n*n-count*count))
        assert bins//2 <= start < bins and start not in occupied
        occupied.add(start)
        upper = Q((start+1)**2, bins*bins)
        lower = Q(start*start, bins*bins)
        assert upper < (1-Q(1, 2**100))*(1-Q(2*(2*count-1), 4*n-1)**2)
        assert lower > 1-Q(2*count+1, 2*n)**2
        usable += bool(active_xor)
    assert len(occupied) == 2049 and usable >= 1024
    print("Disjoint intervals, odd-mask intervals, last partial XOR",
          len(occupied), usable, hex(active_xor))

    split, harmonics, boundary, resonance = 75_000_000, 15_000_000, 14_000_000, 30_100_000
    step = 2+2*(wheel_bits-1)+(k-wheel_bits-14)-height
    assert step == -index_bits-51
    assert 3+2*harmonics+53-resonance < -99_000
    assert 4+2*split-height+29 < -boundary-2
    assert Q(2*height, 26)+356_000 < 13_133_000
    exceptions = 13+19+2+13_133_000-boundary
    assert exceptions < -866_000
    assert 34+boundary-harmonics < -999_900
    assert 2**20+(height+82_292_746)//20 < 2**24-1
    assert Q(height+82_292_746, 40*2**40) < Q(1, 2**17)
    assert Q(5**65, factorial(65)) < Q(1, 2**141)
    assert 24*65+19-height < -141
    op_squared = 25+max(harmonics+split-height, resonance-split)
    combined = (op_squared+1)//2+harmonics+1+64*24+7_000_000
    assert combined < -448_000
    assert 13+13_133_000+8-height < -152_963_390
    for count in (1024, usable):
        error = Q(count, bins)*(1-Q(1, 2**100))*(1-Q(1, 2**120))/2
        assert error > Q(19, 10_000)
        print("Bands and implied word error lower", count, float(error))
    print("Step exponent, boundary count exponent, squared norm exponent, correlation",
          step, exceptions, op_squared, combined)

    # Refined cover. Rebuild every tag by independent polynomial powering.
    x = nmod_poly([0, 1], 2)
    modulus = x**32+x**22+x**2+x+1
    alpha = x
    for _ in range(15):
        alpha = (alpha**2*x) % modulus
    powers = [alpha]
    for _ in range(27):
        powers.append(powers[-1]**2 % modulus)
    prefix = 0
    assert len(tags) == n
    for i, tag in enumerate(tags):
        power = (2*i+1)**2
        poly = nmod_poly([1], 2)
        for j, factor in enumerate(powers):
            if power >> j & 1:
                poly = poly*factor % modulus
        assert tag == sum(int(poly[j]) << j for j in range(32))
        prefix ^= tag
        assert prefix, i+1
    start_power, band_power = 100, 128
    assert 3*start_power+2*split-height+29 < -boundary-2
    refined_exceptions = 13+band_power+1+2+13_133_000-boundary
    assert refined_exceptions < -866_000
    assert 24*65+band_power+1-height < -141
    refined_norm = (2*start_power+band_power+5
                    + max(harmonics+split-height, resonance-split))
    refined_corr = (refined_norm+1)//2+harmonics+1+64*24+7_000_000
    assert refined_corr < -448_000
    active = 1-Q(19, 10**10)
    assert (1-Q(1, 2**100))*(1-Q(2, 4*n-1)**2) > active**2
    lost = Q(1, 2**start_power)+Q(n, 2**band_power)
    base_error = (1-Q(1, 2**100))*(1-Q(1, 2**120))/2
    assert (active-lost)*base_error > Q(499_999_999, 10**9)
    assert (1-lost/active)*base_error > Q(1, 2)-Q(1, 2**98)
    print("All nonzero prefixes, final XOR, refined exponents, lower bound",
          n, hex(prefix), refined_exceptions, refined_norm, refined_corr,
          float((active-lost)*base_error))


def endpoint_checks(tags):
    stats = Counter()
    for k, w in product(range(3, 7), (1, 3, 7, 11)):
        width = 2*4**k
        a = width-1
        step = width*w*w
        stop = isqrt((a*a-1)//step)
        if stop < 1 or gcd(a, w) != 1:
            continue
        labels = [a*a-step*t*t for t in range(1, stop+1, 2)]
        reference = observed = wrong = 0
        for j, value in enumerate(labels):
            assert isqrt(value)**2 != value and value % 8 == 1
            factors = [(int(p), int(e)) for p, e in fmpz(value).factor()]
            sigma = prod((p**(e+1)-1)//(p-1) for p, e in factors)
            if sigma % 4 == 2:
                reference ^= tags[j]
        for d in range(1, width, 2):
            if gcd(d, step) != 1:
                continue
            left = right = direct = 0
            for j, value in enumerate(labels):
                if value % d == 0:
                    wrong ^= tags[j]
                if d*d >= value:
                    continue
                if value//d % 2:
                    left ^= tags[j]
                if (value-1)//d % 2:
                    right ^= tags[j]
                if value % d == 0:
                    direct ^= tags[j]
            assert left ^ right == direct
            observed ^= direct
            stats["unit rows"] += 1
            stats["nonzero left"] += bool(left)
            stats["nonzero right"] += bool(right)
            stats["nonzero paired"] += bool(direct)
        assert observed == reference
        stats["uncut errors"] += reference != wrong
        stats["labels"] += len(labels)
        stats["batches"] += 1
    assert stats["uncut errors"] and stats["nonzero paired"]
    print("Weighted endpoint replay", dict(stats))


def fejer_checks():
    length, order = 64, 8
    indices = np.arange(length)
    frequencies = np.minimum(indices, length-indices)
    weights = np.maximum(0, 1-frequencies/order)
    kernel = abs(sum(np.exp(2j*np.pi*h*indices/length) for h in range(order)))**2/order
    assert abs(kernel.mean()-1) < 1e-12
    stats = Counter()
    for slopes in ((1,), (1, 3, 5), (1, 3), (3, 5, 7, 9, 11)):
        signs = np.ones((length, length), dtype=np.int64)
        for t in slopes:
            phase = 2*(indices[:, None]-t*t*indices[None, :])
            signs *= 1-2*((phase//length) % 2)
        spectrum = np.fft.fft2(signs)/length**2
        if len(slopes) % 2:
            assert np.array_equal(np.roll(signs, length//2, axis=0), -signs)
            assert np.max(abs(spectrum[::2])) < 1e-12
            stats["odd masks"] += 1
        else:
            assert np.max(abs(spectrum[0])) > 1e-4
            stats["zero-mode failures"] += 1
        smooth = spectrum*weights[:, None]*weights[None, :]
        assert np.sum(abs(smooth)) <= 2*order
        recovered = np.fft.ifft2(smooth)*length**2
        for r, c in product((0, 1, 9, 31), (2, 17, 44, 60)):
            direct = np.mean(signs*kernel[(r-indices) % length, None]
                             *kernel[None, (c-indices) % length])
            assert abs(direct-recovered[r, c]) < 1e-11
            stats["convolutions"] += 1
    print("Two-variable Fejer checks", dict(stats))


def frame_checks():
    width, low = 2**14, 64
    rows = np.arange(low//2)[:, None]
    cols = np.arange(128, 192)
    stats = Counter()
    for scale in (1/64, 1/4, 1, 1.5, 5):
        base = low*cols
        frequency = scale*(width/base)**2
        data = np.exp(2j*np.pi*rows*frequency)
        gap = scale*low/width
        assert np.min(-np.diff(frequency)) >= gap
        residues = np.floor(2*frequency).astype(int)
        for cell in np.unique(residues):
            part = data[:, residues == cell]
            assert np.linalg.norm(part, 2)**2 <= len(rows)+1/gap+1e-8
            stats["half bins"] += 1
        d = base+2*rows+1
        exact = scale*width**2/d
        approx = scale*width**2/base-frequency*(2*rows+1)
        assert np.max(abs(exact-approx)) <= 8*scale*low**2/width
        stats["Taylor cells"] += d.size
    aliased = np.exp(2j*np.pi*rows*np.array([0, 1]))
    assert np.linalg.norm(aliased, 2)**2 > len(rows)+1
    for count in range(10):
        for degree in range(8):
            partial = sum((-1)**j*comb(count, j) for j in range(degree+1))
            assert abs(partial-int(count == 0)) <= comb(count, degree+1)
            stats["sieve masks"] += 1
    print("Operator controls", dict(stats))


if __name__ == "__main__":
    ctx.threads = 1
    with ctx.workprec(128):
        tags = Decoder(8192).tags
        target(tags)
        endpoint_checks(tags)
        fejer_checks()
        frame_checks()
