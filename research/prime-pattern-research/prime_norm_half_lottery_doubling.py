"""Coupled carries, masked Newton degrees and aggregate root sums on screened starts."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from math import comb, factorial, isqrt
from random import Random

import numpy as np
from flint import fmpz

from prime_norm_half_lottery_carries import two_part
from prime_norm_half_lottery_euler import LOW, HIGH, log_bounds
from prime_norm_half_lottery_hasse import pascal
from prime_norm_half_lottery_lifts import simple
from prime_norm_half_lottery_orbits import first, second, inverse, sites
from prime_norm_half_lottery_pool import binary_rank, order, rotate


def reverse(v, target, e, modulus):
    value = target-first(v, e)
    return simple(8, 3, -value, value % 2, modulus)


def check_pair(first_carry, other_carry, slope, size):
    even, odd = first_carry//2, other_carry//2
    doubled = even*even+odd*odd
    shifted = ((first_carry-1)//2)**2+((other_carry-1)//2)**2
    bit = first_carry % 2
    formula = (first_carry**2+(slope-1)*first_carry
               +(slope-1)**2//2+slope*bit)
    assert (2*doubled-formula) % (4*size) == 0
    assert (shifted-doubled-1+first_carry+slope*bit) % (2*size) == 0
    assert (shifted+doubled-first_carry**2-(slope-2)*first_carry
            -(slope-1)**2//2-1) % (2*size) == 0
    return doubled, shifted, slope*bit


def bin_tests():
    stats = Counter()
    for h in range(3, 10):
        size = 1 << h
        modulus = 4*size**2
        for target, (x, y), e in product((1, 13, 33, 516, (size//2-1)//3),
                                          ((2, 3), (-3, 5)), (0, 1)):
            left = size*x-size//2
            bottom = size*y-size//2
            for d in (0, h//2, h-1):
                step = 1 << d
                start = bottom+180 % step
                total = shifted = lost = 0
                for t in range(start, bottom+size, step):
                    root = inverse(t, target, e, modulus)
                    v = left+(root-left) % size
                    p, q = 12*v+6*e-1, 16*t+3
                    slope = -q*pow(p, -1, 4*size) % (4*size)
                    inv = pow(slope, -1, 4*size)
                    a = (root-v)//size
                    b = (inverse(t+size, target, e, modulus)-v)//size
                    c = (reverse(v, target, e, modulus)-t)//size
                    f = (reverse(v+size, target, e, modulus)-t)//size
                    assert (a+slope*c) % (2*size) == 0
                    assert (b-a-slope) % (2*size) == 0
                    assert (f-c-inv) % (2*size) == 0
                    u, shifted_u, missing = check_pair(a, b, slope, size)
                    z, _, _ = check_pair(c, f, inv, size)
                    assert (u-slope*slope*z) % (2*size) == 0
                    total += u
                    shifted += shifted_u
                    lost += missing
                    stats["pairs"] += 1
                lifts = [inverse(t, target, e, modulus)
                         for t in range(start, bottom+2*size, step)]
                for shift, expected in ((0, total), (size, shifted)):
                    actual = sum(((v-left-shift)//(2*size))**2 for v in lifts)
                    assert actual == expected
                    stats["doubled"] += 1
                stats["odd omission"] += lost % (4*size) != 0
                if d == 0:
                    cut = next(v for v in lifts if (v-left) % (2*size) == 0)
                    delta = 1-2*((cut-left)//(2*size))
                    assert sum(((v-left-1)//(2*size))**2 for v in lifts) == total+delta
                    extra = inverse(bottom+2*size, target, e, modulus)
                    changed = sum(((v-left)//(2*size))**2 for v in lifts[1:]+[extra])
                    assert changed-total == (((extra-left)//(2*size))**2
                                             -((lifts[0]-left)//(2*size))**2)
                    stats["integer shifts"] += 2
    print("doubling", dict(stats))


def low_roots(size, e, targets):
    """Tabulate by direct polynomial evaluation. No inverse series."""
    grid = np.arange(-4*size, 4*size, dtype=np.int64)
    roots = np.empty(8*size, dtype=np.int64)
    roots[first(grid, e) % (8*size)] = grid
    t = np.arange(-size//2, size//2, dtype=np.int64)
    v = roots[(targets[:, None]-second(t)) % (8*size)]
    return t, v % (8*size)


def binomial_parity(values, j):
    return np.count_nonzero((values & j) == j, axis=1) % 2


def third_tests():
    stats = Counter()
    for h in range(3, 11):
        size = 1 << h
        targets = np.arange(1, size, 4, dtype=np.int64)
        data = []
        for e in (0, 1):
            t, root = low_roots(size, e, targets)
            low = (root+size//2) % size-size//2
            high = (root-low)//size
            data.append((low, high))
        a, b = {}, {}
        for j in range(1, 6):
            a[j] = binomial_parity(data[0][1]+1, j)
            b[j] = binomial_parity(np.where(data[0][0] % 2 == 0, data[0][1]+1, 0), j)
            b[j] ^= binomial_parity(np.where(data[1][0] % 2, data[1][1]+1, 0), j)
        assert np.all(a[1] == 1) and np.all(b[1] == 1)
        coefficients = (a[5] ^ b[3], a[4] ^ b[2], a[3] ^ 1, a[2])
        codes = sum(value << j for j, value in enumerate(coefficients))
        control = np.zeros((len(targets), 8), dtype=np.int64)
        for u in range(8):
            for j, value in enumerate((*coefficients, 1)):
                if -u & j == j:
                    control[:, u] ^= value
        assert np.all(control[:, :4] ^ control[:, 4:])
        for x, y in ((2, 3), (-3, 5), (0, 0), (4, -2)):
            observed = np.zeros_like(control)
            for e, i in product((0, 1), repeat=2):
                values = first(data[e][0]+size*(x+i), e)+second(t+size*(y+i))
                shifts = (values-targets[:, None])//size % 8
                for r in range(8):
                    observed[:, r] ^= np.count_nonzero(shifts == r, axis=1) % 2
            assert np.array_equal(observed, np.roll(control, 3*y-x, axis=1))
            stats["parities"] += observed.size
            if h == 3 and (x, y) == (2, 3):
                assert tuple(observed[0, [0, 4]]) == (1, 0)
        known = None
        if h % 2:
            index = ((size//2-1)//3)//4
            known = "".join(map(str, control[index, :4]))
        print("third", h, "codes", len(set(codes)), "physical form", known)
        if h == 9:
            assert len(set(codes)) == 16
            masks = control[:, :4] @ np.array([8, 4, 2, 1])
            print("third witnesses", [int(targets[np.argmax(masks == j)]) for j in range(16)])
    print("third totals", dict(stats))


def numeric_degree(values, bits):
    """Last nonzero forward difference, using the proved tail bound plus padding."""
    degree = 0
    for i in range(len(values)):
        if values[0] % (1 << bits):
            degree = i
        values = np.diff(values) % (1 << bits)
    return degree


def newton_tests():
    stats = Counter()
    rng = Random(180)
    for c in range(1, 7):
        width = 1 << c
        for bits in range(1, 10):
            direct = (bits+2-bits % 2)*width//2
            increment = bits*width//2 if bits > 1 else 0
            z = np.arange((bits+6)*width, dtype=np.int64)//width
            assert numeric_degree(z*z, bits) == direct
            assert numeric_degree(1+2*z, bits) == increment
            stats["squares"] += 2
        for period, mode in product((8, 16, 32, 64), ("cell", "parent", "first", "second")):
            n = period if mode in ("cell", "parent") else 2*period
            taps = 1 if mode == "cell" else period//8
            offset = period if mode == "second" else 0
            degree = n-4*taps+1
            length = width*n
            profile = 0
            for low in range(width):
                d0 = 4*rng.randrange(n//4)+2
                d1 = 4*rng.randrange(n//4)
                shift = rng.randrange(n)
                for value in range(n):
                    word = (value, value+d0, shift-value, shift-value+d1)
                    bit = sum((z-offset) % n < 4*taps and z % 4 == 0 for z in word) % 2
                    profile |= bit << (width*value+low)
            # A word of multiplicity v has binary Newton degree length-1-v.
            assert length-1-order(profile, length) == degree*width
            difference = profile ^ rotate(profile, length, width)
            assert length-1-order(difference, length) == (degree-1)*width
            stats["pooled"] += 1
    print("endpoint degrees", dict(stats))


def address_data(size, target):
    result = []
    for e in (0, 1):
        t, roots = low_roots(size, e, np.array([target]))
        for height, root in zip(map(int, t), map(int, roots[0])):
            low = (root+size//2) % size-size//2
            p = 12*low+6*e-1
            base = inverse(height, target, e, 2*size*size)
            inv = pow(p, -1, 2*size)
            result.append((e, height, low, (base-low)//size, 1+inv, -16*height*inv))
    return result


def row(data, period, b, y, mode="all"):
    mask = sum(1 << ((-4*k) % period) for k in range(period//8))
    result = 0
    for e, height, _, base, slope, vertical in data:
        if mode == "second" and not e:
            continue
        if mode == "odd" and height % 2 == 0:
            continue
        origin = base+slope*b+vertical*y
        diagonal = 2-3*slope+vertical
        result ^= rotate(mask, period, origin) ^ rotate(mask, period, origin+diagonal)
    return result


def reverse_word(word, period):
    return int(f"{word:0{period}b}"[::-1], 2)


def row_norm(word, period):
    """Remove the fixed power of 1+z and multiply by the reciprocal image."""
    amount = period//2-1
    unit = pascal(word, period) >> amount
    assert unit & 1
    original = pascal(unit, period)
    reciprocal = rotate(reverse_word(original, period), period, 1)
    result = 0
    while original:
        index = two_part(original).bit_length()-1
        result ^= rotate(reciprocal, period, index)
        original &= original-1
    return pascal(result, period) % (1 << (period-amount))


def coordinate_tests():
    stats = Counter()
    for h, target in product(range(3, 10), (1, 5, 13, 77)):
        size = 1 << h
        data = address_data(size, target)
        for s in range(3, h+2):
            period = 1 << s
            ones = (1 << period)-1
            for a, y in ((0, 0), (-2, 1), (11, 5), (5, -13)):
                b = a-3*y
                current = row(data, period, b, y)
                assert current ^ rotate(current, period, period//2) == ones
                assert row(data, period, b+period//4, y) == current
                assert row(data, period, b, y+max(1, period//32)) == current
                stats["periods"] += 3
                if s >= 4:
                    changed = current ^ row(data, period, b+period//8, y)
                    short = row(data, period//2, b, y, "second")
                    assert changed == ones ^ short ^ (short << (period//2))
                    stats["b shifts"] += 1
                if s >= 6:
                    changed = current ^ row(data, period, b, y+period//64)
                    short = row(data, period//2, b, y, "odd")
                    assert changed == short ^ (short << (period//2))
                    stats["y shifts"] += 1
            k = max(0, (s-4)//2)
            seen = {}
            for e, height, low, base, slope, vertical in data:
                key = e, low % (1 << k)
                if key not in seen:
                    p = 12*low+6*e-1
                    alpha = -4*p*p*pow(3*(16*height+3), -1, period)-16*height
                    seen[key] = alpha, vertical-alpha*slope
                alpha, beta = seen[key]
                assert (vertical-alpha*slope-beta) % period == 0
                stats["line fits"] += 1
            if period <= 256 and target == 5:
                aligned = [row(data, period, 7-3*y, y) for y in range(period//4)]
                ordinary = [rotate(aligned[y % len(aligned)], period, 3*y-7)
                            for y in range(period//2+1)]
                assert binary_rank(ordinary) == period//2+1
                assert binary_rank(aligned) >= period//4-1
                stats["rank panels"] += 1
                stats["deficient by one"] += binary_rank(aligned) < period//4
                norms = [row_norm(word, period) for word in aligned]
                assert binary_rank(norms) >= period//8-2
                for j, word in enumerate(aligned):
                    transformed = rotate(ones ^ reverse_word(word, period), period, 13*j+37*j*j+5)
                    assert row_norm(transformed, period) == norms[j]
                    stats["invariant"] += 1
                if period >= 16:
                    orbits = {min(rotate(word, period, j) for j in range(period))
                              for word in aligned}
                    stats["row orbits"] += len(orbits)
                    stats["orbit collisions"] += len(aligned)-len(orbits)
                    if len(aligned) != len(orbits):
                        print("orbit collision", h, s, len(orbits), len(aligned))
    print("coordinates", dict(stats))


def model_rank_tests():
    stats = Counter()
    for n in (8, 16, 32, 64, 128):
        for width, stride in product((n//2, n//4), (4, 8, 16)):
            if stride > n:
                continue
            count = n//stride

            def columns():
                for j in range(count):
                    for i in range(width):
                        yield sum(1 << (b*width+(i+j*stride*b) % width)
                                  for b in range(count))

            pivot = expected = 0
            for j in range(count):
                pivot += stride*two_part(j)
                expected += max(0, width-pivot)
            assert binary_rank(columns()) == expected
            stats["panels"] += 1
            stats["columns"] += width*count
    print("model ranks", dict(stats))


def valuation(x):
    return two_part(x).bit_length()-1 if x else 10**6


def multiply_series(a, b, modulus):
    length = len(a)
    return [sum(a[i]*b[j-i] for i in range(j+1)) % modulus
            for j in range(length)]


def gauss(poly, weight):
    # Twice the valuation at radii 1 and sqrt(2), then the last minimizing index.
    scores = [(2*valuation(value)-weight*j, -j) for j, value in enumerate(poly) if value]
    score, negative_index = min(scores)
    return score, -negative_index


def series_tests():
    stats = Counter()
    rng = Random(180)
    modulus = 1 << 96
    length = 96
    for d in (0, 3, 7):
        m = 1 << d
        base_v, base_t = rng.randrange(-8, 9), rng.randrange(-8, 9)
        p, q = 12*base_v-1, 16*base_t+3
        inverse_p = pow(p, -1, modulus)
        root = [0, -q*inverse_p % modulus]
        normalized = [0, 0]
        for j in range(2, length):
            squared = sum(root[k]*root[j-k] for k in range(1, j))
            normalized.append((-3*squared-4*(j == 2)) % modulus)
            root.append(2*m*normalized[-1]*inverse_p % modulus)
        for steep in (False, True):
            # Z=(pY+qn)/(2m) starts at order two, with a large cancellation in Y.
            base = normalized if steep else root
            power = [1]+[0]*(length-1)
            poly = [0]*length
            for degree in range(1, 13):
                power = multiply_series(power, base, modulus)
                coeff = rng.randrange(1, 100, 2)
                poly = power if steep else [(x+coeff*y) % modulus for x, y in zip(poly, power)]
                derivative = [(j*poly[j]) % modulus for j in range(1, length)]
                for weight in (0, 1):
                    score, index = gauss(derivative, weight)
                    assert index <= 2*degree
                    assert score < min(192-weight*length, 2*(length-2*degree)-weight*length)
                    stats["derivatives"] += 1
                width = 1 << rng.choice((0, 1, 2, 3))
                powers = [sum(n**j for n in range(width)) for j in range(length)]
                block = [width**j*sum(comb(k, j)*poly[k]*powers[k-j] for k in range(j, length))
                         % modulus for j in range(length)]
                block[0] = 0
                score, index = gauss(block, 0)
                assert index <= 4*degree+16
                assert score//2 < length-2*degree
                # Force an integral word with at least one odd output by removing
                # the largest common dyadic divisor on 128 consecutive blocks.
                values = []
                for n in range(128):
                    value = 0
                    for coefficient in reversed(block):
                        value = (value*n+coefficient) % modulus
                    values.append(value)
                loss = min(map(valuation, values))
                assert loss < length-2*degree
                parity = sum(((value >> loss) & 1) << j for j, value in enumerate(values))
                actual = 127-order(parity, 128)
                assert actual <= index
                assert valuation(sum(values)) >= loss+7-((index+1).bit_length()-1)
                stats["blocks"] += 1
                stats["max loss"] = max(stats["max loss"], loss)
                stats["max binary degree"] = max(stats["max binary degree"], actual)
                if width > 1:
                    for n in (0, 1, 5):
                        for suffix in range(width):
                            z = suffix+width*n
                            v = inverse(base_t+m*z, first(base_v, 0)+second(base_t), 0, m << 40)
                            actual_y = (v-base_v)//m % (1 << 40)
                            projected = sum(a*z**j for j, a in enumerate(root)) % (1 << 40)
                            assert actual_y == projected
                            stats["root values"] += 1
    print("analytic", dict(stats))


def witness_tests():
    stats = Counter()
    for size, e, sign in product((4, 8, 16), (0, 1), (0, 1)):
        scale = size*8192
        spacing = 512*scale*size
        t = (1-2*e)*(7*scale//16+sign)
        for gap in range(4096):
            v = (1-2*sign)*(scale//2+gap)
            nearby = first(v, e)+second(t)
            if fmpz(96*nearby+31).is_prime():
                break
        else:
            raise AssertionError("No planted prime")
        assert list(sites(nearby)) == [(v, t, e)]
        target = nearby+(2+sign)*spacing
        x = abs((v+size//2)//size)
        y = abs((t+size//2)//size)
        for degree, expected in ((spacing, 1), (2*spacing, 1-sign), (4*spacing, 0)):
            word = 0
            for j in range(8):
                hits = 0
                for sx, sy, branch, i in product((1, -1), (1, -1), (0, 1), (0, 1)):
                    for left, bottom in product(range(-size//2, size//2), repeat=2):
                        height = sy*(y+j+i)*size+bottom
                        value = first(sx*(x+i)*size+left, branch)+second(height)
                        assert value < target and abs(value-nearby) < spacing
                        hits += (value-target) % degree == 0
                        stats["substitutions"] += 1
                word |= (hits % 2) << j
            assert word == expected
            if word:
                assert 7-order(word, 8) == 7
                stats["degree seven"] += 1
        stats["primes"] += 1
    print("witnesses", dict(stats))


def sum_bound(terms, degree):
    maximum = terms*degree+2*terms**2
    cleared = terms*degree+4*terms**2
    loss = terms+cleared.bit_length()
    derivative = terms*(maximum+1+2*terms*loss)
    return 2*derivative+16


def physical_tests():
    length = 166_096_399
    log_lo, _ = log_bounds(Fr(2))
    for h in (110_730_997, 166_096_015):
        rho = length-h
        s = rho-4
        window = rho-124
        assert window >= 260 and s % 2 == 0
        assert 2*length-64-h <= 2*length-21-h-36
        assert 2*length-63 <= 2*length-17
        assert 4*(2**(3+1)+1)*3*2**21 < 2**30
        assert 19+8+64-124 == -33
        assert 30-124+26 == -68
        assert 1024*LOW*2**52/32 > 2**30
        level = (2*length-21-h)//2-110
        within = 18*Fr("1.12")*(1+Fr(1, 2**190))/(level*log_lo)**2
        cross = HIGH**2*(1+Fr("106.325")/2**52)+Fr(1, 2**200)
        excess = (HIGH/2**52+within+1023*cross)/(1024*LOW**2)-1
        floor = (1-2*excess/(excess+Fr(15, 16)**2)
                 -64*Fr(1, 2**94)/LOW-Fr(1, 2**33)-Fr(1, 2**70))
        assert floor > Fr(".92543")
        cap = sum_bound(2048, 2**64)
        assert cap < 2**88
        assert window-88 >= 172
        print("physical", h, "row rank exponent", s//2-1, "window", window,
              "probability", float(floor), "degree cap bits", cap.bit_length(),
              "guard bits", window-((cap+1).bit_length()-1))


def mixed_rows(target, origin, step, count, width, bits):
    """Evaluate on the vertical interval, keeping extra bits before each division."""
    scale = 8*two_part(step)
    modulus = 1 << bits
    precision = modulus * width
    base = pow(1+24*(target-second(origin)), -1, precision*scale)
    for n in range(count):
        t = origin+step*n
        q = 1+24*(target-second(t))
        reciprocal = pow(q, -1, precision*scale)
        u, remainder = divmod(reciprocal-base, scale)
        assert remainder == 0
        root = (12*inverse(t, target, 0, modulus)-1) % modulus
        assert (root**2-q) % modulus == 0 and root % 4 == 3
        yield ([comb(n, i) % modulus for i in range(width)],
               [comb(u % precision, j) % modulus for j in range(width)],
               root, reciprocal % modulus)


def mixed_tests():
    stats = Counter()
    for w in range(1, 9):
        count = 1 << w
        width = min(16, count)
        modulus = 2*count
        for origin, step in product((-5, 12), (1, -1, 6, -6, 32, -32)):
            rows = list(mixed_rows(1, origin, step, count, width, w+1))
            left = np.array([row[0] for row in rows], dtype=np.int64)
            right = np.array([row[1] for row in rows], dtype=np.int64)
            for shift in (0, 1, 7):
                weights = np.array([root*pow(unit, shift, modulus) % modulus
                                    for _, _, root, unit in rows], dtype=np.int64)
                raw = left.T @ (right*weights[:, None] % modulus)
                for ell in range(width.bit_length()):
                    k = 1 << ell
                    scaled, remainder = np.divmod(raw[:k, :k], count//k)
                    assert not remainder.any()
                    pairing = left[:k, :k].T @ right[:k, :k]
                    assert np.array_equal(scaled % 2, pairing % 2)
                    packed = (scaled % 2) @ (1 << np.arange(k))
                    assert binary_rank(packed.tolist()) == k
                    stats["matrices"] += 1
                    stats["entries"] += k*k
    print("mixed", dict(stats))


def last_dual(rows, modulus):
    """Solve the transposed moment equations against the last basis vector."""
    width = len(rows)
    matrix = [list(row)+[int(j == width-1)] for j, row in enumerate(zip(*rows))]
    for i in range(width):
        pivot = next(j for j in range(i, width) if matrix[j][i] % 2)
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        scale = pow(matrix[i][i], -1, modulus)
        matrix[i] = [v*scale % modulus for v in matrix[i]]
        for j, row in enumerate(matrix):
            if j != i:
                matrix[j] = [(v-row[i]*x) % modulus for v, x in zip(row, matrix[i])]
    return [row[-1] for row in matrix]


def cancellation_tests():
    stats = Counter()
    degrees = set()
    for k, h, degree in product((2, 4, 8), (10, 16), (0, 2)):
        bits = (h+1)*(degree+k+3)+100
        modulus = 1 << bits
        stride = 35 << h
        rows = list(mixed_rows(1, 0, 1, k, k, bits))
        basis = [[sum(left[i]*right[j]*root*pow(unit, degree+1, modulus)
                      for left, right, root, unit in rows) % modulus
                  for j in range(k)] for i in range(k)]
        dual = last_dual(basis, modulus)
        weights = [sum(c*v for c, v in zip(dual, left)) % modulus
                   for left, _, _, _ in rows]
        terms = []
        coefficient = 1
        for j in range(degree+k+1):
            moment = sum(c*root*pow(unit, j, modulus)
                         for c, (_, _, root, unit) in zip(weights, rows)) % modulus
            if degree < j < degree+k:
                assert moment == 0
                stats["cancelled"] += 1
            if j == degree+k:
                assert two_part(moment) == two_part(factorial(k-1)) << (3*(k-1))
            terms.append(coefficient*moment % modulus)
            coefficient, remainder = divmod(coefficient*(1-2*j)*12*stride, j+1)
            assert remainder == 0

        values = []
        for a in range(64):
            actual = sum(c*(12*inverse(n, 1+stride*a, 0, modulus)-1)
                         for n, c in enumerate(weights))
            low = sum(terms[j]*a**j for j in range(degree+1))
            values.append((actual-low) % modulus)
        common = min(two_part(v) for v in values if v)
        word = sum((v//common % 2) << a for a, v in enumerate(values))
        observed = 63-order(word, 64)
        limit = degree+k+((degree+k+1).bit_length()-2)//(h+1)
        assert 0 <= observed <= limit < 63 and common < modulus//2
        degrees.add(observed)
        stats["direct sums"] += len(values)
        stats["words"] += 1
    print("cancellation", dict(stats), "degrees", sorted(degrees))


def first_inert_above(limit):
    for candidate in range(limit+1, 2*limit):
        if candidate % 3 == 2 and all(candidate % j for j in range(2, isqrt(candidate)+1)):
            return candidate
    raise AssertionError("No inert prime found in the test interval")


def screened_tests():
    inert = first_inert_above(2**22+1)
    assert 2*inert < 2**24
    for h, twins in ((110_730_997, "3.056e-14"), (166_096_015, "5.433e-14")):
        block_bits = 2*166_096_399-21-h-8_388_631-1
        separated = LOW-2*Fr(twins)-2*Fr("1.259e-9")
        assert separated > Fr("1.05e-8")
        assert 2**24 > 2*inert > 2**23
        print("screened", h, "inert", inert, "block bits", block_bits,
              "period bits", block_bits-24, "separation", float(separated))

    stats = Counter()
    small = first_inert_above(7)
    assert small == 11
    for depth, offset in product((1, 3, 5), range(1, 12)):
        if (96*offset+31) % 5 == 0 or (96*offset+31) % 7 == 0:
            continue
        for residue in range(4):
            starts = [offset+(35 << depth)*(residue+4*j) for j in range(32)]
            labels = [96*t+31 for t in starts]
            assert all(n % 5 and n % 7 for n in labels)
            hits = [t for t, n in zip(starts, labels) if n % small == 0]
            assert len(hits) >= 2
            forced = next(t for t in hits[:2] if (96*t+31) % (small*small))
            assert not list(sites(forced))
            primes = [t for t, n in zip(starts, labels) if fmpz(n).is_prime()]
            assert all(len(list(sites(t))) == 1 for t in primes)
            stats["fibers"] += 1
            stats["prime labels"] += len(primes)
            stats["conflicts"] += bool(primes)
    assert stats["conflicts"]
    print("small screened", dict(stats))


def chart(n, target, backward, modulus):
    if backward:
        q = 9+32*(target-first(n, 1))
        root = 16*reverse(n, target, 1, modulus)+3
        z = 4*pow(3*q, -1, modulus) % modulus
    else:
        q = 1+24*(target-second(n))
        root = 12*inverse(n, target, 0, modulus)-1
        z = pow(q, -1, modulus)
    assert (root*root-q) % modulus == 0
    return q, root % modulus, z


def moment_columns(classes, width, count, layers, offsets, h, length, modulus):
    """Columns from differentiating the half-power before taking raw moments."""
    for backward, residue, shift in product((False, True), range(classes), offsets):
        target = 13+(1009 << h)*shift
        data = [chart(residue+classes*n, target, backward, modulus) for n in range(count)]
        for i, ell in product(range(width), range(layers)):
            row = [comb(n, i)*p*pow(q, layers-1-ell, modulus) % modulus
                   for n, (q, p, _) in enumerate(data)]
            column = []
            for r in range(length):
                factor = 1
                for step in range(ell):
                    factor *= 2*(layers-1-r-step)+1
                column.append(sum(row)*factor % modulus)
                row = [v*z % modulus for v, (_, _, z) in zip(row, data)]
            yield column


def fit_prefix(columns, bound, modulus, stats):
    """Integral column operations modulo a power of two. Never invert even pivots."""
    size = len(columns)
    for i in range(size):
        pivot = min(range(len(columns)), key=lambda j: valuation(columns[j][i]))
        selected = columns.pop(pivot)
        divisor = two_part(selected[i])
        assert divisor and divisor < modulus//2
        scale = pow(selected[i]//divisor, -1, modulus)
        for row in columns:
            multiple, remainder = divmod(row[i], divisor)
            assert not remainder
            multiple = multiple*scale % modulus
            for j in range(i, len(row)):
                row[j] = (row[j]-multiple*selected[j]) % modulus
            assert row[i] == 0
        assert not any(selected[:i])
        minimum = min(two_part(v) for v in selected[:2*bound] if v)
        assert all(v % minimum == 0 for v in selected)
        parity = sum((v//minimum % 2) << j for j, v in enumerate(selected))
        # u^bound (u+1)^bound evaluated at the forward shift.
        residual = 0
        for j in range(bound+1):
            if j & bound == j:
                residual ^= parity >> (bound+j)
        assert residual % (1 << (len(selected)-2*bound)) == 0
        stats["pivots"] += 1
        stats["recurrences"] += len(selected)-2*bound
    stats["last zero prefix"] = max(stats["last zero prefix"], size-1)
    stats["last pivot bits"] = max(stats["last pivot bits"], valuation(divisor))


def joint_tests():
    stats = Counter()
    for classes, width, layers, factor in product((1, 2), (1, 2, 4), (1, 2, 3), (1, 4)):
        cases = [((0,), 14, 1)]
        if width <= 2 and layers <= 2:
            cases.extend([((0, 3), 14, 1), ((0, 3), (classes*width).bit_length()-1, 3)])
        for offsets, h, allowance in cases:
            dimension = classes*width*layers*len(offsets)
            bound = allowance*dimension
            modulus = 1 << (96+16*dimension)
            columns = list(moment_columns(classes, width, factor*width, layers,
                                          offsets, h, 6*bound, modulus))
            assert len(columns) == 2*dimension
            fit_prefix(columns, bound, modulus, stats)
            stats["panels"] += 1
    print("joint", dict(stats))


def polynomial_tests():
    stats = Counter()
    degrees = set()
    for m, h, p in product((1, 2, 3), (8, 14), (1, 3, 5)):
        modulus = 1 << 256
        stride = 35 << h
        length = 128 if m == 3 else 64
        values = [0]*length
        coefficients = [0]*(p+1)
        for backward, n, offset in product((False, True), range(4), (0, 3)):
            target = 13+stride*offset
            q, root, _ = chart(n, target, backward, modulus)
            ratio = (32 if backward else 24)*stride
            weights = [(1+n+2*offset+int(backward))**(i+1) for i in range(m+1)]
            term = 1
            for j in range(p+1):
                for i, c in enumerate(weights[:p+1-j]):
                    coefficients[i+j] += c*root*term*pow(q, -j, modulus)
                term, rem = divmod(term*(1-2*j)*(ratio//2), j+1)
                assert not rem
            for a in range(length):
                _, actual, _ = chart(n, target+stride*a, backward, modulus)
                values[a] += actual*sum(c*a**i for i, c in enumerate(weights))
        residual = [(v-sum(c*a**j for j, c in enumerate(coefficients))) % modulus
                    for a, v in enumerate(values)]
        # A start monomial of degree m can supply m powers without a root lift.
        root_order = max(0, p+1-m)
        assert all(v % (1 << ((h+1)*root_order)) == 0 for v in residual)
        for j in range(p+1):
            # Also remove the degree-p interpolant on the first p+1 points.
            residual = [(v-residual[j]*comb(a, j)) % modulus
                        for a, v in enumerate(residual)]
        assert not any(residual[:p+1])
        divisor = min(two_part(v) for v in residual if v)
        assert divisor < modulus//2
        word = sum((v//divisor % 2) << a for a, v in enumerate(residual))
        observed = length-1-order(word, length)
        assert p+1 <= observed <= p+16*(m+1) < length-1
        degrees.add(observed)
        stats["sums"] += len(values)
        stats["words"] += 1
    print("polynomials", dict(stats), "degrees", sorted(degrees))


if __name__ == "__main__":
    bin_tests()
    third_tests()
    newton_tests()
    coordinate_tests()
    model_rank_tests()
    series_tests()
    witness_tests()
    physical_tests()
    mixed_tests()
    cancellation_tests()
    screened_tests()
    joint_tests()
    polynomial_tests()
