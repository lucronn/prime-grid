"""Recover folded sine exponents, track signs and test the universal carry masks."""

from collections import Counter
from functools import cache
from math import factorial

import numpy as np
from flint import fmpz_mat

from pell import floor_sum
from prime_norm_half_lottery_hasse import pascal
from prime_norm_half_lottery_orbits import first, inverse, second
from prime_norm_half_lottery_pool import binary_rank, order, rotate
from prime_norm_half_lottery_prefixes import high_sum
from prime_norm_half_lottery_toggles import calibrate, packed


def prescribed(h):
    return ((1 << (h-1))-1)//3


def table(modulus):
    values = np.arange(modulus, dtype=np.int64)
    roots = np.empty_like(values)
    roots[first(values, 0) % modulus] = values
    return roots


def prefixes(h, target):
    step = 1 << (h//2)
    width = 2*step
    half = step**2
    rows = []
    for t in range(-half, -half+step):
        root = inverse(t, target, 0, 4*half)
        offset, low = divmod(root+half, step)
        slope = (width-(16*t+3)*pow(12*root-1, -1, 4*width)) % (4*width)
        back = -pow(slope, -1, 2*width) % (2*width)
        rows.append((offset % (2*width), low, slope, back))
    return rows


def pair_sum(rows, stats):
    step = len(rows)
    width = 2*step
    endpoints = set()
    distance = 0
    total = 0
    correction = 0
    for r in range(step//2):
        b, low, slope, back = rows[r]
        other, _, sibling_slope, sibling_back = rows[r+step//2]
        assert (sibling_slope-slope) % (2*width) == width
        assert (sibling_back-back) % (2*width) == width
        carry = int(low >= step//2)
        delta = ((slope-1)//2+step//2+width*(r % 2)+carry) % (2*width)
        assert delta == (other-b) % (2*width)
        assert (back*delta-((2*carry-1)*back-1)//2-step//2) % width == 0
        endpoints.add(delta % step)
        distance += min(delta % step, -delta % step)
        total += floor_sum(delta, width, back, back*(b+1))
        correction += other*(other+1)//2
        stats["pairs"] += 1
    assert {(v-1) % step//2 for v in endpoints} == set(range(step//2))
    assert abs(distance-step**2//8) <= step//2
    return (total+correction) % 2, distance, correction % 2


def histogram(rows, width):
    """All residues by floor differences, using no individual sine factors."""
    offset, _, slope, _ = np.array(rows, dtype=np.int64).T
    result = np.empty(width, dtype=np.uint8)
    for i in range(0, width, 64):
        group = np.arange(i, min(i+64, width))
        initial = slope[:, None]*group
        counts = (initial+offset[:, None])//width-initial//width
        result[group] = counts.sum(axis=0) % 2
    return result


def literal_counts(rows, modulus):
    actual = np.concatenate([(s*np.arange(1, b+1)) % modulus for b, _, _, s in rows])
    return np.bincount(actual, minlength=modulus)


def fold(bits, width):
    return np.bitwise_xor.reduce(bits.reshape(-1, width), axis=0)


@cache
def angles(width):
    return np.array([(pow(5, i, 2*width)-1)//2 for i in range(width//2)])


def classes(profile):
    grid = angles(len(profile))
    return profile[grid] ^ profile[-1-grid]


@cache
def conjugates(width):
    """Signs of every real embedding of each positive angle representative."""
    index = 2*angles(width)+1
    values = [packed((index*pow(5, j, 4*width)//(2*width)) % 2)
              for j in range(width)]
    return tuple(sum(((row >> i) & 1) << j for j, row in enumerate(values))
                 for i in range(width//2))


def signatures(bits, sign, stats):
    step = len(bits)
    width = 2*step
    exponents = packed(bits)
    folded = packed(fold(bits, step//2))
    assert exponents.bit_count() % 2
    orders = [order(exponents ^ (1 << a), step) for a in range(step)]
    first_unpaired = (folded ^ 1).bit_count()
    best_unpaired = folded.bit_count()-1
    if step <= 256:
        base = conjugates(width)
        signature = ((1 << width)-1)*sign
        for i in np.flatnonzero(bits):
            signature ^= base[i]
        assert width-order(signature, width) == step+1
        for a, v in enumerate(orders):
            normalized = signature ^ base[a]
            rank = width-order(normalized, width)
            assert rank == step+1-v if v < step else rank <= 1
            if step <= 8:
                assert rank == binary_rank(rotate(normalized, width, j) for j in range(width))
            assert (normalized == rotate(normalized, width, step//2)) == (v > step//2)
            stats["ranks"] += 1
    return orders[0], max(orders), first_unpaired, best_unpaired


def depth_folds(h, target, profile, stats):
    width = len(profile)
    bits = classes(profile)
    for j in range(1, (h-3)//2):
        stride = 1 << j
        count = stride**2
        if count > width:
            break
        lower = h-2*j
        shifted = target-prescribed(h)+prescribed(lower)
        small = histogram(prefixes(lower, shifted), width//stride)
        grouped = np.roll(small, len(small)//2).reshape(-1, stride)
        actual = fold(profile, width//count)
        assert np.array_equal(actual, np.bitwise_xor.reduce(grouped, axis=1))
        stats["depth bits"] += len(actual)
    for power in range(1, width.bit_length()):
        size = 1 << power
        assert np.array_equal(classes(fold(profile, size)), fold(bits, size//2))
        stats["angle folds"] += 1


def controls():
    stats = Counter()
    first_collision = None
    for h in range(5, 18, 2):
        size = 1 << h
        step = 1 << (h//2)
        width = 2*step
        roots = table(4*size)
        images = second(np.arange(size)-size//2)
        physical = prescribed(h)
        targets = range(1, size, 4) if h <= 11 else (physical, 1, 5, -7, 13, physical+4)
        seen = {}
        folded_signs = {}
        singleton_counts = Counter()
        for target in targets:
            rows = prefixes(h, target)
            sign, _, _ = pair_sum(rows, stats)
            x = ((roots[(target-images) % (4*size)]+size//2)//size) % 4
            assert sign == ((x+1)//2).sum() % 2
            assert high_sum(h, 0, 0, target, 0, 0, 0, 2) == x.sum() % 4
            assert sign == sum(floor_sum(b, width, s, s) for b, _, _, s in rows) % 2
            signed = histogram(rows, 2*width)
            assert sign == signed[width:].sum() % 2
            literal = literal_counts(rows, 2*width)
            assert np.array_equal(literal % 2, signed)
            profile = fold(signed, width)
            direct = x.reshape(width, step).sum(axis=1) % 2
            assert np.array_equal(profile, direct)
            for j in range(1, width.bit_length()):
                reduced = 1 << j
                assert np.array_equal(fold(profile, reduced), histogram(rows, reduced))
                stats["floor folds"] += 1
            depth_folds(h, target, profile, stats)
            bits = classes(profile)
            signatures(bits, sign, stats)
            key = packed(bits)
            folded = packed(fold(bits, step//2))
            singleton_counts["full"] += int(key.bit_count() == 1)
            singleton_counts["folded"] += int(folded.bit_count() == 1)
            if folded in folded_signs and folded_signs[folded][1] != sign:
                if not stats["opposite signs after duplication"]:
                    print("first folded collision", h, folded_signs[folded], (target, sign), folded)
                stats["opposite signs after duplication"] += 1
            folded_signs[folded] = target, sign
            if key in seen and seen[key][1] != sign and first_collision is None:
                first_collision = h, seen[key], (target, sign), key
            seen[key] = target, sign
            shifted = prefixes(h, target+size)
            assert all(other == (b ^ width, low, a, s)
                       for (b, low, a, s), other in zip(rows, shifted))
            assert pair_sum(shifted, stats)[0] == sign ^ 1
            stats["panels"] += 1
            stats["addresses"] += size
            stats["factors"] += int(literal.sum())
        if h <= 11:
            print("canonical", h, len(seen), dict(singleton_counts))
    print("controls", dict(stats), "first binary collision", first_collision)


def angle_certificate():
    witnesses = [3, 6, 2, 0, 1, 2, 1, 1, 2, 0, 1, 5, 0, 1, 5,
                 1, 0, 0, 2, 2, 2, 0, 7, 2, 0, 2, 5, 5, 0, 5]
    primes = 11, 13, 31, 61
    squares = {p: {i*i % p for i in range(p)} for p in primes}
    assert all(pow(4, 30, p) == 1 for p in primes)
    for d, r in enumerate(witnesses):
        assert 0 <= r < 2**(d if d >= 2 else d+30)
        for k in range(16):
            disc = (56+96*k)*4**d-7-24*second(r)
            assert any(disc % p not in squares[p] for p in primes)
    print("angle certificate", 16*len(witnesses))


def physical_tests():
    stats = Counter()
    for h in range(5, 24, 2):
        target = prescribed(h)
        rows = prefixes(h, target)
        step = len(rows)
        width = 2*step
        sign, distance, correction = pair_sum(rows, stats)
        moments, _ = calibrate(h, target, stats)
        assert sign == moments[0]
        profile = histogram(rows, width)
        depth_folds(h, target, profile, stats)
        bits = classes(profile)
        tall = sum(b >= width for b, _, _, _ in rows)
        if h == 17:
            assert 2*tall == step
            other = prefixes(h, target+(1 << h))
            assert np.array_equal(literal_counts(rows, width), literal_counts(other, width))
            other_sign = pair_sum(other, Counter())[0]
            assert other_sign == sign ^ 1
            print("equal counts", h, sum(row[0] for row in rows), sign, other_sign)
        data = signatures(bits, sign, stats)
        print("physical", h, sign, tall, distance, correction, int(bits.sum()), *data)
    print("physical checks", dict(stats))


def series_tests():
    max_h = 17
    modulus = 4 << max_h
    roots = table(modulus)
    target = -pow(3, -1, modulus)
    values = roots[(target-second(np.arange(modulus//2))) % modulus]
    masks = {}
    cuts = {}
    stats = Counter()
    for p in range(1, max_h+2):
        size = 1 << p
        mask = 1 ^ (values[:size]//size % 2)
        assert mask.sum() % 2
        if p > 1:
            assert np.array_equal(fold(mask, size//2), masks[p-1])
        masks[p] = mask
    expansion = pascal(packed(masks[max_h+1]), 2 << max_h)
    coeff = np.unpackbits(np.frombuffer(expansion.to_bytes(modulus//16, "little"),
                                        dtype=np.uint8), bitorder="little")
    for j in range(2, max_h+1):
        size = 1 << j
        positive = int((values[:size]//(2*size)).sum() % 2)
        centered = np.arange(-size//2, size//2)
        lifted = roots[(target-second(centered)) % modulus]
        cuts[j] = int((lifted//(2*size)).sum() % 2)
        assert positive == 1 ^ coeff[size]
        assert cuts[j] == 1 ^ coeff[size] ^ coeff[size//2]
        if j % 2 and j >= 5:
            rows = prefixes(j, prescribed(j))
            step = len(rows)
            width = 2*step
            bit, _, correction = pair_sum(rows, stats)
            assert bit == cuts[j] and correction == coeff[3*step//2]
            profile = histogram(rows, width)
            representatives = angles(width)
            possible = np.ones(step, dtype=bool)
            for power in range(2, width.bit_length()):
                length = 1 << power
                section = coeff[:length*step:step]
                actual = fold(profile, length)
                shift = length//2 if length == width else 0
                predicted = rotate(pascal(packed(section), length), length, shift)
                assert predicted == packed(actual)
                inner = (np.arange(length)+length//4) % length < length//2
                parity = int(actual[inner].sum() % 2)
                assert parity == cuts[j//2+power-1] ^ int(length == width)
                possible &= inner[representatives % length] == parity
                assert possible.sum() == width//length
                stats["central tests"] += 1
            reference = int(np.flatnonzero(possible)[0])
            assert (packed(classes(profile)) == 1 << reference) == (classes(profile).sum() == 1)
            stats["matching references"] += int(classes(profile).sum() == 1)
            for d in (3, 4):
                if j <= d:
                    continue
                block = 1 << d
                local = ((lifted+size//2)//size % 2).reshape(-1, block)
                label = roots[(prescribed(j)-second(centered)) % modulus]
                actual = ((label+size//2)//size % 2).reshape(-1, block)
                formula = 1 ^ ((values[:size]+size//2)//size % 2).reshape(-1, block)
                assert np.array_equal(actual, formula)
                assert np.array_equal(actual, np.roll(1 ^ local, len(local)//2, axis=0)
                                      ^ (np.arange(len(local)) >= len(local)//2)[:, None])
                if d == 3 and j >= 11:
                    counts = np.bincount(np.packbits(actual, axis=1).ravel(), minlength=256)
                    print("8-bit patterns", j, np.count_nonzero(counts),
                          "TV numerator / denominator", abs(counts-len(actual)//256).sum(),
                          2*len(actual))
                stats["aligned bits"] += size
    for p in range(2, 14):
        for d in range(min(6, p)):
            size = 1 << p
            step = 1 << d
            grid = masks[p].reshape(-1, step)
            for a in range(step):
                selected = (np.arange(step) & a) == a
                direct = np.bitwise_xor.reduce(grid[:, selected], axis=1)
                assert pascal(packed(direct), size//step) == packed(coeff[a:size:step])
                stats["section masks"] += 1
    print("series", dict(stats))



def valuation(value):
    value = int(value)
    assert value
    return (value & -value).bit_length()-1


def column(t, length):
    """Scaled Taylor coefficients of the inverse 3/2 power of the discriminant."""
    disc = -7-72*t-192*t*t
    previous, current = 0, 1
    result = []
    for j in range(length):
        result.append(current*disc**(length-1-j))
        numerator = (2*j+3)*(36+192*t)*current+192*(j+2)*disc*previous
        previous = current
        current, rem = divmod(numerator, j+1)
        assert rem == 0
    return result


def determinant_tests():
    stats = Counter()
    for length in range(1, 11):
        indices = range(length)
        pairs = length*(length-1)//2
        weight = sum(j.bit_count() for j in indices)
        for d in (0, 2, 6):
            factors = [2+d*(j+1)-valuation(j+1) for j in indices]
            for y in (-11, 0, 17):
                for offsets in (list(indices), [5-8*i*i for i in indices],
                                [(1 << i)+i*i for i in indices]):
                    gaps = [sum(valuation(u-v) for v in offsets if u != v) for u in offsets]
                    cols = [column((y << d)+u, length) for u in offsets]
                    det = valuation(fmpz_mat(cols).det())
                    assert det == 4*pairs+weight+sum(gaps)//2
                    assert sum(factors) == 2*length+d*(pairs+length)-valuation(factorial(length))
                    stats["determinants"] += 1
                    if length > 6:
                        continue
                    loss = d*length+2+4*(length-1)+max(i.bit_count() for i in indices)+max(gaps)
                    for i in indices:
                        for j in indices:
                            minor = [row[:j]+row[j+1:] for row in cols[:i]+cols[i+1:]]
                            value = fmpz_mat(minor).det() if minor else 1
                            assert not value or det+factors[j]-valuation(value) <= loss
                            stats["cofactors"] += 1
    print("Wronskian", dict(stats))


def small_bumps():
    for n in range(3, 10):
        size = 1 << n
        quarter = size//4
        taps = np.zeros(size, dtype=np.int64)
        taps[:quarter] = 1
        kernel = np.array([taps @ np.roll(taps, shift) for shift in range(size)])
        assert kernel.sum() == quarter**2 and kernel.max() == quarter
        assert not np.any(np.roll(kernel, quarter)[size//2:])
        # Exact vanishing at every nonzero multiple of four by residue counts.
        assert np.all(taps.reshape(4, -1).sum(axis=0) == 1)
    print("triangular bumps", 7)


def physical_bounds():
    for h in (110_730_997, 166_096_015):
        for d, length in ((11, 2048), (12, 4096), (13, 7000), (13, 8192)):
            n = h-d+1
            loss = (d+4)*length+(1 << d)-3
            exponent = (n-loss-2)//(length+1)
            log_count = (n+length-1).bit_length()
            margin = exponent-log_count-2*(length+1)
            if length <= 7000 or h == 166_096_015:
                assert margin > 0
            print("support", h, d, length, loss, exponent, margin)
            if length == 4096:
                # J=2^140, ln 2<.694, pi>3.14 and sin(x)>=x/1.001 at these frequencies.
                assert 4004*(2000+140*694) < 64*3140*2000
                assert 2*1000+140*694 < 100*1000 and n+3 < 2**28
                assert 8*length*100 < 7 << (140-121)
                saving = exponent-log_count-28-6*length-length//2
                assert saving > 124
                print("smoothed TV saving", saving)



def cubic(coefficients, x):
    a, b, c, d = coefficients
    return a+x*(b+x*(c+x*d))


def cubic_total(coefficients, parity, size):
    """Sum the high quotients over one input parity by four power sums."""
    count = size//2
    a, b, c, d = coefficients
    linear = count*(count-1)//2
    quadratic = count*(count-1)*(2*count-1)//6
    total = count*cubic(coefficients, parity)
    total += 2*linear*(b+2*c*parity+3*d*parity**2)
    total += 4*quadratic*(c+3*d*parity)+8*linear**2*d
    total -= count*(1-parity)+2*linear
    result, remainder = divmod(total, size)
    assert remainder == 0
    return result


def cycle_tests():
    stats = Counter()
    failing = []
    for j in range(2, 16):
        size = 1 << j
        modulus = 4*size
        third = pow(3, -1, modulus)
        horizontal = 5*third % modulus, -51, 576, -2304
        vertical = -21, -327, -1728, -3072
        roots = table(modulus)
        lifted = roots[(-third-second(np.arange(size))) % modulus]
        x0 = int(lifted[0])//size
        v, t = int(lifted[0]) % size, 0
        seen_v, seen_t = set(), set()
        total = 0
        odd_prefix = 0
        pairs = 0
        for i in range(size):
            seen_v.add(v)
            seen_t.add(t)
            assert int(lifted[t]) % size == v
            before = int(lifted[t])//size
            left, v = divmod(cubic(horizontal, v), size)
            right, t = divmod(cubic(vertical, t), size)
            delta = left+right
            assert int(lifted[t])//size == (before+delta) % 4
            if i % 2:
                odd_prefix ^= delta % 2
            else:
                total += delta
                pairs ^= (delta % 2)*odd_prefix
        assert t == 0 and v == int(lifted[0]) % size and len(seen_t) == len(seen_v) == size
        assert total == cubic_total(horizontal, 1, size)+cubic_total(vertical, 0, size)
        assert total % 4 == odd_prefix == 1
        direct = int((lifted//(2*size)).sum() % 2)
        assert direct == (x0+total//2+pairs) % 2
        if pairs:
            failing.append(j)
        stats["depths"] += 1
        stats["transitions"] += size
    print("cubic cycles", dict(stats), "failed order omissions", failing)



if __name__ == "__main__":
    controls()
    angle_certificate()
    physical_tests()
    series_tests()
    determinant_tests()
    small_bumps()
    physical_bounds()
    cycle_tests()
