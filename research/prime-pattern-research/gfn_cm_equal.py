"""Power fibers of the two equal-neighbor branches at p=M²+1."""

from collections import Counter
from itertools import combinations
from math import gcd, pi, sin, sqrt, tan

import numpy as np

from gfn_cm_lags import signs
from gfn_cm_trace import fields


def fiber_counts(m, word, h, tally):
    order = len(word)
    size = order//(2*h)
    left = word[1::2].reshape(h, size)
    right = np.roll(word[1::2], order//4).reshape(h, size)
    sums = left.sum(axis=0)
    other = right.sum(axis=0)
    squares = (left*right).sum(axis=0)
    linear = sums+other
    assert np.array_equal(linear, -linear[::-1])
    assert np.array_equal(squares, squares[::-1])
    assert not linear.sum() and not squares.sum()
    if h % 2 == 0:
        assert np.array_equal(sums, other) and not (squares % 2).any()
        half = squares//2
        assert 2*(half @ half)+(sums @ sums) <= 2*(order+1-h)
        assert sums @ sums <= order+1-2*h
        bound = 3*(order+1)-4*h
    else:
        assert linear @ linear + 2*(squares @ squares) <= 4*(order+1-2*h)
        bound = 2*(order+1-2*h)
    counts = []
    for eta in (1, -1):
        count = ((left == eta) & (right == eta)).sum(axis=0)
        assert np.array_equal(4*count, h+eta*linear+squares)
        assert count.sum() == order//8
        # TV = sum |4*count-h| / (2*h*size).
        deviation = int(np.abs(4*count-h).sum())
        assert deviation**2 <= size*2*bound
        missing = int(np.count_nonzero(count == 0))
        assert missing*h*h <= 2*bound
        if h >= 3*m:
            assert missing == 0
        if h == m:
            assert missing <= 5
            tally["midpoint_missing", m] = missing
        counts.append(count)
    tally["partitions"] += 1
    tally["fibers"] += size
    return counts


def direct(m, h, counts, g, chi, tally):
    p = m*m+1
    for eta, count in zip((1, -1), counts, strict=True):
        literal = Counter(pow(x, h, p) for x in range(2, p-1)
                          if chi[x] == -1 and chi[1-x] == eta and chi[1+x] == eta)
        compressed = {pow(g, (2*i+1)*h, p): int(c) for i, c in enumerate(count) if c}
        assert literal == compressed
        tally["literal"] += 1


def fourth_moments(period, first, second, tally):
    """Exact Fourier moments by cyclic convolution with a length-four word."""
    # For a pair containing zero use the two real internal entries at 0 and M.
    if first == 0:
        left = {0: 1, period//2: 1}
    else:
        left = {first: 1, (-first) % period: (-1)**first}
    right = {second: 1, (-second) % period: (-1)**second}
    assert not left.keys() & right.keys()
    def variance(left, choice):
        vector = left | {k: choice*v for k, v in right.items()}
        corr = Counter()
        for i, x in vector.items():
            for j, y in vector.items():
                corr[(i-j) % period] += x*y
        assert corr.pop(0) == 4
        tally["fourth_moments"] += 1
        return sum(x*x for x in corr.values())

    for choice in (1, -1):
        variance16 = variance(left, choice)
        if first == 0:
            flipped = variance({0: 1, period//2: -1}, choice)
            if 4*second % period == 0:
                assert flipped == 0
                tally["order_four"] += 1
            elif second % 2:
                assert variance16 == flipped == 6
            else:
                assert min(variance16, flipped) >= 14
        else:
            assert variance16 >= 4


def arbitrary_shifts(m, word, tally):
    p = m*m+1
    # Two reciprocal external cosets or a pair together with both internal ones.
    r = m//2
    means = word.reshape(r, 2*m).sum(axis=0)
    if m <= 128:
        for first, second in combinations(range(m), 2):
            fourth_moments(2*m, first, second, tally)
            tally["general_pairs"] += 1
    ordered = sorted(abs(int(x)) for x in means[1:m])
    assert sum(ordered[-2:]) <= sqrt(p)*71/72
    if m % 64 == 0:
        assert sum(abs(int(means[i])) > .99*r for i in range(1, m+1)) <= 1
    means = word.reshape(m, m).sum(axis=0)
    for i, value in enumerate(means):
        d = m//gcd(i, m)
        if d <= 2:
            continue
        length = d//gcd(d, 2)
        envelope = (1/(length*tan(pi/(2*length))) if length % 2 == 0
                    else 1/(length*sin(pi/(2*length))))
        assert abs(value) <= sqrt(p)*envelope+1e-10
        if m % 3:
            assert envelope < .647214
        tally["external"] += 1
        if d <= 6:
            tally["small_order", d] += 1


def compare_shifts(m, word, g, chi, power, counts, tally):
    p = m*m+1
    order = m*m
    length = order//(2*power)
    period = 2*power
    options = (m & -m)//(2 if power == m//2 else 4)
    roots = {pow(g, length*j, p): j for j in range(period)}
    log_three = roots[pow(3, length, p)]
    assert log_three % 2 == 1
    # The two exceptional Fourier frequencies have squared norm one.
    words = word.reshape(length, period)
    means = words.sum(axis=0)
    assert means @ means == p-2*length
    spectrum = np.fft.fft(means)
    norms = np.rint(abs(spectrum)**2).astype(np.int64)
    assert np.all(norms[[0, period//2]] == 1)
    assert np.count_nonzero(norms == p) == period-2
    transforms = [np.fft.fft(c) for c in counts]
    for j in range(options):
        idx = (power-j*log_three) % period
        bias = abs(int(means[idx]))/length
        masked = words[:, idx]
        assert not np.any(masked == 0)
        if j and power == m//2:
            d = period//gcd(idx, period)
            assert d % 4 == 0
            assert bias <= sqrt(p)*2/(length*d*tan(pi/d))+1e-12
        if not j and power == m//2:
            layers = min(4, (m & -m).bit_length()-1)
            floor = 1-2**(1-layers)-layers*(1-bias)
            assert means[0]/m >= floor-1e-12
        # All powers u in the allowed subgroup rotate this sign word.
        signal = np.fft.fft(masked)
        for transform, count in zip(transforms, counts, strict=True):
            corr = np.fft.ifft(transform*np.conj(signal)).real
            rounded = np.rint(corr).astype(np.int64)
            assert np.max(abs(rounded-corr)) < 1e-6
            assert rounded[0] == count @ masked
            diff = abs(length*rounded-int(count.sum())*int(means[idx]))
            assert 4*int(diff.max()) <= length*int(np.abs(4*count-power).sum())
            tally["all_shifts"] += length
            tally["zero_minority"] += int(np.count_nonzero(abs(rounded) == count.sum()))
    if power != m:
        return
    for j, k in combinations(range(options), 2):
        first = (m-j*log_three) % period
        second = (m-k*log_three) % period
        if j:
            total = abs(int(means[first]))+abs(int(means[second]))
            limit = 71/72
        else:
            total = (abs(int(means[0]))+abs(int(means[m])))/2 + abs(int(means[second]))
            limit = .968
        assert total <= sqrt(p)*limit+1e-12
        tally["pairs"] += 1
        tally["ratio_three"] += j > 0 and k == 3*j


def moving(m, word, tally):
    order = len(word)
    odd = np.arange(1, order, 2)
    for eta in (1, -1):
        chosen = odd[(word[odd] == eta) & (word[(odd+order//2) % order] == eta)]
        assert len(chosen) == order//8
        for k in (-2, -1, 1, 2):
            for sign in (0, order//2):
                values = word[((m+k)*chosen+sign) % order]
                assert np.all(values)
                minority = (len(chosen)-abs(int(values.sum())))/(2*len(chosen))
                assert minority > (.04279 if k % 2 else 1/30)
                tally["moving"] += 1
                tally["minimum", k % 2] = min(tally["minimum", k % 2], minority)


def moving_window(m, word, tally):
    order = len(word)
    n = order//2
    odd = np.arange(1, order, 2)
    left = word[odd]
    right = word[(odd+n) % order]
    plus = odd[(left == 1) & (right == 1)]
    minus = odd[(left == -1) & (right == -1)]
    mixed = odd[(left == 1) & (right == -1)]
    radius = (m & -m)//2
    for k in range(-radius, radius+1):
        if k == 0:
            continue
        e = m+k
        for shift in (0, n):
            def sign_sum(indices):
                values = word[(indices*e+shift) % order]
                assert np.all(values)
                return int(values.sum())

            total = sign_sum(plus)
            assert sign_sum(minus) == (-1)**e*total
            if gcd(e, order) == 2:
                assert sign_sum(mixed) == -total
                tally["balanced_permutations"] += 1
            if abs(total) == len(plus):
                tally["constant", m, k, shift//n] += 1
            tally["window_tests"] += 1


def run():
    tally = Counter({("minimum", 0): 1, ("minimum", 1): 1})
    for m in [4, *fields(800)]:
        if m > 256 and m % 8:
            continue
        word, g, chi = signs(m)
        if m <= 256:
            tally["small_fields"] += 1
            moving_window(m, word, tally)
            n = m*m//2
            divisors = [h for h in range(1, n+1) if n % h == 0]
            for h in divisors:
                counts = fiber_counts(m, word, h, tally)
                if m <= 40:
                    direct(m, h, counts, g, chi, tally)
        if m <= 128 or m % 8 == 0:
            arbitrary_shifts(m, word, tally)
        if m % 8 == 0 and chi[3] == -1:
            tally["shift_fields"] += 1
            for power in (m//2, m):
                counts = fiber_counts(m, word, power, Counter())
                compare_shifts(m, word, g, chi, power, counts, tally)
        if m % 32 == 0:
            moving(m, word, tally)
    missing = {}
    for key in list(tally):
        if isinstance(key, tuple) and key[0] == "midpoint_missing":
            quantity = tally.pop(key)
            if quantity:
                missing[key[1]] = quantity
    print("Missing values by M", missing)
    print("Totals", dict(tally))
    assert tally["zero_minority"] == 0
    assert .824/.8255 < 1 and 2/pi < .637
    assert .9**2+(1-2**(-3)-4*.1)**2 > 1
    assert 1-3/(16*(1+sqrt(2))**2) < .968
    assert 3*.99+1-2**(-5)-6*.01 > 4*.968


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable fiber and spectral checks")
    run()
