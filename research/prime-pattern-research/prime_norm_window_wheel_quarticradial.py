"""Binomial moments of clipped Gaussian parity, including all physical signed masks."""

from math import isqrt

import numpy as np
from flint import fmpz

from prime_norm_window_wheel_quarticgaussian import rows, value


def transform(coeffs):
    """Substitute q=1+z over F_2 for every column independently."""
    out = coeffs.copy()
    step = 1
    while step < len(coeffs):
        block = out.reshape(-1, 2, step, *out.shape[1:])
        block[:, 0] ^= block[:, 1]
        step *= 2
    return out


def first(bits):
    assert bits.any()
    return int(bits.argmax())


def cyclic_rank(words):
    pivots = {}
    for word in words:
        while word:
            col = word.bit_length()
            if col not in pivots:
                pivots[col] = word
                break
            word ^= pivots[col]
    return len(pivots)


def rank_check(bits):
    period = len(bits)
    word = sum(int(bit) << j for j, bit in enumerate(bits))
    doubled = (word << period) + word
    mask = (1 << period)-1
    rank = cyclic_rank((doubled >> j) & mask for j in range(period))
    expected = period-first(transform(bits)) if word else 0
    assert rank == expected


def leading(b):
    return sum((b & index) == 0 for index in (8, 7, 5, 3, 0)) % 2


def normalized(horizon, correction):
    """Only the small quotient signs, independent of the length of the big box."""
    h = np.arange(horizon)
    energy = h+4*h*h
    left = np.zeros(horizon, dtype=np.uint8)
    left[energy % horizon] = (energy//horizon) & 1
    left = np.r_[np.uint8(1), transform(left)]
    k = horizon//8
    j = np.arange(k)
    tri = j*(j+1)//2
    right = np.zeros(k, dtype=np.uint8)
    right[tri % k] = (tri//k+correction*j) & 1
    odd = np.zeros(horizon+1, dtype=np.uint8)
    odd[0] = 1
    odd[8::8] = transform(right)
    odd[1:] ^= odd[:-1].copy()
    return np.convolve(left, odd)[:horizon+1] & 1


def small():
    sections = ranked = moments = misses = shifted = 0
    for d in (16, 32, 64, 128, 256, 512):
        size = 2*d*d
        h = np.arange(-d//2, d//2)
        w = np.arange(1, d+1)
        energies = (h+4*h*h)[:, None] + w*w
        raw = (np.bincount(energies.ravel(), minlength=size) & 1).astype(np.uint8)
        changed = raw.copy()
        changed[energies[0]] ^= 1
        changed[(energies[0]+d) % size] ^= 1
        total = transform(raw)
        assert first(total) == 5*d-9
        for power in range(4, d.bit_length()-2):
            horizon = 1 << power
            prefix = total[5*d-9:5*d-8+horizon]
            assert np.array_equal(prefix, normalized(horizon, 1))
            misses += np.count_nonzero(prefix != normalized(horizon, 0))
        for power in range(4, d.bit_length()):
            m = 1 << power
            out = raw.reshape(-1, m)
            data = transform(out)
            start = 5*d//m-1
            predicted = np.array([leading(b) for b in range(m)])
            assert not data[:start].any()
            if d == 16:
                for part, offset in ((h+4*h*h, d-1), (w*w, 4*d-8)):
                    series = transform((np.bincount(part, minlength=size) & 1).astype(np.uint8))
                    print('D=16 factor', series[offset:offset+9].tolist())
            assert np.array_equal(data[start], predicted)
            sections += m
            shifted += np.count_nonzero(transform(changed.reshape(-1, m))[start] != predicted)
            for index in range(start+1):
                mask = np.arange(len(out)) & index == index
                assert np.array_equal(np.bitwise_xor.reduce(out[mask]), data[index])
                moments += m
            if len(out) <= 128:
                for column in out.T:
                    rank_check(column)
                    ranked += 1
    assert misses and shifted
    print("Leading bits, individual moments, ranks, lost corrections, shifts",
          sections, moments, ranked, misses, shifted)
    print("Nonzero leading residues", [b for b in range(16) if leading(b)])


def counts(d, m):
    h = np.arange(-d//2, d//2)
    energy = h+4*h*h
    lookup = np.empty(m, dtype=np.int64)
    lookup[energy[:m] % m] = np.arange(m)
    squares = np.arange(1, d+1)**2
    idx = lookup[(-squares) % m]
    result = np.zeros(2*d*d//m, dtype=np.int64)
    for shift in range(0, d, m):
        sums = energy[idx+shift]+squares
        assert not np.any(sums % m)
        result += np.bincount(sums//m, minlength=len(result))
    return result


def clipped(a):
    r = 1 << (2*a)
    lost = {}
    for v, sign in rows():
        if (-1)**a*sign < 0:
            continue
        n = value(a, v, 1)
        loss = [0, 0]
        for i, step in enumerate((2, 4)):
            for z in range(r+(1-i), isqrt(n)+1, step):
                rem = n-z*z
                loss[i] += isqrt(rem)**2 == rem
        lost[v] = loss
    return lost


def panels():
    for a in range(4, 13):
        x = 1 << a
        r = x*x
        if a <= 9:
            m = r//16
            padded = counts(r//2, m)
            half = counts(r//4, m)
            assert first(transform((padded & 1).astype(np.uint8))) == 39
            assert first(transform((half & 1).astype(np.uint8))) == 19
        if a < 8:
            continue
        lost = clipped(a)
        result = [sum(c) for c in zip(*lost.values())]
        flips = sum(sum(c) % 2 for c in lost.values())
        print("Clip", a, len(lost), result, flips)
        if a == 8:
            assert lost[-188] == [0, 1] and lost[-148] == [1, 0]
        if a <= 9:
            indices = [r+(-1)**a*s*x+v for v, s in rows()]
            labels = [bool(fmpz(1+r*i).is_prime()) for i in indices]
            summary = int(padded[indices].sum()), int((padded[indices] & 1).sum()), sum(labels)
            assert summary == {8: (677, 105, 93), 9: (657, 87, 73)}[a]
            assert all(padded[i]-half[i] == sum(lost.get(i-r-x, ())) if i > r
                       else padded[i] == half[i] for i in indices)
            print("Joint terminal", a, summary)
            # Invert after sending the formal end of each orientation to 8R-1.
            for direction in (1, -1):
                top = direction*r+x+239
                shift = 8*r-1-top
                moved = np.roll((padded[::direction] & 1).astype(np.uint8),
                                shift+int(direction == -1))
                data = transform(moved)
                count = set()
                for i in indices:
                    deficit = top-direction*i
                    taps = [k for k in range(deficit+1) if k & deficit == k]
                    count.update(taps)
                    assert np.bitwise_xor.reduce(data[-1-np.array(taps)]) == padded[i] % 2
                expected = {(8, 1): 953, (8, -1): 957, (9, 1): 957, (9, -1): 955}
                assert len(count) == expected[a, direction]
                print("Orientation, union", direction, len(count))


def order(indices):
    """Divide a sparse binary polynomial by using a direct Pascal transform."""
    size = 1 << max(indices).bit_length()
    bits = np.zeros(size, dtype=np.uint8)
    bits[indices] = 1
    return first(transform(bits))


def closure(word):
    """All indices obtained by clearing any subset of the nine low bits."""
    for power in range(9):
        step = 1 << power
        low = ((1 << 512)-1)//((1 << step)+1)
        word |= (word >> step) & low
    return word


def rotations():
    full = (1 << 512)-1
    assert (633-(957-474)+1)//2 == 75
    assert 74*7 > 478
    assert 6*(2**10-1)+511 < 2**14
    assert 14+4*18 <= 86
    x = 2**42
    assert 2*x-478 > 511 and 511*(2*x+478)+511 < 2*x*x
    assert all(r <= 6 and 4 % (r & -r) == 0 for r in range(1, 7))
    for sign in (1, -1):
        allowed = [v for v, s in rows() if sign == s]
        span = min(v-u for u, v in zip(allowed, allowed[149:]))
        assert 3*span > 511 and any(v+1 in allowed for v in allowed)
        print("Minimum span of 150 rows", sign, span)
    for flip in (1, -1):
        for direction in (1, -1):
            top, bottom = [sum(1 << (239-direction*v) for v, s in rows()
                               if direction*flip*s == t) for t in (1, -1)]
            costs = []
            for shift in range(512):
                groups = []
                for word in (top << shift, bottom << shift):
                    groups.extend((closure(word & full), closure(word >> 512)))
                union = (groups[0] | groups[1] | groups[2] | groups[3]).bit_count()
                sizes = [g.bit_count() for g in groups]
                # A zero bottom word forces a top word with too many high subsets.
                lower = union+sum(sizes)-max(sizes[:2])
                # With no upper offset the labels are 0, 1, J, J+1.
                upper = union+(groups[1] | groups[3]).bit_count()
                upper += (groups[2] | groups[3]).bit_count()+sizes[3]
                costs.append((lower, upper, shift))
            print("Affine: sign, direction, bound, best, first", flip, direction,
                  min(costs), min((u, s) for _, u, s in costs), costs[0])
            expected = {(1, 1): 953, (1, -1): 957, (-1, 1): 957, (-1, -1): 955}
            assert min(costs)[0] == costs[0][1] == expected[flip, direction]


def masks():
    for width in range(1, 17):
        for word in range(1 << (width-1), 1 << width):
            weight = word.bit_count()
            reduced = word
            multiplicity = 0
            for k in (8, 4, 2, 1):
                if not reduced & (2**k-1):
                    reduced >>= k
                    continue
                if reduced >> k == reduced & (2**k-1):
                    multiplicity += k
                else:
                    reduced = (reduced >> k) ^ (reduced & (2**k-1))
                reduced &= (2**k-1)
            assert 1 << multiplicity.bit_count() <= weight
    for x, flip in ((256, 1), (512, -1)):
        legal = sorted(239+v+(1+t*flip)*x for v, t in rows())
        equations = [sum(1 << i for i, pos in enumerate(legal) if j & pos == j)
                     for j in range(2*x+160)]
        # The unequal-sign span is exhausted before the shared part starts.
        assert cyclic_rank(equations[:479]) == 474
        assert cyclic_rank(equations[:2*x]) == 474
        assert cyclic_rank(equations[:-1]) == 632
        assert cyclic_rank(equations) == 633
        for repeated, degrees in ((False, [0, 256, 384, 448, 464, 472, 476, 478]),
                                  (True, [0, 128, 144, 152, 156, 158, 159])):
            for k, j in enumerate(degrees):
                sites = [i for i in range(j+1) if i & j == i]
                if repeated:
                    selected = [3*i+offset for i in sites for offset in (0, 2*x)]
                else:
                    selected = [i if i in legal else i+2*x for i in sites]
                assert set(selected) <= set(legal)
                assert len(selected) == 1 << (k+int(repeated))
                assert order(selected) == j+2*x*repeated
        print("Rank at last two cuts, full-mask order", x, 632, 633, order(legal))


if __name__ == "__main__":
    small()
    panels()
    masks()
    rotations()
