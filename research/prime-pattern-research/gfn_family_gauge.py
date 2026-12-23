"""One-root terminal, per-selector integer bounds and exact short polynomial tests."""
from collections import Counter
from random import Random

from flint import nmod_poly
import numpy as np

from gfn_discovery_direct_short import nonsquare
from gfn_discovery_parity_grid import PRIMES
from gfn_family_sparse import center, encode
from gfn_family_sparse_shift import finish
from gfn_half_fold_check import K, LIMIT, R


def terminal_pad(q):
    h = q // 2
    z = (LIMIT * q + h * h) // R
    dot = max((i + 1) * h * h + (7 - i) * h * z for i in range(8))
    assert 2 * dot + LIMIT * q < 1 << 63
    raw = (2 * dot + LIMIT * q) // R
    assert raw < LIMIT
    return raw


def errors(q):
    """Ordinary roots in selector order. Reversal gives reciprocal error."""
    heap = np.ones(1 << 18, dtype=np.int64)
    seed = nonsquare(q)
    for d in range(18):
        n = 1 << d
        factor = pow(seed, (q - 1) // (4 * n), q)
        heap[n:2*n] = (heap[:n] * factor) % q
    rem = heap * R % q
    return np.minimum(rem, q - rem)


def pair_sum(values):
    return values[::2] + values[1::2]


def scaled(cap, error):
    return (cap * error + R - 1) // R


def next_peak(q, cap, residual):
    """Two sibling d15 joins. Either sibling may supply the skipped arm."""
    weighted = (q * LIMIT + cap * residual) // R
    left = cap[::2] + weighted[1::2]
    right = cap[1::2] + weighted[::2]
    return np.maximum(left, right)


def stripe(q, err, incoming):
    # All d16 joins are ordinary. Retain the B pairing at d15,
    # which uses a reciprocal on the left and an ordinary on the right.
    residual = err[1 << 16:1 << 17][::-1]
    # The four fold bins intersect a tighter input interval at d16.
    assert incoming.max() <= q + K
    pad = abs(q - K)
    weighted = scaled(incoming, residual)
    plain = np.full_like(weighted, pad)
    uu, vv = q + pair_sum(plain), q + pair_sum(weighted)
    assert min(uu.min(), vv.min()) > 0 and max(uu.max(), vv.max()) < LIMIT
    row = err[1 << 15:1 << 16]
    even = np.arange(len(row)) % 2 == 0
    physical = np.where(even, row[::-1], row)
    alternative = np.where(even, row, row[::-1])
    upper = next_peak(q, uu, physical)
    original = next_peak(q, vv, physical)
    flipped = next_peak(q, vv, alternative)
    return upper, original, np.minimum(original, flipped)


def ranges():
    modes = ("UU", "low VV", "high VV", "low best", "high best")
    totals, fields, worst = Counter(), Counter(), {}
    for q in PRIMES:
        err = errors(q)
        pad = max(q - K, 2 * (K - q))
        high = q + pair_sum(scaled(terminal_pad(q), err[1 << 17:]))
        low = np.full_like(high, q + 2 * pad)
        assert max(high.max(), low.max()) < LIMIT
        uu, high_peak, high_best = stripe(q, err, high)
        uu_low, low_peak, low_best = stripe(q, err, low)
        assert np.array_equal(uu_low, uu)
        cases = (uu, low_peak, high_peak, low_best, high_best)
        for label, bound in zip(modes, cases, strict=True):
            failed = int(np.count_nonzero(bound >= LIMIT))
            totals[label] += failed
            fields[label] += int(failed > 0)
            peak = (int(bound.max()), q, int(bound.argmax()))
            worst[label] = max(worst.get(label, (0, 0, 0)), peak)
        if q in PRIMES[:6]:
            print("Mandatory q, high VV peak/index/failures, best peak/failures", q,
                  int(high_peak.max()), int(high_peak.argmax()), int((high_peak >= LIMIT).sum()),
                  int(high_best.max()), int((high_best >= LIMIT).sum()))
    for label in modes:
        print(label, "peak, q, index, failed bounds, fields", *worst[label], totals[label], fields[label])


def wrap_word(x, w, q):
    quotient = (R * w + q // 2) // q
    return x * w - q * ((x * quotient + LIMIT) // R)


def leaf(data, w, q):
    """Reproduce the two eight-word squares and the common-root inverse."""
    pos, neg = [], []
    w = center(w, q)
    for a, b in zip(data[:8], data[8:], strict=True):
        left, right = encode(a, 1, q), encode(b, w, q)
        for sign, child in ((1, pos), (-1, neg)):
            value = (center(left + sign * right, R) * q + LIMIT) // R
            assert value == center(a + sign * w * b, q)
            child.append(value)

    def dot(x, root):
        z = [wrap_word(v, root, q) for v in x[4:]]
        out = [0] * 8
        for i in range(8):
            for j in range(i, 8):
                y = x[j] if i + j < 8 else z[j - 4]
                out[(i + j) % 8] += (1 if i == j else 2) * x[i] * y
        return out

    positive, negative = dot(pos, w), dot(neg, -w)
    plain, high = [], []
    quotient = (R * w + q // 2) // q
    for x, y in zip(positive, negative, strict=True):
        total, diff = finish(x + y, q), finish(x - y, q)
        plain.append(total - q * (total // K))
        high.append(diff * w - q * (diff * quotient // R))
    return plain + high


def rotate_back(raw, q, damage):
    out = [v % q for v in raw]
    if damage != "omit":
        for i in range(8, 16):
            stripe = out[i::16]
            first = stripe[0] if damage == "sign" else -stripe[0]
            out[i::16] = stripe[1:] + [first % q]
    return out


def short_square(data, q, shift=0, exchanges=(), *, subtree=None):
    length = len(data)
    last = length.bit_length() - 5
    # At depth d, u has order 2^(d+2). The right child uses the
    # other square root of -u, with no change to the stripe rotation.
    first, selector = (0, 0) if subtree is None else subtree
    assert 0 <= selector < 1 << first
    start = 1 + 2 * int(f"{selector:0{first}b}"[::-1], 2)
    primitive = pow(nonsquare(q), (q - 1) // (4 << (last + first)), q)

    def visit(x, d, index, power):
        w = pow(primitive, power << (last - d), q)
        if len(x) == 16:
            return leaf(x, w, q)
        flip = d == last - 3 and index in exchanges
        if flip:
            w = q - w
        half = len(x) // 2
        inv = pow(w, -1, q)
        reverse = index & 2
        children = []
        for side in (0, 1):
            sign = 1 - 2 * side
            y = [center(b + sign * inv * a if reverse else a + sign * w * b, q)
                 for a, b in zip(x[:half], x[half:], strict=True)]
            next_power = power + (side ^ flip) * (2 << (d + first))
            children.append(visit(y, d + 1, 2 * index + side, next_power))
        pairs = list(zip(*children, strict=True))
        swap = bool(index & 1) and d + 1 < last
        factor = w if swap else inv
        if d == last - 1:
            factor = pow(w, 2 * shift - 1, q)
        if subtree is None:
            sums = [(a + b) % q for a, b in pairs]
            diffs = [(factor * (a - b)) % q for a, b in pairs]
        else:
            assert first == 14 and last == 3
            bias = q if d > 0 else 0
            sums = [a + b - bias for a, b in pairs]
            delta = [a - b for a, b in pairs]
            assert all(-LIMIT <= x < LIMIT for x in sums + delta)
            factor = center(factor, q)
            if d == 1:
                diffs = [wrap_word(x, factor, q) for x in delta]
            else:
                sums = [x - q * (x // K) for x in sums]
                t = (factor * R + q // 2) // q
                diffs = [x * factor - q * (x * t // R) for x in delta]
            assert all(-LIMIT <= x < LIMIT for x in sums + diffs)
        return diffs + sums if swap else sums + diffs

    return visit(data, 0, selector, start)


def squares():
    rng = Random(202612231953)
    correct = words = 0
    caught = Counter()
    for q in PRIMES:
        for n in (32, 64, 128, 256):
            for data in ([q // 2, -(q // 2)] * (n // 2),
                         [rng.randrange(-q, q + 1) for _ in range(n)],
                         [rng.randrange(-LIMIT, LIMIT) for _ in range(n)]):
                poly = nmod_poly(data, q)
                direct = poly * poly
                gain = n // 8 * pow(R, -1, q)
                target = [int((direct[i] - direct[i + n]) * gain) for i in range(n)]
                raw = short_square(data, q)
                assert rotate_back(raw, q, None) == target
                for damage in ("omit", "sign"):
                    caught[damage] += rotate_back(raw, q, damage) != target
                correct += 1
                words += n
    print("Squares, words, detected faults", correct, words, caught)
    assert all(caught[key] == correct for key in ("omit", "sign"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ranges()
    squares()

