"""Signed envelopes and a logical square for two changed orientation levels."""

from fractions import Fraction
from random import Random

from gfn_skip_layers import FIELDS, K, N, R, half, layers
from gfn_skip_root_lift import FACTORS, WIDE, WEIGHTS, root_caps


def swap(depth, group):
    if depth in (3, 4):
        return (group & 1) ^ (group >> (depth-1))
    return group & 1


def siblings():
    pairs = 0
    for child in range(1, 17):
        for g in range(0, 1 << child, 2):
            assert swap(child, g) ^ swap(child, g+1) == 1
            pairs += N >> child
    assert pairs == 16*(N//2)
    # The fixed terminal at depth 17 emits plain then weighted on both siblings.
    assert sum(swap(4, g//2) != ((g >> 1) & 1) for g in range(32)) == 16
    print("Opposite pairs per field, terminal like pairs per type", pairs, N//4)


def encode(value, q):
    w = (value+q//2) % q-q//2
    t = (R*w+q//2)//q
    assert abs(w) <= q//2 and abs(t) < R//2 and 2*abs(R*w-q*t) < q
    return w, t


def times(x, root, q, rounded=True):
    w, t = encode(root, q)
    assert abs(x) < R//2
    num = x*t+(R//2 if rounded else 0)
    assert abs(num) < 1 << 63
    result = x*w-(num//R)*q
    assert abs(result) < R//2
    return result


def fourth(q):
    seed = next(a for a in range(2, 128) if pow(a, (q-1)//2, q) != 1)
    return pow(seed, (q-1)//4, q)


def ranges():
    """Use separate bounds for the two outputs before their next join."""
    peaks = []
    caps = []
    ties = []
    first, second = root_caps()
    for j, q in enumerate(FIELDS):
        pad = max(q-K, 2*(K-q))
        for k in range(-2, 2):
            assert -pad <= k*(K-q) <= k*(K-q)+K-1 <= q+pad
        # Forward and inverse use identical two kinds of arithmetic bounds.
        forward = [q]
        for depth in range(18):
            m = forward[-1]
            error = m*(q//2)
            if depth % 2:
                m = q+pad+(error+R-1)//R
            else:
                m += (q*(R//2)+error)//R
            forward.append(m)
        assert forward == layers(q, False) and max(forward) < R//2
        loose = half.folded_bound(forward[-1], q)
        raw = half.raw_bounds(q, loose, 0xff)
        terminal = max(x+half.folded_bound(x, q) for x in raw)
        assert terminal < R//2 and 4*pad < q
        # Terminal U/U and V/V pairs precede the first opposite-type join.
        inverse = [q+2*((q+3)//4)]
        for depth in range(16, 0, -1):
            m = inverse[-1]
            if depth % 2:
                plain = m
                weighted = (q*(R//2)+m*(q//2))//R
                following = plain+weighted
                if depth == 3:
                    assert 2*plain >= R//2  # A same-type pair loses this certificate.
            else:
                plain = pad
                weighted = (m*(q//2)+R-1)//R
                following = q+plain+weighted
            inverse.append(following)
        assert inverse == layers(q, True) and max(inverse) < R//2
        peak = inverse[-1]
        peaks.append((max(forward), terminal, max(inverse), peak))
        w = fourth(q)
        assert w*w % q == q-1
        a = FACTORS[j]
        for v, cap in ((a, first[j]), (a*w, second[j]), (-a*w, second[j])):
            value, t = encode(v, q)
            assert encode(-v, q) == (-value, -t)
            assert (q*(R//2)+peak*abs(R*value-q*t))//R == cap
            for x in (0, -1, 1, -peak, peak, peak-1, 1-peak):
                assert abs(times(x, v, q)) <= cap
                assert times(-x, -v, q) == times(x, v, q)
            if v == a*w:
                x = (R//2)//(abs(t) & -abs(t))
                if x <= peak:
                    left, right = times(-x, v, q), times(x, v, q)
                    assert left+right == -q
                    ties.append((q, x, left, right))
        caps.append(max(first[j], second[j]))
        assert caps[-1] <= WIDE[j]
    ratio = sum(Fraction(t, q) for t, q in zip(caps, FIELDS, strict=True))
    top = sum(t*w for t, w in zip(caps, WEIGHTS, strict=True))
    assert ratio < Fraction(714, 100) and top < 1 << 63 and ties
    print("Forward, terminal join, inverse, last input", *map(max, zip(*peaks)))
    print("Caps, ratio and top", caps, float(ratio), top)
    print("Scaled fourth-root ties in range and one example", len(ties), ties[0])


def square(data, q, scale, fault=None):
    """Logical 128-point transform, direct canonical leaf squares at depth seven."""
    n = len(data)
    seed = next(a for a in range(2, 128) if pow(a, (q-1)//2, q) != 1)
    root = pow(seed, (q-1)//(2*n), q)
    assert n == 128 and pow(root, n//2, q) == fourth(q)

    def fold(x):
        return x-(x//K)*q

    def visit(values, depth, group, exponent):
        if len(values) == 1:
            return [values[0]**2 % q]
        w = pow(root, exponent, q)
        half_size = len(values)//2
        # A final unswapped split gives an ordinary one-word square at each leaf.
        reverse = depth > 0 and swap(depth-1, group//2)
        if fault == "parent" and depth == 5:
            reverse = (group >> 1) & 1
        switched = depth < 6 and swap(depth, group)
        forward = -pow(w, -1, q) if reverse else w
        left, right = [], []
        for i, (x, y) in enumerate(zip(values[:half_size], values[half_size:], strict=True)):
            upper = depth == 0 and i & 16
            if reverse:
                x, y = y, x
            term = times(y, -forward if upper else forward, q, depth % 2 == 0)
            if depth % 2:
                x = fold(x)
            total = (x-q if depth % 2 else x)+term
            u, v = (x-term, -total) if reverse else (total, x-term)
            assert max(abs(u), abs(v)) < R//2
            left.append(v if upper else u)
            right.append(u if upper else v)
        left = visit(left, depth+1, 2*group, exponent//2)
        right = visit(right, depth+1, 2*group+1, exponent//2+n//2)
        result = [0]*len(values)
        for i, (x, y) in enumerate(zip(left, right, strict=True)):
            if depth == 0:
                upper = i & 16
                if upper:
                    x, y = y, x
                sign = -1 if upper and fault != "sign" else 1
                u = times(x+y, scale, q)
                v = times(y-x, sign*scale*w, q)
            else:
                biased = depth % 2 or depth == 6
                total = x+y-(q if biased else 0)
                assert max(abs(total), abs(x-y)) < R//2
                plain = total if depth % 2 else fold(total)
                weight = w if switched else pow(w, -1, q)
                term = times(x-y, weight, q, depth % 2 == 1)
                u, v = (term, plain) if switched else (plain, term)
            result[i], result[i+half_size] = u, v
        return [x % q for x in result] if depth == 0 else result

    return visit(data, 0, 0, n//2)


def controls():
    rng = Random(20261221133)
    correct = bad_parent = bad_sign = 0
    for q, a in zip(FIELDS, FACTORS, strict=True):
        for _ in range(2):
            data = [rng.choice((-q, q, -q+1, q-1, rng.randint(-q, q))) for _ in range(128)]
            ref = [0]*128
            for i, x in enumerate(data):
                for j, y in enumerate(data):
                    ref[(i+j)%128] += x*y if i+j < 128 else -x*y
            expected = [128*a*x % q for x in ref]
            assert square(data, q, a) == expected
            correct += len(data)
            bad_parent += square(data, q, a, "parent") != expected
            bad_sign += square(data, q, a, "sign") != expected
    assert bad_parent == bad_sign == 2*len(FIELDS)
    print("Words, missing depth-five parent and missing root sign detections",
          correct, bad_parent, bad_sign)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable range checks")
    siblings()
    ranges()
    controls()
