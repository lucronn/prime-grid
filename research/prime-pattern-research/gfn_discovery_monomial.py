"""Cost and small-ring checks for signed-shift transforms in a GFN square."""

from fractions import Fraction
from functools import cache
from pathlib import Path
import re


DEPTH = 21
N = 1 << DEPTH
SOURCE = Path(__file__).with_name("gfn_discovery_parity_restart.h").read_text()
FIELDS = tuple(map(int, re.search(r"constexpr I fields\[\] = \{([^}]+)\}", SOURCE)[1].split(",")))


def square(values, wrap, q):
    """Direct polynomial square modulo X^n - wrap."""
    result = [0]*len(values)
    for i, x in enumerate(values):
        for j, y in enumerate(values):
            high, index = divmod(i+j, len(values))
            result[index] += x*y*(wrap if high else 1)
    return [v % q for v in result]


def rotate(row, exponent):
    """Multiply by Z^exponent modulo Z^m + 1, retaining signed words."""
    sign, offset = divmod(exponent, len(row))
    moved = [-x for x in row[len(row)-offset:]] + row[:len(row)-offset]
    return [-x for x in moved] if sign % 2 else moved


def transform(rows, step, q):
    if len(rows) == 1:
        return rows
    left = transform(rows[::2], 2*step, q)
    right = transform(rows[1::2], 2*step, q)
    plus, minus = [], []
    for i, (x, y) in enumerate(zip(left, right, strict=True)):
        z = rotate(y, i*step)
        plus.append([(a+b) % q for a, b in zip(x, z, strict=True)])
        minus.append([(a-b) % q for a, b in zip(x, z, strict=True)])
    return plus+minus


def check_transform(q, length, m, gamma):
    """Test the full and one-sample-pruned transforms before counting costs."""
    wrap = -pow(gamma, m, q) % q
    values = [(i**3+17*i+3) % q for i in range(length*m)]
    expected = square(values, wrap, q)
    rows = [[values[i+j*length]*pow(gamma, j, q) % q for j in range(m)]
            for i in range(length)]
    step = m//length
    samples = transform(rows+[[0]*m]*length, step, q)
    powers = [square(row, -1, q) for row in samples]
    # The coefficient at 2*length-1 vanishes. Its inverse transform
    # identity recovers the final squared sample from all the others.
    missing = [0]*m
    for i, row in enumerate(powers[:-1]):
        shifted = rotate(row, (i+1)*step)
        missing = [(a-b) % q for a, b in zip(missing, shifted, strict=True)]
    assert missing == powers[-1]

    def finish(last):
        raw = transform(powers[:-1]+[last], -step, q)
        result = [None]*(length*m)
        for i in range(length):
            high = rotate(raw[length+i], 1)
            for j, (x, y) in enumerate(zip(raw[i], high, strict=True)):
                scale = pow(2*length*pow(gamma, j, q), -1, q)
                result[i+j*length] = (x+gamma*y)*scale % q
        return result

    assert finish(missing) == expected
    assert finish([0]*m) != expected
    assert square(values, -wrap, q) != expected
    return len(expected)


def check_octet(q, wrap):
    """Three four-term squares using evaluation at zero, one and infinity."""
    data = [(17**i+3) % q for i in range(8)]
    a, b = data[::2], data[1::2]
    u, v = square(a, wrap, q), square(b, wrap, q)
    w = square([x+y for x, y in zip(a, b, strict=True)], wrap, q)
    result = []
    for i in range(4):
        wrapped = v[i-1] if i else wrap*v[-1]
        result.extend(((u[i]+wrapped) % q, (w[i]-u[i]-v[i]) % q))
    assert result == square(data, wrap, q)


def terminal(depth, twisted, mode):
    """One direct terminal per coefficient. Twisted wraps share upper factors."""
    raw = Fraction((1 << depth)+1, 2)
    roots = Fraction(1, 2) if depth and twisted else 0
    if mode == "products":
        return raw+roots
    return raw+3*roots+(raw-1 if mode == "core" else 0)


def shift(depth, width, mode):
    """One padded shift transform, granting free signs, conversion and scaling."""
    length = 1 << width
    assert 1 <= width <= depth//2
    cost, path = best(depth-width, False, mode)
    prune = int(mode in ("fused", "free", "direct"))
    volume = 2-Fraction(prune, length)
    # Forward, inverse, fold in additions per local coefficient.
    overhead = 4*width+3-Fraction(3+prune, length)
    return volume*cost+(0 if mode == "products" else overhead), (f"s{width}", *path)


@cache
def best(depth, twisted, mode):
    """Ordinary layers, further shift stages or a direct terminal."""
    choices = [(terminal(depth, twisted, mode), (f"t{depth}",))]
    if depth:
        cost, path = best(depth-1, True, mode)
        choices.append((cost+(1 if mode == "products" else 5), ("r", *path)))
    choices.extend(shift(depth, width, mode) for width in range(1, depth//2+1))
    return min(choices)


def compare(start, mode):
    """Retain start ordinary layers, then force the first shift stage."""
    depth = DEPTH-start
    costs = []
    for width in range(1, depth//2+1):
        cost, path = shift(depth, width, mode)
        if start and mode == "fused":
            # Charge only the first explicit twist on input. Even grant
            # its existence when the field lacks the necessary root.
            cost += 3*(1-Fraction(1, 1 << (depth-width)))
        if mode == "direct":
            # Directly reconstruct the missing sample at the first stage.
            # Retain one correction per surviving last inverse butterfly.
            cost += 4*(1-Fraction(1, 1 << width))
        costs.append((cost, path))
    cost, path = min(costs)
    layers = 18-start
    current = terminal(3, True, mode)
    current += layers if mode == "products" else 6*layers+int(layers > 0)
    return cost-current, path


def main():
    assert len(FIELDS) == 11 and max(FIELDS) == 1_103_626_241
    assert (max(FIELDS)-1) % (1 << 20) == 1 << 19
    words = 0
    for q in FIELDS:
        assert (q-1) % (1 << 19) == 0
        g = next(i for i in range(2, 128) if pow(i, q//2, q) == q-1)
        gamma = pow(g, (q-1) >> 19, q)
        check_octet(q, gamma)
        for length, m in ((2, 4), (4, 8), (8, 8), (16, 16)):
            for scale in (1, gamma):
                words += check_transform(q, length, m, scale)
    print("11 fields, 88 full and pruned checks, words each, controls", words, 176)
    print("Input words, full padded labels, pruned labels",
          11*N, 22*N, 11*(2*N-2048))
    for mode in ("products", "core", "fused", "free", "direct"):
        rows = [compare(k, mode) for k in range(19)]
        delta, start, path = min((value, k, path) for k, (value, path) in enumerate(rows))
        print(mode, "full replacement delta", float(rows[0][0]), "minimum", float(delta),
              "start", start, "path", *path)
        if mode == "products":
            assert [k for k, (value, _) in enumerate(rows) if value < 0] == [17]
        if mode == "core":
            assert (delta, start) == (Fraction(7, 4), 17)
        if mode == "fused":
            assert (delta, start) == (Fraction(9, 16), 15)
        if mode == "free":
            assert (delta, start) == (Fraction(-33, 16), 15)
        if mode == "direct":
            assert (delta, start) == (Fraction(3, 4), 16)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic checks")
    main()
