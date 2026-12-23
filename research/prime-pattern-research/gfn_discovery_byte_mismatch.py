"""Replay bounded, equal-value encodings against the archived d=484 boundary."""

from ast import literal_eval
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path

from gfn_discovery_parity_check import output_limit
from gfn_discovery_parity_kernel import plan


ATTEMPT = "e1ea53607e5147a0981608d419b60df8"
ARCHIVE = Path.home() / "Library/Application Support/eff-prime-search"
SOURCE = ARCHIVE / "short-transform-332268407/race/cuda-gfn-discovery-byte" / ATTEMPT / "source"
TABLE = SOURCE / "gfn_discovery_boundary_tables.h"
TABLE_HASH = "2ee3ef87bc009618af118f72b908afc86d5e548327fc7d4a18c8365bbb738a23"


def load_plan():
    data = TABLE.read_bytes()
    assert sha256(data).hexdigest() == TABLE_HASH
    initializer = data.decode().split("plans[2] = ")[1].split(";")[0]
    return literal_eval(initializer.replace("{", "[").replace("}", "]"))[0]


(D, FIELDS, SCALES, ORDINARY, FACTOR, CORRECTION, PUBLISH, SHIFTED,
 RADIX, BASE_MOD, DIVIDE, FORWARD, REVERSE) = load_plan()
S = prod(FIELDS[:5])
C = D*S


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def center(x, q):
    return (x + q//2) % q - q//2


def encode(e):
    return [center(e*w, q) for w, q in zip(SCALES, FIELDS, strict=True)]


def lift(e):
    words = encode(e)
    terms = [center(x*f, q) for x, f, q in zip(words[:5], FACTOR, FIELDS[:5], strict=True)]
    k = center(dot(terms + [words[5]], CORRECTION), FIELDS[5])
    assert dot(terms, [S//q for q in FIELDS[:5]]) + k*S == e
    slope = ((1 << 28) + sum(t >> 1 for t in terms)) >> 29
    assert abs(k) <= D+2 and abs(k+slope) <= D
    return k+slope, terms + [-slope]


def transition():
    """Bracket an adjacent 241 to 242 carry change without assuming monotonicity."""
    a, b = 241*S, 242*S
    while b-a > 1:
        mid = (a+b)//2
        if lift(mid)[0] == 241:
            a = mid
        else:
            b = mid
    assert (lift(a)[0], lift(a+1)[0]) == (241, 242)
    return a


def level(e, draw):
    """Check both signed redraw thresholds against exact integer division."""
    carry, terms = lift(e)
    k = carry+terms[5]
    terms[5] = 65536*k + draw*D
    lower = upper = 0
    for weights in SHIFTED:
        column = dot(terms, weights)
        lower = (lower+column) >> 30
        upper = (upper+column-65536*D*weights[5]) >> 30
    h = 1 - (lower < 0) - (upper < 0)
    assert h == (65536*e+draw*C)//(65536*C)
    return h


def decode(x, wide, basis, first):
    inverse, reciprocal, low, _, mirror, _ = basis
    terms = [center(w*t, q) for w, t, q in
             zip(wide[first:first+6], inverse, ORDINARY[first:first+6], strict=True)]
    terms.append(-(((1 << 45) + dot(terms, reciprocal)) >> 46))
    assert dot(terms, low) % (2*D) == x % (2*D)
    for j, weights in enumerate(mirror, 6-first):
        assert dot(terms, weights) % ORDINARY[j] == wide[j]
    return terms


def verify(terms, x, incoming, outgoing, digit, *, cold):
    """Replay valid<Cold> and its six radix-2^30 range columns."""
    assert abs(digit) <= C and abs(incoming) <= D and abs(outgoing) <= D
    assert (x-incoming) % D == 0
    assert (x-incoming)//D + S*outgoing == digit
    assert (((x % (2*D)-incoming)//D + outgoing) & 1) == digit % 2
    lower = 1 << 24 if cold else -1
    upper = -lower-1
    edge = -incoming - (outgoing == D)
    for weights, limb in zip(REVERSE[3], RADIX, strict=True):
        column = dot(terms, weights)
        lower = (lower+column+limb) >> 30
        upper = (upper+column-limb) >> 30
        edge = (edge+column) >> 30
    assert lower >= 0 and upper < 0
    if cold:
        assert incoming == center(x, D)
    else:
        assert outgoing != D or edge < 0
        assert outgoing != -D or edge >= 0
    for j, raw in enumerate(encode(digit)):
        y = dot(terms, REVERSE[5][j])-incoming+outgoing*BASE_MOD[j]
        assert abs(raw) < FIELDS[j] and (y*SCALES[j]-D*raw) % FIELDS[j] == 0


def value(digits):
    return sum(e*C**i for i, e in enumerate(digits))


def restore(live):
    carries, rows = zip(*(lift(e) for e in live))
    prior = (-carries[-1],) + carries[:-1]
    wide = [D*e-C*h+p for e, h, p in zip(live, carries, prior, strict=True)]
    low = [center(x, D) for x in wide]
    following = low[1:] + [-low[0]]
    cold = []
    for i, x in enumerate(wide):
        assert abs(x) < C
        words = [(dot(rows[i], w)+prior[i]) % q for w, q in zip(PUBLISH, ORDINARY, strict=True)]
        assert words == [x % q for q in ORDINARY]
        front = decode(x, words, FORWARD, 0)
        back = decode(x, words, REVERSE, 6)
        restored = (x-low[i])//D + S*following[i]
        for j, raw in enumerate(encode(restored)):
            y = dot(front, FORWARD[5][j])-low[i]+following[i]*BASE_MOD[j]
            assert center(y*DIVIDE[j]*SCALES[j], FIELDS[j]) == raw
        verify(back, x, prior[i], carries[i], live[i], cold=False)
        verify(back, x, low[i], following[i], restored, cold=True)
        cold.append(restored)
    # The trailing zeros avoid a wrap, so ordinary integer equality suffices.
    assert D*value(live) == value(wide) == D*value(cold)
    return cold, carries


def projection_examples():
    """Change one bounded inverse representative of a sparse square at a midpoint."""
    p = plan()
    assert p.radix == C and [q for q, *_ in p.fields] == FIELDS
    assert [scale for *_, scale in p.fields] == SCALES
    limits = [output_limit(q) for q in FIELDS]
    stats = Counter()
    zero = p.transport([0]*11, 0, stats)
    for multiplier, draw, index in ((1, 12, 2), (3, 4, 0)):
        x = isqrt(S*(65536-draw)//(65536*multiplier))
        assert x % 2 == 0 and draw % 8 == 4
        # The square of (x,0,...) has just one nonzero coefficient.
        coefficients = [x*x, 0, 0, 0]
        target = multiplier*D*x*x
        row = [center(x*x*t*pow(base, -1, q), q) for q, base, t, _ in p.fields]
        other = row.copy()
        other[index] += FIELDS[index] if row[index] < 0 else -FIELDS[index]
        for carry, words in enumerate((row, other)):
            assert all(abs(w) <= bound for w, bound in zip(words, limits, strict=True))
            for w, (q, base, t, _) in zip(words, p.fields, strict=True):
                assert (w*base - t*x*x) % q == 0
            data = [p.transport(words, 0, stats), zero, zero, zero]
            outputs = p.project(data, coefficients, [draw, 4, 4, 4], multiplier, stats)
            digits, bits, image = p.emit(outputs, multiplier, stats)
            assert digits == [target-carry*C, carry, 0, 0]
            assert bits == [0, carry, 0, 0] and value(digits) == target
            for i, digit in enumerate(digits):
                assert [center(plane[i], q) for plane, q in zip(image, FIELDS, strict=True)] == encode(digit)
            assert restore(digits)[0] == [target-C, 1, 0, 0]
        print("Multiplier, draw, plane, pair, bound", multiplier, draw, index,
              row[index], other[index], limits[index])


def main():
    assert D == 484 and S % 2 == 1
    projection_examples()
    a = transition()
    print("Carry transition at a to a+1, a =", a)
    # Use a valid draw and the two adjacent integers bracketing its exact floor.
    draw = 49_156
    j = C*(65536-draw)//65536
    assert draw % 8 == 4 and 65536*j < C*(65536-draw) < 65536*(j+1)
    assert [level(x, draw) for x in (j-C, j+1-C, j, j+1)] == [-1, 0, 0, 1]
    for head in (1, j):
        live = [head, a, 0, 0]
        other = [head-C, a+1, 0, 0]
        left, first = restore(live)
        right, second = restore(other)
        assert left == live and right == [head, a-C, 1, 0]
        assert value(left) == value(right) == head+a*C
        assert encode(live[1]) != encode(other[1]) and live[1] % 2 != other[1] % 2
        assert encode(left[2]) != encode(right[2]) and left[2] % 2 != right[2] % 2
        # Parity grid projection error < .000007683 and |previous h| <= 10,800,829.
        # Only the second pair also fits the stronger internal emission bound.
        margin = Fraction(4, 65536) - Fraction(7683, 10**9)
        internal = max(map(abs, live+other)) <= (1-margin)*C + 10_800_829
        assert internal == (head == j)
        print("Head", head, "export carries", first, second, "equal value, live and cold mismatch")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
