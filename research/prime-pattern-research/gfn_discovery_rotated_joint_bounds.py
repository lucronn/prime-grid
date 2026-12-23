"""Signed bounds and arithmetic oracle for an anchored 3+3+2 joint scan."""

from itertools import accumulate, product
from random import Random

from gfn_discovery_rotated_carry import (
    FIXED, K, LIMIT, ORDER, R, RADICES, VARIABLE, fold, mont, root, times,
)
from gfn_skip_layers import layers


def bounds(q):
    """Bound both signed finishes of the two chained octet dots."""
    h = q//2
    wrapped = (LIMIT*q+h*h)//R
    dot = max((i+1)*h*h+(7-i)*h*wrapped for i in range(8))
    # P, N, P+N, 2P and 2P-(P+N) use the same two-dot bound.
    assert 2*h < LIMIT and 2*dot+LIMIT*q < 1 << 63
    raw = (2*dot+LIMIT*q)//R
    assert raw < LIMIT

    # A signed nearest-K fold uses bins -2..2. The rounded high product
    # handles the upper bin without adding K/2 to a near-limit input.
    radius = K//2+2*abs(q-K)
    for j in range(-2, 3):
        lo = max(-LIMIT, j*K-K//2)
        hi = min(LIMIT-1, j*K+K//2-1)
        for x in (lo, hi):
            assert fold(x, q) == x-j*q and abs(x-j*q) <= radius
    assert raw+radius >= LIMIT  # The old one-word running-sum bound fails.
    if q == max(VARIABLE):
        # Even the smallest independent raw bound in this field is too
        # large for a signed sum with a folded K/2-1. This rules out
        # dropping any of the eight initial folds under these bounds.
        smallest = (16*h*h+LIMIT*q)//R
        assert smallest+fold(K//2-1, q) >= LIMIT

    # All tree sums, relative prefixes and final subtractions use at most
    # three folded terms. Each correction multiplier sees two folded totals.
    assert 3*radius < LIMIT
    correction = (LIMIT*q+2*radius*h)//R
    anchored = 2*correction+radius
    assert anchored < LIMIT
    # An ordinary floor product and biased low fold restore the inverse
    # input range [-q/4,5q/4], including after a reversed selector.
    assert max(q-K, 2*(K-q)) < q//4
    assert max(layers(q, True)) < LIMIT
    return raw, radius, correction, anchored, 3*radius


def scan(row, q):
    """Return the folded total, the anchor P3 and all eight P_i-P3."""
    u = [fold(x, q) for x in row]
    # Eight inputs and fan-in three require at least three groups before
    # the total. Anchoring at P3 avoids an additional folded prefix P6.
    a = fold(u[0]+u[1]+u[2], q)
    b = fold(u[3]+u[4]+u[5], q)
    c = fold(u[6]+u[7], q)
    total = fold(a+b+c, q)
    relative = [-a, -u[1]-u[2], -u[2], 0, u[3], u[3]+u[4], b, b+u[6]]
    expected = list(accumulate(row, initial=0))
    assert (total-expected[-1]) % q == 0
    assert all((x+a-y) % q == 0 for x, y in zip(relative, expected[:-1], strict=True))
    return total, a, relative


def compare(left, right, v, q):
    """Compare to separate Montgomery finishes followed by individual division."""
    x, ax, px = scan([mont(a+b, q) for a, b in zip(left, right, strict=True)], q)
    y, ay, py = scan([mont(a-b, q) for a, b in zip(left, right, strict=True)], q)
    plus = v*pow(v-1, -1, q) % q
    minus = v*pow(v+1, -1, q) % q
    da = times(x+y, plus*pow(2, -1, q), q, True)
    db = times(x-y, minus*pow(2, -1, q), q, True)
    low = fold(da+db-ax, q)
    high = fold(da-db-ay, q)
    first, second = plus*sum(left), minus*sum(right)
    pa = pb = 0
    for i in range(8):
        u, w = low-px[i], high-py[i]
        assert max(abs(u), abs(w)) < LIMIT
        # Reconstruct each original child directly from the joined outputs.
        assert ((u+w)*R-2*(first-pa)) % q == 0
        assert ((u-w)*R-2*(second-pb)) % q == 0
        pa += left[i]
        pb += right[i]


def check():
    rng = Random(2026122203)
    cases = pairs = 0
    for fields in (VARIABLE, FIXED):
        limits = [bounds(q) for q in fields]
        print("Fields, raw, radius, correction, anchored, final", len(fields),
              *map(max, zip(*limits, strict=True)))
    for q in VARIABLE:
        raw, radius, *_ = bounds(q)
        for cap in (raw, K//2, K//2-1, 3*K//2, 3*K//2-1):
            for row in product((-cap, cap), repeat=8):
                total, anchor, relative = scan(row, q)
                assert max(abs(total), abs(anchor)) <= radius
                assert max(map(abs, relative)) <= 2*radius
                cases += 1

        # Independent signed dot inputs, including extremes of every row.
        h = q//2
        wrapped = (LIMIT*q+h*h)//R
        dots = [(i+1)*h*h+(7-i)*h*wrapped for i in range(8)]
        omega = root(q, ORDER)
        for radix in RADICES:
            for exponent in (1, 3, 17, ORDER-1):
                v = pow(omega, exponent, q)*pow(radix, -8, q) % q
                for a, b in product((-1, 1), repeat=2):
                    compare([a*d for d in dots], [b*d for d in dots], v, q)
                    pairs += 1
                left, right = [[rng.randint(-d, d) for d in dots] for _ in range(2)]
                compare(left, right, v, q)
                pairs += 1
    print("Signed scan vectors and joined dot pairs", cases, pairs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable joint scan range assertions")
    check()
