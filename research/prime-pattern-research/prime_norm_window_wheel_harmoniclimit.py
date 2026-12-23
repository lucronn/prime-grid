"""Test the sharp continuous strip bound and its scope in the wheel reader."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import acos, cos, pi, prod, sin
from random import Random

from prime_norm_window_wheel_slopebatch import base, interval_upper, price


Q = F(1070313, 1000000)
DELTA = 1-1/Q
IDEAL = 4*DELTA*Q**4 / (18**4*F(81, 4))
CURRENT = F(46, 10**6)
NEXT = 11073093


def chord_checks():
    tested = 0
    for j in range(49):
        u = j/32
        a = 4*u
        width = 2*(1+u)**2 if u <= 1 else 2*a
        half = acos(-min(u, 1))/2
        psi = pi/2-half
        for i in range(33):
            phi = pi*i/128
            middle = pi/2+max(phi, psi)
            left, right = middle-half, middle+half
            values = [a*cos(t-phi)+cos(2*t) for t in (left, right)]
            # Moving the midpoint by pi changes the sign of the linear part.
            alternate = [a*cos(t+pi-phi)+cos(2*t) for t in (left, right)]
            gap = max(abs(values[1]-values[0]), abs(alternate[1]-alternate[0]))
            assert gap >= width-1e-12 and (i or abs(gap-width) < 1e-12)
            tested += 1
    print("chord controls", tested)


def scaled_square(indices, denominator):
    """Choose t approximately. Certify the resulting product by exact integers."""
    positive = [i for i in indices if i]
    if len(positive) < 3:
        if len(positive) < 2:
            return F(0)
        return prod(F(4*i*denominator, (i+denominator)**2)**2 for i in positive)
    squares = [(i/denominator)**2 for i in positive]
    lo, hi = 0, 4*denominator**2
    for _ in range(36):
        t = (lo+hi)/2
        if sum(t*x/(1+t*x) for x in squares) > 2:
            hi = t
        else:
            lo = t
    scale = 1 << 24
    num = round(hi*scale)
    top = 256*denominator**8*prod(scale*denominator**2+num*i*i for i in indices)
    bottom = num*num*scale**2*prod((denominator+i)**4 for i in indices)
    return F(top, bottom)


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**i*x*determinant([r[:i]+r[i+1:] for r in rows[1:]])
               for i, x in enumerate(rows[0]) if x)


def outer_row(rng):
    # Independent rational unit vectors in each harmonic plane.
    def direction():
        m, n = rng.randint(1, 13), rng.randint(-13, 13)
        return F(m*m-n*n, m*m+n*n), F(2*m*n, m*m+n*n)

    u = F(rng.randrange(9), 8)
    x, y = 4*u/(1+u)**2, 1/(1+u)**2
    return [x*a for a in direction()]+[y*b for b in direction()]


def determinant_checks():
    cases = equality = 0
    nearest = 0
    for row in combinations_with_replacement(range(13), 4):
        bound = scaled_square(row, 12)
        assert bound <= 1
        if bound == 1:
            assert row == (0, 0, 12, 12)
            equality += 1
        else:
            nearest = max(nearest, bound)
        cases += 1
    # At u=1 both lengths 1 and 1/4 are possible on the same doubled row.
    assert F(17, 16)**2 > 1
    assert equality == 1 and determinant([[int(i == j) for i in range(5)]
                                           for j in range(5)]) == 1
    rng = Random(321)
    maximum = 0
    for _ in range(96):
        rows = [outer_row(rng)+[rng.choice((-1, 1))*F(1, 16)] for _ in range(5)]
        value = abs(determinant(rows))
        assert value <= F(5, 16)
        maximum = max(maximum, value)
        rows[-1] = [0, 0, 0, 0, 1]
        assert abs(determinant(rows)) <= 1
    print("scaled checks", cases, "ties", equality, "next squared bound", float(nearest),
          "mixed outer and trace max", float(maximum))


def decimal(fraction):
    return D(fraction.numerator)/fraction.denominator


def cap(b, panels, ranks, loss, ideal=True):
    coefficient = decimal(IDEAL if ideal else CURRENT)
    factor = D(1) if ideal else (1+D(2)**-40)/(1-D(2)**-40)
    return (factor*coefficient*panels*(ranks-int(ideal))
            *D(2)**(10*b-110730928)/(32*loss))


def crossing(panels, loss=None, allowance=None):
    def bound(low, high):
        debit = loss if allowance is None else cap(NEXT, panels, low, D(1))/allowance
        return interval_upper(1, panels, True, low, high)+D(2)**-22-debit

    end = min(524287, int(2/((panels+1)*base.LOW)))
    stack = [(1, end)]
    while stack:
        low, high = stack.pop()
        if bound(low, high) < D(".5")-D("1e-18"):
            continue
        if low == high:
            before = bound(low-1, low-1)
            after = bound(low, low)
            assert before < D(".5")-D("1e-18") < D(".5")+D("1e-18") < after
            return low, before, after
        mid = (low+high)//2
        stack.extend(((mid+1, high), (low, mid)))
    return None


def continuous_risk():
    p = F(134041, 10**12)
    assert base.LOW < decimal(p) and 524287*p < F(71, 1000)
    inflation = 1+F(71, 2*929)
    lower_log = 2*sum(F(5, 11)**k/k for k in (1, 3, 5, 7))
    assert lower_log > F(98, 100)
    # g(H-1) >= gH-g. At most 3400 panels even if only wheel units cost time.
    assert 3400*9400 > 366*86400
    limit = IDEAL*(lower_log/(inflation*p)-3400)
    assert limit > 1
    print("ideal coefficient", f"{decimal(IDEAL):.14g}", "log floor", float(lower_log),
          "uniform cap floor", f"{decimal(limit):.12f}")


def calendar():
    for b in range(NEXT-2, NEXT+1):
        print("fixed", b, "ideal, actual allowance",
              *(f"{cap(b, 20, 491714, D(1)/16, ideal):.10f}" for ideal in (True, False)))
    original = []
    for g in range(17, 33):
        for d in range(3, 10):
            risk = D(2)**-d
            result = crossing(g, risk)
            if result:
                h, before, after = result
                original.append((cap(NEXT, g, h, risk), g, h, d, before, after))
    best, g, h, d, before, after = min(original)
    assert best > 1
    print("grid crossings", len(original), "best", g, h, d, f"{before:.12f}", f"{after:.12f}")
    for b in range(NEXT-2, NEXT+1):
        print("grid", b, f"{cap(b, g, h, D(2)**-d):.10f}")
    for g in (20, 32, 64, 128, 256, 512):
        cells = []
        for risk in (D(1)/8, D(1)/4, D(5)/16, D(1)/3):
            result = crossing(g, risk)
            if result:
                h, before, after = result
                cells.append((cap(NEXT, g, h, risk), risk, h, before, after))
        if not cells:
            print("sensitivity", g, "no crossing")
            continue
        best, risk, h, before, after = min(cells)
        room, tape, storage, proof = price(1, g, h, True)
        assert room > 0
        print("sensitivity", g, "crossings", len(cells), "best", h, f"{risk:.8f}",
              f"{before:.12f}", f"{after:.12f}", f"{best:.10f}",
              f"{cap(NEXT, g, h, risk, False):.6f}", f"{room:.6f}", tape, storage,
              f"{proof:.6f}")


def panel_limit():
    for allowance in (D(1), D("1.768")):
        for g in range(1, 129):
            result = crossing(g, allowance=allowance)
            if result:
                h, before, after = result
                least = cap(NEXT, g, h, D(1))/allowance
                assert 0 < least < D(".5")
                print("any risk", allowance, "first", g, h, f"{least:.12f}",
                      f"{before:.12f}", f"{after:.12f}", "check ratio", g/40)
                break
        else:
            raise AssertionError("no ideal crossing through 128 panels")


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 48
        chord_checks()
        determinant_checks()
        continuous_risk()
        calendar()
        panel_limit()
