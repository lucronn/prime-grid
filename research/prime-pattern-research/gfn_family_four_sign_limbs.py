"""Bound two narrow fixed-point designs for the rotated quadratic projection."""

from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random


Q = (1_091_043_329, 1_092_616_193, 1_095_761_921, 1_099_431_937, 1_102_053_377, 1_103_626_241)
V = prod(Q)
HALF = tuple(q//2 for q in Q)
M = 1 << 18
H_MIN = 833_544_587_590
UPPER = 1_087_000
DESIGNS = ((39, 52, 52), (38, 54, 53))
LABELS = ((928746, 8019), (34626, 646352), (916592, 57287), (81020, 648160),
          (922270, 92227), (130428, 652140), (924480, 102720), (131094, 655470))


def fits(x, bits):
    return -(1 << (bits-1)) <= x < 1 << (bits-1)


def rounded(num, den):
    return (2*num+den)//(2*den)


def split(value, bits):
    """Centered low word, signed high word, and any whole-word correction."""
    high = (value+(1 << (bits-1))) >> bits
    low = value-(high << bits)
    correction = int(high >= 1 << 31)
    signed = high-(correction << 32)
    assert fits(low, bits) and fits(signed, 32)
    assert low+((signed+(correction << 32)) << bits) == value
    return low, signed, correction


def bounds():
    assert all(q % (2*M) == 1 for q in Q)
    small, large = F(1, UPPER**8), F(UPPER**8, H_MIN**8)
    scale = F(3*V, 2*M)
    assert scale*(large+small) < 89
    assert (scale*(large-small))**2 < 2*56**2
    inverse = F(2*UPPER**8, H_MIN**8)
    tail = 3*V*inverse**2/(1-inverse)
    assert tail < F(1, 10**38)
    assert F(995291, 1000000)*M+3 < M
    assert (89+2*56)*M+2 < 2**26
    for level, direct, shifted in DESIGNS:
        error = F(3*M, 2**(level+1))+F(sum(Q), 2**(direct+2))+F(sum(Q), 2**(shifted+1))
        assert error+tail < F(1, 2**19)
        for largest, bits, limit in ((89, 14, M), (56, 13, 2*M)):
            low, high, correction = split(largest << level, bits)
            assert low == 0 and (level == 39 or correction == 0)
            assert (limit-1)*(1 << (bits-1)) < 2**31
            assert abs(high)*(limit-1) < 2**63
        a = [rounded(89 << direct, q) for q in Q]
        b = [rounded(56 << shifted, q) for q in Q]
        assert max(a+b) < 2**31
        local = sum(c*m for c, m in zip(a, HALF, strict=True))
        other = sum(2*c*m for c, m in zip(b, HALF, strict=True))
        total = (local >> (direct-shifted))+1+other+2**shifted
        assert max(local, other, total) < 2**63
        bottom = 2**32+1+(total >> (shifted-level))
        top = 4*M*2**31+1+(bottom >> 13)
        assert max(bottom, top) < 2**63
        print("Level and residue bits, error, dot and join magnitudes",
              level, direct, shifted, f"{float(error+tail):.12g}", local, other, total)


def make_plan(alpha, beta, den, design):
    level, direct, shifted = design
    x = rounded(alpha << level, den)
    y = rounded(beta << level, den)
    local = tuple(-rounded(alpha << direct, den*q) for q in Q)
    other = tuple(-rounded(beta << shifted, den*q) for q in Q)
    return split(x, 14), split(y, 13), local, other, design


def dot(row, words):
    return sum(c*w for c, w in zip(row, words, strict=True))


def project(plan, ell, w_ell, v, w_v, draw):
    """The check forms W before the dot. It commutes with the signed dot."""
    (a, u, p), (b, t, q), local, other, (level, direct, shifted) = plan
    left, right = dot(local, v), dot(other, w_v)
    combined = (left >> (direct-shifted))+right+(draw << (shifted-17))
    assert fits(a*ell, 32) and fits(b*w_ell, 32)
    # Widen the two narrow products separately before adding.
    bottom = a*ell+b*w_ell+(combined >> (shifted-level))
    top = 2*u*ell+t*w_ell+(bottom >> 13)
    assert all(fits(value, 64) for value in (left, right, combined, bottom, top))
    whole = (p*ell << (46-level))+(q*w_ell << (45-level))
    result = whole+(top >> (level-13))

    # One unbounded integer at the finer precision checks all negative floors.
    x = a+((u+(p << 32)) << 14)
    y = b+((t+(q << 32)) << 13)
    fixed = ((x*ell+y*w_ell) << (direct-level))+left+(right << (direct-shifted))
    assert result == (fixed+(draw << (direct-17))) >> direct
    return result, fixed


def boundary():
    count = 0
    for bits in (13, 14):
        for high in (0, 1, 2**31-1, 2**31, 2**31+1):
            for offset in (-1, 0, 1):
                split((high << bits)+(1 << (bits-1))+offset, bits)
    for design in DESIGNS:
        for alpha, beta in ((89, 56), (64, 32), (0, 0)):
            plan = make_plan(alpha, beta, 1, design)
            for i, j, k, l, m in product((-1, 1), repeat=5):
                v = tuple(k*h for h in HALF)
                w_v = tuple(2*l*h for h in HALF)
                project(plan, i*(M-1), j*(2*M-2), v, w_v, 65536+m*65535)
                count += 1
    print("Independent extremal box checks", count)


def encode(d):
    assert 10**6*abs(d) < 995291*V
    v = []
    for q in Q:
        cofactor = V//q
        c = pow((q-1)//M*cofactor, -1, q)
        v.append((d*c+q//2) % q-q//2)
    ell = (M*(d & 1)+sum(v)+M) % (2*M)-M
    assert M*d == ell*V-sum(x*(V//q) for x, q in zip(v, Q, strict=True))
    return ell, v


def examples():
    rng = Random(20261223817)
    limit = (995291*V-1)//10**6
    values = [-limit, -limit+1, -1, 0, 1, limit-1, limit]
    tests = [(i, j, k, 1 if i < 0 else 131071) for i, j, k in product(values, repeat=3)]
    for _ in range(256):
        tests.append((*[rng.randint(-limit, limit) for _ in range(3)], rng.randrange(1, 2**17, 2)))
    lifted = {d: encode(d) for row in tests for d in row[:3]}
    for design in DESIGNS:
        count = changed = edge_count = edge_changed = 0
        for (x, y), factor in product(LABELS, (1, 3)):
            a, b = x, y
            for _ in range(3):
                a, b = a*a+2*b*b, 2*a*b
            den = abs(x*x-2*y*y)**8
            assert den == a*a-2*b*b
            plan = make_plan(factor*a*V, factor*b*V, M*den, design)
            # Force the ideal argument to straddle a floor at a chosen midpoint.
            for draw in (1, 65535, 65537, 131071):
                for crossing in (-1, 0, 1):
                    first = ((crossing << 17)-draw)*den//((factor*a) << 17)
                    for d in (first, first+1):
                        ell, v = encode(d)
                        actual, fixed = project(plan, ell, 0, v, [0]*6, draw)
                        target = factor*a*d
                        assert abs(fixed*den-(target << design[1]))*2**19 < den << design[1]
                        exact = ((target << 17)+draw*den)//(den << 17)
                        assert abs(actual-exact) <= 1
                        edge_count += 1
                        edge_changed += actual != exact
            for d, left, right, draw in tests:
                ell, v = lifted[d]
                u, w = lifted[left]
                t, z = lifted[right]
                for sign in (-1, 1):
                    diff = [sign*(i-j) for i, j in zip(w, z, strict=True)]
                    actual, fixed = project(plan, ell, sign*(u-t), v, diff, draw)
                    target = factor*(a*d+sign*b*(left-right))
                    assert abs(fixed*den-(target << design[1]))*2**19 < den << design[1]
                    exact = ((target << 17)+draw*den)//(den << 17)
                    assert abs(actual-exact) <= 1 and abs(actual) < 2**26
                    changed += actual != exact
                    count += 1
        print("Plan, projections, floors differing from ideal", design, count, changed)
        assert edge_changed > 0
        print("Near-floor probes and differences", edge_count, edge_changed)


def price():
    for w in (1, 2):
        reference = 11*(18*4.5+5.5+3/16+9*w/2)+min(53+106*w, 94+71*w)
        full = 16*w+8*.5
        reduced = 14*w+2+8*.5
        print("Wide price, old reference, full, reduced, maximum percent saved",
              w, reference, full, reduced, 100*(full-reduced)/reference)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with integer checks enabled")
    bounds()
    boundary()
    examples()
    price()
