"""Deterministic balanced digits for the alternative fourth-power layouts."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, gcd, prod
from random import Random

from gfn_discovery_rotated_carry import R, center, divide, mont, shift, solve, square


BOUND = F(505, 1000)
DOT = 1 << 57
FRACTION = 1 << 31
SCALE = 1 << 15


def nearest(x, y):
    return (2*x+y)//(2*y)


def radius(s, lo, hi, left, right):
    """One uniform estimate on all B between the two tested endpoints."""
    n = 1 << s
    S, T = prod(left), prod(right)
    limit = n*(BOUND*hi)**2
    level = (limit/S+F((hi+1)*len(left), 2))/T
    # All coefficient estimates here are rational, including the input quantization.
    assert isinstance(level, F)
    mass = sum(q//2 for q in right)
    error = F(mass, 2*DOT)
    slope = F(3*T, lo)
    top = slope*(error+F(1, FRACTION))+F(1, 4*SCALE)
    max_h = slope*level + top + F(1, 2)
    assert slope*SCALE+1 < 1 << 31
    assert all(nearest(DOT, q) < 1 << 31 for q in right)
    assert 2*sum((q//2)*nearest(DOT, q) for q in right)+DOT < 1 << 63
    assert 2*(1 << 31)*(FRACTION//2)+SCALE*FRACTION < 1 << 63
    assert max_h < 1 << 31
    assert F(1, 2)+top+max_h/lo <= BOUND
    return level, error, top, max_h


def evaluate(x, radix, modulus):
    result = 0
    for digit in reversed(x):
        result = (result*radix+digit) % modulus
    return result


def restore(plain, radix, S, stats):
    """Import ordinary digits as S J^-1 x with two signed carry passes.

    Each pass adds (J-B)h, zero at B modulo B^n+1. The first
    |h| <= S leaves at most B/2+S. Hence the second |h| <= 1+S/B.
    This is a multiword checkpoint operation, outside the square loop.
    """
    assert max(map(abs, plain)) <= radix
    digits = [S*x for x in plain[1:]+[-plain[0]]]
    for step, bound in enumerate((S, 1+S//radix)):
        carry = [nearest(x, radix) for x in digits]
        assert max(map(abs, carry)) <= bound
        digits = [x-radix*h+y for x,h,y in zip(digits, carry, shift(carry), strict=True)]
        assert max(map(abs, digits)) <= radix//2+bound
        if step == 0:
            stats["unsafe after one"] += max(map(abs, digits)) > BOUND*radix
    assert max(map(abs, digits)) <= BOUND*radix
    stats["imports"] += 1
    return digits


def check_import(plain, radix, S, modulus, value, stats):
    digits = restore(plain, radix, S, stats)
    target = S*value % modulus
    assert evaluate(digits, radix, modulus)*radix % modulus == target
    # J^-1 wraps the constant term with a minus sign. Perturbing that
    # sign changes B times the image by -2 S x_0, including at the limits.
    if plain[0]:
        bad = digits.copy()
        bad[-1] += 2*S*plain[0]
        assert evaluate(bad, radix, modulus)*radix % modulus != target
        stats["bad import wrap"] += 1
    if value:
        # Omitting J^-1 sends S x instead. B-1 is a unit for even B.
        assert radix*target % modulus != target
        stats["bad import scale"] += 1
    return digits


def signed_bounds(left, right, max_h):
    """Bound all centered row partial sums and their signed Montgomery corrections."""
    H = ceil(max_h)
    lift = len(right)//2  # |lift| < 1/2 + sum |v_q|/q
    source = sum(p//2 for p in left)
    target = sum(q//2 for q in right)
    peak = corrected = 0
    for q in left+right:
        assert R == 1 << 32 and (q-1)**2 % R == 0
        half = q//2
        if q in left:
            bound = max(half**2, half*(target+lift+2*H))
        else:
            bound = max(half*source, 2*half**2+half, half*(half+2*H))
        # The low word is (2-q) times the input modulo R. Its signed
        # representative contributes at most Rq/2 before shifting.
        total = bound+(R//2)*q
        assert total < min(1 << 63, 3*half*R)
        peak = max(peak, bound)
        corrected = max(corrected, total)
    print("Row and pre-shift signed bounds", peak, corrected)


def fold(raw, q):
    """One correction suffices to center the signed Montgomery image."""
    x = mont(raw, q)
    if x > q//2:
        x -= q
    elif x < -(q//2):
        x += q
    assert abs(x) <= q//2
    return x


def transport(c, radix, left, right, terms):
    """Carry from centered left solve words and right square residues."""
    S = prod(left)
    parts = [S//p for p in left]
    rows = [[] for _ in c]
    for p, part in zip(left, parts, strict=True):
        weight = center(R*pow(part, -1, p), p)
        for row, word in zip(rows, solve(c, radix, p), strict=True):
            row.append(fold(word*weight, p))
    # The full-size k and d only serve as the mathematical oracle.
    k = [sum(u*t for u,t in zip(row, parts, strict=True)) for row in rows]
    d = divide(c, k, radix, S)
    columns = [[] for _ in c]
    for q, term in zip(right, terms, strict=True):
        weight = center(R*pow(S*term, -1, q), q)
        factors = [center(part*R*weight, q) for part in parts]
        sent = [fold(sum(u*t for u,t in zip(row, factors, strict=True)), q) for row in rows]
        incoming = shift([center(x, q)*weight-y for x,y in zip(c, sent, strict=True)])
        for row, x, y in zip(columns, sent, incoming, strict=True):
            row.append(fold(center(radix, q)*x+y, q))
    return d, columns


def replay(radix, left, right, n, tests, stats, *, restart=False):
    S, T = prod(left), prod(right)
    fields = left+right
    modulus = radix**n+1
    assert gcd(modulus, S*T) == 1 and gcd(radix, S*T) == 1
    inverse = pow(S, -1, modulus)
    weights = [nearest(DOT, q) for q in right]
    terms = [T//q for q in right]
    for digits in tests:
        # Decode a compact image with B*image = S*ordinary.
        value = evaluate(digits, radix, modulus)*radix*inverse % modulus
        for multiplier in (3, 1, 1, 3, 3, 1, 3, 1):
            c = square(digits)
            d, columns = transport(c, radix, left, right, terms)
            assert all(2*abs(x) < T for x in d)
            slope = nearest(SCALE*multiplier*T, radix)
            h, predicted = [], []
            for exact, v in zip(d, columns, strict=True):
                dot = sum(x*w for x, w in zip(v, weights, strict=True))
                lift = -nearest(dot, DOT)
                assert abs(lift) <= len(right)//2
                assert exact == sum(x*t for x, t in zip(v, terms, strict=True))+T*lift
                small = (dot+DOT*lift) >> 26
                assert -FRACTION//2 <= small < FRACTION//2
                h.append(nearest(slope*small, SCALE*FRACTION))
                predicted.append((v, lift))
                stats["different rounds"] += h[-1] != nearest(multiplier*exact, radix)
            before = shift(h)
            digits = [multiplier*x-radix*y+b for x,y,b in zip(d,h,before,strict=True)]
            assert max(map(abs,digits)) <= BOUND*radix
            for i, (v, lift) in enumerate(predicted):
                for j, q in enumerate(fields):
                    if j < len(left):
                        raw = sum(center(multiplier*t*R, q)*x for t,x in zip(terms,v,strict=True))
                        raw += lift*center(multiplier*T*R, q)
                    else:
                        index = j-len(left)
                        raw = v[index]*center(multiplier*terms[index]*R, q)
                    raw += center(-radix*R, q)*h[i]+center(R, q)*before[i]
                    assert fold(raw, q) == center(digits[i], q)
                    stats["residues"] += 1
            value = multiplier*value*value % modulus
            compact = evaluate(digits, radix, modulus)
            assert compact*radix % modulus == S*value % modulus
            # Export with |k| <= S/2, hence |plain| <= (B+1)/2 + .505 B/S.
            plain = divide(digits, solve(digits, radix, S), radix, S)
            assert evaluate(plain, radix, modulus) == value
            recovered = check_import(plain, radix, S, modulus, value, stats)
            if restart:
                digits = recovered
            stats["wrong scale"] += compact != value
            stats["wrong wrap"] += (2*h[-1]*radix) % modulus != 0
            stats["updates"] += 1


def endpoints(radix, left, right, n, rng, stats, resumed):
    """Original compact starts plus ordinary states interrupted after each update."""
    tests = [[0]*n, [-1]+[0]*(n-1), [radix//2]*n]
    tests += [[rng.randint(-radix//2, radix//2) for _ in range(n)] for _ in range(6)]
    replay(radix, left, right, n, tests, stats)

    S, modulus = prod(left), radix**n+1
    edge = [0, radix//2, -radix//2, radix-1, 1-radix, radix, -radix]
    starts = [[x]*n for x in edge] + [[radix, -radix]*(n//2)]
    starts += [[x]+[0]*(n-1) for x in (1, 3, radix)]
    images = [check_import(x, radix, S, modulus, evaluate(x, radix, modulus), stats)
              for x in starts]
    replay(radix, left, right, n, images, resumed, restart=True)


def study(live, s, fields):
    right, left = fields[::2], fields[1::2]
    assert len(left) == len(right) == (11 if s == 20 else 3)
    def radix(i):
        z = int(live[i])
        return (2*z*z)**(1 << (22-s))

    def safe(i):
        level, error, *_ = radius(s, radix(0), radix(i), left, right)
        return level+error < F(1, 2)

    lo, hi = 0, len(live)
    while lo < hi:
        mid = (lo+hi)//2
        if safe(mid):
            lo = mid+1
        else:
            hi = mid
    assert (lo == 0 or safe(lo-1)) and (lo == len(live) or not safe(lo))
    print("Deterministic layout, admitted, total, min Q/B²",
          s, lo, len(live), prod(fields)/radix(-1)**2)
    if not lo:
        return
    metrics = radius(s, radix(0), radix(lo-1), left, right)
    print("Last z, load, dot error, output error, h", live[lo-1], *map(float, metrics))
    S = prod(left)
    low = radix(0)
    assert F(1,2)+F(1,low)+F(S,low**2) <= BOUND
    assert F(low+1,2*low)+BOUND/S <= 1
    signed_bounds(left, right, metrics[-1])
    stats, resumed = Counter(), Counter()
    rng = Random(20261223954)
    for i in (0, lo-1):
        for length in (8,16):
            endpoints(radix(i), left, right, length, rng, stats, resumed)
    assert stats["updates"] == 288 and min(stats["wrong scale"], stats["wrong wrap"]) > 0
    assert stats["imports"] == 332 and min(stats["bad import wrap"], stats["bad import scale"]) > 0
    if S > low:
        assert stats["unsafe after one"] > 0
    assert resumed["imports"] == resumed["updates"] == 352
    print("Deterministic balanced replay", dict(stats))
    print("Interrupted after every square", dict(resumed))
