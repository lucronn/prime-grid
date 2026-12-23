"""Deterministic balanced digits for the alternative fourth-power layouts."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, prod
from random import Random

from gfn_discovery_rotated_carry import center, divide, shift, solve, square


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
    assert sum((q//2)*nearest(DOT, q) for q in right)+DOT < 1 << 63
    assert max_h < 1 << 31
    assert F(1, 2)+top+max_h/lo <= BOUND
    return level, error, top, max_h


def evaluate(x, radix, modulus):
    result = 0
    for digit in reversed(x):
        result = (result*radix+digit) % modulus
    return result


def replay(radix, left, right, n, rng, stats):
    S, T = prod(left), prod(right)
    fields = left+right
    modulus = radix**n+1
    assert gcd(modulus, S*T) == 1 and gcd(radix, S*T) == 1
    inverse = pow(S, -1, modulus)
    weights = [nearest(DOT, q) for q in right]
    terms = [T//q for q in right]
    tests = [[0]*n, [-1]+[0]*(n-1), [radix//2]*n]
    tests += [[rng.randint(-radix//2, radix//2) for _ in range(n)] for _ in range(6)]
    for digits in tests:
        # Decode a compact image with B*image = S*ordinary.
        value = evaluate(digits, radix, modulus)*radix*inverse % modulus
        for multiplier in (3, 1, 1, 3, 3, 1, 3, 1):
            c = square(digits)
            k = [0]*n
            for q in left:
                cofactor = S//q
                word = pow(cofactor, -1, q)
                column = solve(c, radix, q)
                for i, v in enumerate(column):
                    k[i] += cofactor*center(v*word, q)
            d = divide(c, k, radix, S)
            assert all(2*abs(x) < T for x in d)
            slope = nearest(SCALE*multiplier*T, radix)
            h, predicted = [], []
            for i, exact in enumerate(d):
                prev = (c[i-1]-k[i-1])*(1 if i else -1)
                v = [center((radix*k[i]+prev)*pow(S*term, -1, q), q)
                     for q, term in zip(right, terms, strict=True)]
                dot = sum(x*w for x, w in zip(v, weights, strict=True))
                lift = -nearest(dot, DOT)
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
                        raw = sum((t % q)*x for t,x in zip(terms,v,strict=True))+lift*(T % q)
                    else:
                        index = j-len(left)
                        raw = v[index]*(terms[index] % q)
                    assert (multiplier*raw-radix*h[i]+before[i]-digits[i]) % q == 0
                    stats["residues"] += 1
            value = multiplier*value*value % modulus
            compact = evaluate(digits, radix, modulus)
            assert compact*radix % modulus == S*value % modulus
            stats["wrong scale"] += compact != value
            stats["wrong wrap"] += (2*h[-1]*radix) % modulus != 0
            stats["updates"] += 1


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
    stats = Counter()
    rng = Random(20261223954)
    for i in (0, lo-1):
        for length in (8,16):
            replay(radix(i), left, right, length, rng, stats)
    assert stats["updates"] == 288 and min(stats["wrong scale"], stats["wrong wrap"]) > 0
    print("Deterministic balanced replay", dict(stats))
