"""Build raw signed cells whose entire ordinary parity comes from a chosen list."""

from fractions import Fraction as F
from math import factorial, isqrt


def label(k, width, lag, b, t, modulus):
    shift = pow(2, k-width-1, modulus)
    step = 9*pow(2, k-lag-1, modulus)
    return (pow(2, 2*k+3, modulus)-(1+b*shift+t*step)**2) % modulus


def assignments(k, width, lag, kept, offsets):
    # For each nuisance choose a fresh prime with a root avoiding every target.
    origin, stride = 9, 18
    q = len(offsets)
    witnesses = {}
    for t in offsets:
        if t in kept:
            continue
        while True:
            q += 1
            if q % 24 not in (17, 23) or any(q % a == 0 for a in range(2, isqrt(q)+1)):
                continue
            scale = pow(2, k-width-1, q)
            step = 9*pow(2, k-lag-1, q)
            center = pow(2, 2*k+3, q)
            root = next(x for x in range(q) if x*x % q == center)
            for r in (root, -root):
                if all((r+(j-t)*step)**2 % q != center for j in kept):
                    break
            else:
                continue
            break
        base = (r-1-t*step)*pow(scale, -1, q) % q
        value = label(k, width, lag, base, t, q*q)
        assert value % q == 0
        slope = -2*r*scale
        digit = (1-value//q)*pow(slope, -1, q) % q
        desired = base+digit*q
        # Same residue mod q, one other lift has valuation at least two.
        bad = base+q*((-value//q)*pow(slope, -1, q) % q)
        assert desired != bad and label(k, width, lag, bad, t, q*q) == 0
        adjustment = (desired-origin)*pow(stride, -1, q*q) % (q*q)
        origin += adjustment*stride
        stride *= q*q
        witnesses[t] = q
    return origin, stride, witnesses


def direct(k, width, lag, b, offsets, kept, witnesses):
    center = 1 << (2*k+3)
    w = 1+(b << (k-width-1))
    step = 9 << (k-lag-1)
    limit = isqrt(center-1)
    assert list(offsets) == list(range(-((limit+w)//step), (limit-w)//step+1))
    for t in offsets:
        x = w+t*step
        n = center-x*x
        assert n > 0 and x % 36 == w % 36 == 1 and n % 24 == 7
        for depth in range(3):
            assert ((x*x-w*w) % (1 << (k-lag+depth)) == 0) == (t % (1 << depth) == 0)
        if t in kept:
            assert 0 < x < 1 << (k-1)
            assert all(n % q for q in witnesses.values())
        else:
            q = witnesses[t]
            assert n % (q*q) == q and n//q % 3 == 2


def check(k, width, lag, size, free, large=False):
    denom = 1 << (lag+1)
    span = isqrt(8*denom**2)//9
    assert (9*span*128+denom)**2 < 8*(128*denom)**2
    assert (9*(span+1)*128-denom)**2 > 8*(128*denom)**2
    offsets = range(-span, span+1)
    kept = range(size)
    origin, stride, witnesses = assignments(k, width, lag, kept, offsets)
    assert 0 < origin < stride and origin % 18 == 9 and stride % 18 == 0
    assert stride*(1 << free) < 1 << (width-7)
    assert (size-1)*9*128+denom < 64*denom
    for t, q in witnesses.items():
        assert stride % (q*q) == 0 and q % 24 in (17, 23)
        assert label(k, width, lag, origin % (q*q), t, q*q) == q
        assert all(label(k, width, lag, origin % q, j, q) for j in kept)
    if not large:
        for u in (0, 1, 17, (1 << free)-1):
            direct(k, width, lag, origin+stride*u, offsets, kept, witnesses)
    for depth in (1, 2):
        groups = [[t for t in kept if t % (1 << depth) == j] for j in range(1 << depth)]
        assert sorted(t for group in groups for t in group) == list(kept)
    print("Width, lag, offsets, forced, prime range, stride bits, free margin",
          width, lag, len(offsets), len(witnesses), min(witnesses.values()),
          max(witnesses.values()), stride.bit_length(), width-7-free-stride.bit_length())


def simultaneous():
    blocked = {x for x in range(7) for t in range(4)
               if (x+9*pow(128, -1, 7)*t)**2 % 7 == 1}
    assert len(blocked) == 6
    mass = 4*(F(277, 100)-F(2, 7))
    tail = sum(F(4, i) for i in range(9, 17))
    assert mass+tail < 13
    rate = F(1, 7)*F(4, 11)**13-mass**42/factorial(42)
    total = (1 << 2040)*rate-(1 << 1972)
    assert total > 1 << 2000
    print("Surviving residue at seven, density floor, supply exponent",
          set(range(7))-blocked, float(rate), (total.numerator//total.denominator).bit_length()-1)


if __name__ == "__main__":
    check(3*512+9, 512, 4, 2, 32)
    check(3*1024+10, 1024, 5, 3, 32)
    check(166_096_402, 4096, 6, 4, 2040, large=True)
    simultaneous()
    for linear in (0., .001):
        proof = ((332_192_807+7*4096+4)*.0066899224
                 +(332_192_807+19*4096+17)*linear)/86400
        print("Path, proof and replay days", proof, 2*proof)
