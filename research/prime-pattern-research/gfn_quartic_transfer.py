"""Audit the quartic reciprocity rule and an upper bound on its local gain."""

from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import count, product
from math import gcd, prod
from struct import pack

from flint import arb, ctx, fmpz

from prime_norm_window_wheel_quarticrayspin import gauss, mul
from structure import primes_through


STEP = 1 << 24
K = 1 << 55
AXES = tuple(primes_through(31)[1:])


@cache
def symbol(a, b, r):
    """Exponent in the fourth roots of unity for the rational denominator r."""
    assert (a*a+b*b) % r
    if r % 4 == 1:
        t = next(u for u in range(r) if (u*u+1) % r == 0)
        ratio = (a+b*t)*pow(a-b*t, -1, r) % r
        value = pow(ratio, (r-1)//4, r)
        return (1, t, r-1, r-t).index(value)
    value = (1, 0)
    base = (a, b)
    exponent = (r*r-1)//4
    while exponent:
        if exponent % 2:
            value = mul(value, base, r)
        base = mul(base, base, r)
        exponent //= 2
    return ((1, 0), (0, 1), (r-1, 0), (0, r-1)).index(value)


def character_controls():
    units = scalings = 0
    for r in AXES:
        hist = Counter()
        for a, b in product(range(r), repeat=2):
            if (a*a+b*b) % r == 0:
                continue
            j = symbol(a, b, r)
            hist[j] += 1
            for c in range(1, r):
                assert symbol(a*c % r, b*c % r, r) == j
                scalings += 1
        assert len(hist) == 4 and len(set(hist.values())) == 1
        units += sum(hist.values())
    print("Gaussian units and scalings", units, scalings)
    for h in range(4, 10):
        m = 1 << h
        norms = Counter()
        for a, b in product(range(1, m, 2), range(0, m//2, 2)):
            norm = (a*a+b*b) % (2*m)
            assert norm == (a*a+(b+m//2)**2) % (2*m)
            norms[norm] += 1
        assert set(norms) == set(range(1, 2*m, 4))
        assert set(norms.values()) == {m//4}
        assert (norms[1]+norms[m+1])*m == 4*sum(norms.values())
    print("Dyadic rectangular norm checks through", m)


def check_prime(k):
    q = 1+STEP*k
    assert fmpz(q).is_prime()
    a, b = gauss(q)
    assert a % 2 and b % 4 == 0
    if a % 4 != 1:
        a = -a
    root = -a*pow(b, -1, q) % q
    assert (root*root+1) % q == 0
    assert pow(2, (q-1)//4, q) == (1 if b % 8 == 0 else q-1)
    for r in AXES:
        exponent = symbol(a % r, b % r, r)
        assert pow(r, (q-1)//4, q) == pow(root, exponent, q)
    assert (a % 5 == 0) != (b % 5 == 0)
    sign = 1 if b % 5 == 0 else -1
    assert pow(5, (q-1)//4, q) == sign % q
    return a, b, sign


def panels():
    x, y = 5*113**2, 4*113**2
    base = (x*y) << 8
    assert 62750 <= x < 68300 and 49620 <= y < 54009
    assert 3256033567 <= x*y <= 3536515888
    for offset in (100, 142):
        k = K+offset
        q = 1+STEP*k
        a, b, sign = check_prime(k)
        assert sign == -1 and pow(base, (q-1)//4, q) == q-1
        print("Example k, primary pair, sign, target", k, a, b, sign, (-1)**(k//2))
    for start, size in ((4096, 64), (16384, 128)):
        data = []
        tried = 0
        for k in count(K+start, 2):
            q = 1+STEP*k
            if q % 5 not in (1, 4):
                continue
            tried += 1
            if fmpz(q).is_prime():
                a, b, sign = check_prime(k)
                data.append((k, abs(a), b, sign))
            if len(data) == size:
                break
        expected_equal = 0
        pairs = Counter()
        for left, right in zip(data[::2], data[1::2], strict=True):
            same = (left[1] % 5 == 0) == (right[1] % 5 == 0)
            assert same == (left[-1] == right[-1])
            expected_equal += same
            pairs[left[-1], right[-1]] += 1
        digest = sha256(b"".join(pack("<QQQb", *row) for row in data)).hexdigest()
        if size == 64:
            assert digest == "30b419673e99a36434f78eb5b6d11967da3225327b5950e0900d41338425b522"
        print("Size, tried, first, last, signs, matched, pairs", size, tried, data[0][0],
              data[-1][0], dict(Counter(row[-1] for row in data)), expected_equal, dict(pairs))
        print("k, |a|, b, sign digest", digest)


def ideal_controls():
    # A Gaussian ideal has one generator in the quadrant a > 0, b >= 0.
    norms = sorted(a*a+b*b for a in range(1, 12) for b in range(12) if a*a+b*b <= 128)
    harmonic = sum(Fraction(1, n) for n in norms)
    assert len(norms) == 101
    c = 4*(arb(harmonic.numerator)/harmonic.denominator-arb(len(norms))/128)/arb.pi()
    c += 1-arb(128).log()-2*(arb(2)/128).sqrt()
    assert c > arb(".575")
    print("A(128), H(128), lower constant", len(norms), float(harmonic), c)
    for z in (8, 16, 32, 64, 128):
        primes = [2]
        for p in primes_through(z)[1:]:
            if p % 4 == 1:
                primes.extend([p, p])
            elif p*p <= z:
                primes.append(p*p)
        for m in (1, 2, 10, 42):
            # Keep conjugate degree-one ideals distinct even at equal norm.
            ideals = {frozenset(): 1}
            for i, p in enumerate(primes):
                if gcd(p, m) == 1:
                    ideals.update({d | {i}: n*p for d, n in ideals.items() if n*p <= z})
            phi = {d: prod(primes[i]-1 for i in d) for d in ideals}
            total = sum(Fraction(1, n) for n in phi.values())
            density = prod(Fraction(p-1, p) for p in primes if gcd(p, m) > 1)
            assert total >= density*sum(Fraction(1, n) for n in norms if n <= z)
            weights = {}
            for d, n in ideals.items():
                inner = sum(Fraction(1, phi[f]) for f, v in ideals.items()
                            if f.isdisjoint(d) and n*v <= z)
                weights[d] = (-1)**len(d)*n*inner/(phi[d]*total)
            assert weights[frozenset()] == 1 and max(map(abs, weights.values())) == 1
            square = sum(w*v*ideals[d & e]/(ideals[d]*ideals[e])
                         for d, w in weights.items() for e, v in weights.items())
            assert square == 1/total
    print("Exact Gaussian Selberg squares", 20)


def upper_bound():
    h = arb(166596420)
    t = arb(230)
    log2 = arb(2).log()
    early = 2*(arb(64)/54).log()+(arb(173)/32).log()
    slope = 4/log2

    def denominator(bits):
        return bits-110-slope*bits.log()+1/log2

    start, end = denominator(t), denominator(h)
    intercept = t-slope-start
    assert start > 0 and intercept > 0
    main = (end/start).log()/2+slope/(2*intercept)*((t-slope)/start).log()
    endpoint = 1/(2*log2*end)
    assert 6*arb.pi()*arb(5).sqrt() < 43 and 5*arb.pi()/16 < 1
    disk = (log2*(172/t+16/(3*t**3))+172/h**2+16/h**4)/32
    # z <= 4 sqrt(x)/h^2, hence the scaled small-prime tail <= 3*2^(26-t/2)/t^2.
    assert 3*arb(2)**(26-115)/t**2 < arb(2)**-88
    gain = (early+main+endpoint+disk+arb(2)**-88)*(1+arb(2)**-54)
    assert gain < arb("9.278470") and gain.exp() < 10706
    print("BT, integral, endpoint, disk", early, main, endpoint, disk)
    print("Upper log expression and exponential", gain, gain.exp())
    return gain.exp()


def price(multiplier):
    p = arb("1.781072417990198")*79/332192807*multiplier
    error = arb(676)/(K-1)
    year = arb(31557600)
    job = 332192650*arb(".00588782191")
    assert 16*job < year < 17*job

    def joint(n):
        return 1-(1-p)**n+error

    print("Posterior upper, joint error", p, error)
    # Allow arbitrary extra favorable local factors at up to n other primes.
    # Above h=214 their contribution (integral plus endpoint) is at most n/2^190.
    extra = 4*(arb(66)/55).log()-2*(arb(64)/54).log()-(arb(33)/32).log()
    extra += (arb(157)/33).log()
    needed = (arb(1)/(32*p)).log()/(1+arb(2)**-54)
    touched = (needed-extra)*2**190
    assert touched > arb("1.86e55")
    print("Extra mass, needed, necessary additional moduli", extra, needed, touched)
    for name, bound in (("union", lambda n: n*p), ("joint", joint)):
        n = next(n for n in range(1, 1000) if bound(n) >= arb(".5"))
        assert bound(n-1) < arb(".5") <= bound(n)
        print(name, "16 jobs, necessary slots, adjacent, years",
              bound(16), n, bound(n-1), bound(n), n*job/year)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with ctx.workprec(160):
        character_controls()
        panels()
        ideal_controls()
        price(upper_bound())
