"""Low degree masks, scalar addressing and the cost of deferring a nonlinearity."""

from collections import Counter
from decimal import Decimal as D
from itertools import product
from math import factorial, gcd, isqrt, prod

import prime_norm_window_wheel_caps as caps
import prime_norm_window_wheel_concurrent as joint


MOD = 1 << 20
LENGTH = 1 << 19
SIX = (0, 2, 4, 8, 16, 32)
EIGHT = (0, 2, 4, 6, 8, 12, 16, 24)
TWELVE = tuple(range(2, 25, 2))


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def scale(roots):
    return pow(prod(1-a for a in roots), -1, MOD)


def coefficients(roots):
    coeff = [1]
    for a in roots:
        coeff = [x-a*y for x, y in zip([0]+coeff, coeff+[0])]
    return coeff


def sextic(coeff, x):
    c0, c1, c2, c3, c4, c5, c6 = coeff
    assert c6 == 1
    y = x*x
    quartic = y*(y+c5*x)
    return y*(quartic+c4*y+c3*x)+c2*y+c1*x+c0


def octic(x):
    y = x*x
    q = y*(y-36*x)+374*y-1320*x-304
    linear = 2*y+11304*x
    return (q+linear)*(q-linear)-92416-2572032*x+128440384*y


def circuit_checks():
    c6 = coefficients(SIX)
    c12 = coefficients([j*j for j in range(1, 12, 2)])
    for roots, fun in (
        (SIX, lambda x: sextic(c6, x)),
        (EIGHT, octic),
        (TWELVE, lambda x: sextic(c12, (x-13)**2)),
    ):
        for x in range(-16, 49):
            assert fun(x) == prod(x-a for a in roots)
        assert scale(roots)*fun(1) % MOD == 1
        nodes = tuple(range(0, 24, 2)) if roots == TWELVE else roots
        orders = [sum(valuation(a-b) for b in nodes if b != a) for a in nodes]
        assert max(orders) < 20
        assert all(prod(a-b for b in roots) % MOD == 0 for a in nodes)
        for j, a in enumerate(roots):
            lower = roots[:j]+roots[j+1:]
            assert any(prod(x-b for b in lower) % MOD != 0 for x in nodes)
        print("degree", len(roots), "scale", scale(roots), "orders", orders)
    # Evaluate the symmetric circuit on the full even residue domain.
    universal = 0
    for x in range(0, MOD, 2):
        y = ((x-13)**2) % MOD
        assert not sextic(c12, y) % MOD
        universal += 1
    bad = []
    for j in range(1, 25):
        t = 2**j
        assert not sextic(c6, t) % MOD and not octic(t) % MOD
        assert not octic(3*t) % MOD
        if sextic(c6, 3*t) % MOD:
            bad.append((j, valuation(sextic(c6, 3*t))))
    assert len(bad) == 4 and octic(10) % MOD
    print("even checks", universal, "sixth degree misses", bad,
          "universal slack", 12+valuation(factorial(12)))


def signed():
    limit = 50000
    mixed = 11**4*17*193
    assert mixed % 72 == 17
    count = 0
    for b in range(1, isqrt(mixed//2)+1):
        square = mixed-2*b*b
        count += isqrt(square)**2 == square
    assert count == 10 and octic(count) % MOD
    raw, primitive = Counter(), Counter()
    edge = isqrt(limit)
    for a in range(1, edge+1):
        for b in range(1, isqrt((limit-a*a)//2)+1):
            label = a*a+2*b*b
            raw[label] += 1
            primitive[label] += gcd(a, b) == 1
    stats = Counter()
    for label in range(17, limit+1, 72):
        factors = joint.factor(label)
        all_split = all(p % 8 in (1, 3) for p in factors)
        positive = all(p % 8 in (1, 3) or e % 2 == 0 for p, e in factors.items())
        half = prod(e+1 for e in factors.values())//2
        full = prod(e+1 for p, e in factors.items() if p % 8 in (1, 3))//2
        coprime = sum(label % a == 0 and gcd(a, label//a) == 1 for a in range(1, isqrt(label)+1))
        assert raw[label] == positive*full
        assert primitive[label] == all_split*2**(len(factors)-1)
        assert coprime == 2**(len(factors)-1)
        square_root = prod(p**(e//2) for p, e in factors.items())
        odd = sum(e % 2 for e in factors.values())
        prime = len(factors) == 1 and next(iter(factors.values())) == 1
        for c in (primitive[label], coprime):
            mask = scale(SIX)*prod(c-a for a in SIX) % MOD
            assert mask == (len(factors) == 1)
            stats["primitive"] += 1
        for c in (raw[label], half):
            mask = scale(EIGHT)*octic(c) % MOD
            if prime:
                assert mask == c == 1
            if odd > 1 and sum(e//2 for e in factors.values()) <= 1:
                assert mask == 0
            if c % 2:
                assert odd == 1
            stats["squares"] += square_root > 1
            stats["lost gcd"] += primitive[label] != raw[label]
            stats["cube"] += max(factors.values()) >= 3
            stats["two squares"] += sum(e//2 for e in factors.values()) >= 2
    assert all(stats.values()) and len(stats) == 5
    print("signed", dict(stats))


def pricing():
    pl, pu, dp, ep = joint.BASE[:4]
    pure = (*joint.BASE[:4], *joint.BASE[:4], *joint.BASE[8:])
    x = LENGTH*pl
    loss = LENGTH*(LENGTH-1)*ep
    dev = LENGTH*dp
    rms = (dev+(dev**2+4*x*loss).sqrt())/2
    z = x-loss
    t = LENGTH*pu+dev*rms/z
    for g in (10, 11):
        net = joint.first(g, LENGTH, pure, True)
        independent = z*sum((1-t)**j for j in range(g))-caps.ERRORS-caps.PAD
        assert abs(net-independent) < D("1e-48")
        assert (net > D(".5")) == (g == 11)
        print("clean", g, float(net), "loss", float(loss), "t", float(t))
    y = D(2)**25
    assert joint.density((8,))[1]*(joint.LOG_X/(joint.LOG_X-120*D(2).ln())).sqrt() < D(".000414")
    # One lifted occurrence per squared modulus at any actual slot.
    repeat = caps.N*(D(".000414")*(1/y+D(2)**-160)+D(2)**-60+D(2)**-239)
    double = caps.N*(1/y**2+D(2)**-239)
    print("repeated", float(repeat), float(net-repeat), float(double), float(net-double))
    assert net-repeat > D(".5")
    delta = joint.BASE[8]
    rate = 48/(210*(y-210))+D(2)**-66
    mixed = (1+D(2)**-91)*(pu*rate+delta*(pu*rate).sqrt())
    debit = 11*LENGTH*(LENGTH-1)*mixed+caps.N*(D(2)**-60+D(2)**-239)
    print("plain", float(rate), float(mixed), float(debit), float(net-debit))
    assert net-debit > D(".5")
    for degree in (1, 2, 4, 6, 8, 12):
        bits = min(20, degree+valuation(factorial(degree)))
        words = (20+bits-1)//bits
        assert words*bits >= 20
        worst = 11+words-1
        print("universal", degree, bits, worst, float((caps.YEAR-caps.CHARGED)/worst))
    for length in (1, 2, 7, 16):
        for width in (1, 3, 7, 10, 20):
            chunks = (20+width-1)//width
            for pos in (0, length-1, LENGTH-1):
                target = 2*pos+1
                reply = sum(((target >> (j*width)) % 2**width) << (j*width) for j in range(chunks))
                assert reply//2 == pos and reply % 2 == 1


def linear_checks():
    stats = Counter()
    for q, n, m in ((4, 2, 1), (4, 3, 2), (8, 2, 1), (4, 2, 2)):
        alphabet = (1, *range(0, q, 2))
        patterns = [(v, tuple(i for i, x in enumerate(v) if x == 1))
                    for v in product(alphabet, repeat=n)]
        for columns in product(range(q), repeat=m*n):
            words = {}
            single = {}
            exact = recover = True
            for v, locations in patterns:
                key = tuple(sum(columns[n*j+i]*x for i, x in enumerate(v)) % q for j in range(m))
                value = sum(2*i+1 for i in locations) % q
                exact &= words.setdefault(key, value) == value
                if len(locations) <= 1:
                    recover &= single.setdefault(key, locations) == locations
            assert not exact or m >= n
            assert not recover or 2**m >= n+1
            stats["exact"] += exact
            stats["singleton"] += recover
            stats["strict"] += recover and not exact
            stats["matrices"] += 1
    assert all(stats.values())
    print("linear", dict(stats))


if __name__ == "__main__":
    circuit_checks()
    signed()
    pricing()
    linear_checks()
