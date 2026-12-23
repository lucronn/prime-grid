"""Primitive rough-word counts against a separate signed integer progression sieve."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial, gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step
from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_tree_check import square_roots


def local_checks(prime_list):
    raw = primitive = Fraction(1)
    split = inert = 0
    for p in prime_list:
        roots = Counter(x*x % p for x in range(p))
        plane = sum((12*u*u-8*u*v+3*v*v) % p == 0 for u, v in product(range(p), repeat=2))
        sign = 1 if pow(-10, (p-1)//2, p) == 1 else -1
        size = p*(p+sign)
        poles = roots[8 % p]
        assert poles == 2 and plane == (2*p-1 if sign == 1 else 1)
        raw *= 1-Fraction(poles*plane, size)
        conditional = Fraction(size-poles*plane, size-poles)
        assert conditional == (Fraction(p-2, p+2) if sign == 1 else 1)
        primitive *= conditional
        split += sign == 1
        inert += sign == -1
    print("Prime range, split/inert, raw/conditional survival", prime_list[-1], split, inert,
          float(raw), float(primitive))


def labelled(k, roots):
    height = 2*k+3
    top = isqrt((1 << height)-1)
    remaining = [(1 << height)-x*x for x in range(top+1)]
    support = [[] for _ in range(top+1)]
    for p, root in roots:
        if p > top:
            break
        residue = (root << (k+1)) % p
        for initial in (residue, p-residue):
            if initial % 2 == 0:
                initial += p
            for x in range(initial, top+1, 2*p):
                support[x].append(p)
                assert remaining[x] % p == 0
                while remaining[x] % p == 0:
                    remaining[x] //= p
    for x in range(1, top+1, 2):
        factors = support[x]
        if remaining[x] > 1:
            factors.append(remaining[x])
        n = (1 << height)-x*x
        valid = n % 5 in (2, 3) and all(pow(-10, (p-1)//2, p) == 1 for p in factors)
        count = 1 << (len(factors)-1) if valid else 0
        yield (x if x % 4 == 1 else -x), count, factors[0], len(factors) == 1 and n == factors[0]


def checks(heights, roots):
    stats = Counter()
    primes = [p for p, _ in roots if p <= 127]
    for k in heights:
        observed = Counter()
        targets = Counter()
        direct = Counter()
        for signs in product((-1, 1), repeat=k):
            u, v, z = START
            for e in signs:
                u, v, z = step((u, v, z), e)
            t, a, b = spin((-signs[0],)+signs[1:-1]+(-signs[-1],), False)
            c = gcd(t, b)
            assert z == a and c == gcd(u, v)
            n = (8 << (2*k))-z*z
            hits = [p for p in primes if n % p == 0]
            assert hits == [p for p in primes if (12*u*u-8*u*v+3*v*v) % p == 0]
            stats["words"] += 1
            stats["overlap"] += len(hits) >= 2
            stats["imprimitive"] += c > 1
            for cutoff in (7, 23, 127):
                count = sum(p <= cutoff for p in hits)
                survive = int(c == 1 and count == 0)
                observed[z, cutoff] += survive
                total = sum((-1)**j*comb(count, j) for j in range(min(80, count)+1))
                assert total == int(count == 0)
                stats["skip gcd changes"] += c > 1 and count == 0
                stats["axes only changes"] += c == 1 and count > 0
                stats["first subtraction changes"] += c == 1 and count > 1
                for s in (0, 1, 2):
                    key = signs[k-s:], z % 32, cutoff
                    direct[key] += survive
                    targets[key] += int(gcd(u, v) == 1)*total
        assert direct == targets
        stats["slices times cutoffs"] += len(targets)
        for z, multiplicity, least, prime in labelled(k, roots):
            stats["labels"] += 1
            for cutoff in (7, 23, 127):
                assert observed[z, cutoff] == multiplicity*(least > cutoff)
            stats["rough words"] += observed[z, 127]
            stats["rough positions"] += observed[z, 127] > 0
            stats["prime positions"] += prime and observed[z, 127] > 0
    print("Heights", heights, dict(stats))


def response_phases():
    from quadratic_line_radius_strip_singular_grid_cmspinpanels import address, words

    stats = Counter()
    for d in (2, 3, 4, 5):
        k = d-1
        for j in sorted({1, k}):
            rows = []
            for right in words(j):
                row = []
                for left in words(k):
                    prefix = left+right
                    changed = tuple(bit ^ (i % 2) for i, bit in enumerate(prefix))
                    y = address(prefix+(0, 1), max(3, d))
                    f = (address(changed+(0, 1), 3)-y) % 8
                    row.append((y, f, 4*left[-2]*right[0] if d == 3 else 0))
                rows.append(row)
            for i, high in enumerate(rows):
                for n, low in enumerate(rows[:i]):
                    common = j-(i ^ n).bit_length()
                    flip = 1 << (k-1-common)
                    for a in range(1 << k):
                        if a & flip:
                            continue
                        b = a ^ flip
                        delta, response, extra = (high[a][h]-high[b][h]-low[a][h]+low[b][h]
                                                  for h in range(3))
                        assert delta % (1 << d) == 1 << k
                        modulus = 1 << max(3, d)
                        for phase in range(8):
                            gap = delta*(modulus >> d)+phase*response*(modulus >> 3)
                            if d >= 3:
                                assert gap % modulus == modulus//2
                                stats["high orders"] += 1
                            else:
                                stats["order four failures"] += gap % modulus != modulus//2
                            if d == 3:
                                stats["nonlocal failures"] += (gap+phase*extra) % 8 != 4
    assert stats["order four failures"] and stats["nonlocal failures"]
    print("Added phases", dict(stats))


def direct_control():
    from decimal import Decimal, localcontext

    # Upper bound on the extra log error using the two split residue classes.
    error = 12*Fraction(2072, 1000)/(8192*26*Fraction(6931, 10000))
    lower = 36*Fraction(6931, 10000)
    upper = 42*Fraction(6932, 10000)
    error += (1/lower-1/upper+2/lower**2)/40+Fraction(2, (1 << 26)-2)
    assert error < Fraction(1, 2000)
    assert Fraction(277, 100)**40/factorial(40)+Fraction(1, 1 << 159) < Fraction(1, 10**29)
    scenarios = ((40, 2753536, 404, 7480), (42, 1180672, 942, 7125))
    for bits, width, raw, survival in scenarios:
        floor = Fraction(115273116, 10**9)*26/bits*(1-error)-Fraction(1, 10**29)
        assert floor > Fraction(survival, 100000)
        cap = Fraction(raw, 1000*survival)
        with localcontext() as context:
            context.prec = 45
            failure = 1-Decimal(cap.numerator)/cap.denominator
            trials = int(Decimal("0.5").ln()/failure.ln())+1
        # Exact verification of the half-odds crossing for the ceiling.
        x, y = cap.denominator-cap.numerator, cap.denominator
        assert 2*x**(trials-1) > y**(trials-1) and 2*x**trials < y**trials
        marginal = cap.denominator//(2*cap.numerator)+1
        price = []
        height = 332981295
        for linear in (0, Fraction(1, 1000)):
            seconds = (height+7*width+13)*Fraction(66899224, 10**10)+(height+19*width+38)*linear
            days = seconds*height/(332192847*86400)
            annual = int(290/days)-1
            budget = (75+(trials+1)*days)*4/1461
            price.append((float(budget), annual, float(annual*cap)))
        print("TF, survivor ceiling, independent/marginal trials, years/annual/cap",
              bits, float(cap), trials, marginal, price)


def production():
    k = 166490646
    assert 119**4 > 2*100**4 and 724 < sum(Fraction(7**i, factorial(i)) for i in range(12))
    assert Fraction(119*7, 100)+Fraction(1, 3) < 9
    assert 9**80*(1 << 140) < factorial(80)
    assert Fraction(1, 2)+Fraction(17, 256) < Fraction(76, 100)**2
    assert 2*76**3 < 100**3 and ((k-128)//17)//3 > 3200000
    for b in (40, 42, 45):
        cutoff = 80*b
        total = 288+cutoff+(cutoff+80)//2+2
        margin = (k-128-3*(k//3-5000))//2
        assert total-margin <= -1700
        print("Trial bits, exponent of summed error upper bound", b, total-margin)


if __name__ == "__main__":
    roots = square_roots(isqrt(8 << 26))
    for bound in (47, 127):
        local_checks([p for p, _ in roots if p <= bound])
    checks((5, 6, 7, 8, 9), roots)
    checks((10, 11, 12, 13), roots)
    response_phases()
    production()
    direct_control()
