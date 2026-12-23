"""Verify periodic Gaussian counts, quartic packing and marginal cost bounds."""

from collections import Counter
from decimal import localcontext
from itertools import combinations_with_replacement, product
from math import fsum, gcd, isqrt, log2, prod

from flint import arb, ctx, fmpz, fq_default_ctx

from gfn_circle_minimum import depth, gaussian_prime
from gfn_single_tag import HEIGHT, LOSS, TARGET, nominal, word
from gfn_theta_strip import costs, direct, progression
from gfn_theta_weights import rank


def rotations(x, factors):
    """One conjugate per point by halving the choices at an odd exponent."""
    anchor = max(p for p, e in factors if e % 2)
    choices = []
    for p, e in factors:
        top = e//2 if p == anchor else e
        if top:
            a, b = gaussian_prime(p, x)
            powers = [(1, 0)]
            for _ in range(top):
                u, v = powers[-1]
                powers.append((a*u-b*v, a*v+b*u))
            choices.append(powers)
    points = {}
    n = x*x+1
    for factors_d in product(*choices):
        a, b = 1, 0
        for c, d in factors_d:
            a, b = a*c-b*d, a*d+b*c
        norm = a*a+b*b
        re, im = a*a-b*b, -2*a*b
        y, z = re+x*im, im-x*re
        assert y % norm == z % norm == 0
        leg = abs(z//norm)
        assert (y//norm)**2 + leg*leg == n and leg not in points
        assert (leg == x) == (b == 0)
        points[leg] = (norm, b)
    assert len(points)*2 == prod(e+1 for _, e in factors)
    del points[x]
    return points


def fold(mask, d):
    total = 0
    for j in range(mask.bit_length()):
        if mask >> j & 1:
            total ^= 1 << (j % d)
    return total


def check_image(x, factors, periods, counts):
    n = x*x+1
    assert n == prod(p**e for p, e in factors)
    assert all(p % 8 == 1 for p, _ in factors)
    points = rotations(x, factors)
    if x <= 64**2:
        assert set(points) == set(direct(x))
        counts["direct"] += 1
    mask = 0
    for leg in points:
        mask ^= 1 << depth(leg)
    counts["rows"] += 1
    counts["interior"] += len(points)
    counts["primes"] += not points
    smallest = min(p for p, _ in factors)
    counts["screened"] += smallest > 32
    counts["screened primes"] += smallest > 32 and not points
    h = depth(x)
    if 6*h-10 < n.bit_length():
        return mask
    counts["height"] += 1
    counts["height screened"] += smallest > 32
    assert bool(mask) == bool(points)
    if not points or len(points) % 2:
        return mask
    counts["odd composites"] += 1
    b = smallest.bit_length()-1
    y = prod(p**(e//2) for p, e in factors)
    v = depth(mask)
    assert 3 <= v and v+1 < h
    for leg, (norm, im) in points.items():
        assert y*y % norm == 0
        u = depth(im)+1
        if norm == y*y:
            assert u == v+1
        else:
            assert y*y//norm >= smallest
        if u == h:
            assert depth(leg) > h
        else:
            assert depth(leg) == min(h, u)
        if norm < y*y:
            counts["proper divisors"] += 1
            assert y*y > 1 << (2*(u-1)+b)
    for d in periods:
        if fold(mask, d) == 0:
            counts["collisions"] += 1
            assert y*y > 1 << (2*min(d+2, h-1)+b)
            high = [leg for leg in points if depth(leg) >= v+d and (depth(leg)-v) % d == 0]
            assert high and all(points[leg][0] < y*y for leg in high)
            if d+3 <= h:
                assert y*y > 1 << (2*(d+2)+b)
    return mask


def census():
    counts = Counter()
    for base in range(4, 513, 2):
        x = base*base
        factors = [(int(p), e) for p, e in fmpz(x*x+1).factor()]
        assert all(fmpz(p).is_prime() for p, _ in factors)
        check_image(x, factors, (2, 3, 5, 7), counts)
    print("Fourth powers", dict(counts))


def further_controls():
    counts = Counter()
    for s in range(5, 10):
        for odd in range(1, 512, 2):
            base = odd << s
            n = base**4+1
            if base <= 512 or n.bit_length() > 12*s-10:
                continue
            counts["eligible"] += 1
            factors = [(int(p), e) for p, e in fmpz(n).factor()]
            if prod(e+1 for _, e in factors) % 4 != 2 or factors[0][0] == n:
                continue
            assert all(fmpz(p).is_prime() for p, _ in factors)
            check_image(base*base, factors, (2, 3, 5, 7), counts)
    assert counts["odd composites"] and counts["proper divisors"]
    print("Additional ambiguities", dict(counts))


def collision(d):
    r = 41
    s = next(a*a+(1 << (2*d+4)) for a in range(1, 256, 2)
             if fmpz(a*a+(1 << (2*d+4))).is_prime())
    seed = ((r, 2), (s, 2))
    start, stride = progression(2, seed)
    for offset in range(4096):
        base = start+offset*stride
        x = base << 32
        q, rem = divmod(x*x+1, r*r*s*s)
        assert rem == 0 and base % 6 == 1
        if q % 8 == 1 and gcd(q, r*s) == 1 and fmpz(q).is_prime():
            assert q > 32
            counts = Counter()
            mask = check_image(x, (*seed, (q, 1)), (d, d+2), counts)
            assert mask == (24 ^ (24 << d))
            assert not fold(mask, d) and fold(mask, d+2) and counts["collisions"] == 1
            print("Collision d, s, D, offset, bits, mask", d, s, base, offset,
                  (x*x+1).bit_length(), hex(mask))
            return
    raise AssertionError("missing constructed collision")


def orbit(c, d):
    values = [c]
    for _ in range(1, d):
        values.append(values[-1]**4)
    assert values[-1]**4 == c
    return values


def packing():
    limit = 8193
    counts = Counter()
    for d in range(2, 10):
        field = fq_default_ctx(2, d, "z")
        if d % 2 == 0:
            assert rank(map(word, orbit(field.gen(), d))) <= d//2
            counts["even controls"] += 1
            continue
        for i in range(1, 1 << d):
            c = field([(i >> j) & 1 for j in range(d)])
            basis = orbit(c, d)
            if rank(map(word, basis)) == d:
                break
        else:
            raise AssertionError("missing normal element")
        assert rank(map(word, orbit(field.one(), d))) == 1
        odd = {i*i for i in range(1, isqrt(limit)+1, 2)}
        series = [field.zero() for _ in range(limit+1)]
        full = [0]*(limit+1)
        for i in range(1, limit+1):
            if i in odd:
                series[i] += c
            if i % 4 == 0:
                series[i] += series[i//4]**4
            counts["quartic terms"] += 1
            assert series[i] == (basis[depth(isqrt(i)) % d] if isqrt(i)**2 == i else field.zero())
            if not series[i].is_zero():
                for square in odd:
                    if square+i <= limit:
                        full[square+i] ^= word(series[i])
        for n in range(1, limit+1, 2):
            expected = 0
            for a in range(2, isqrt(n)+1, 2):
                if isqrt(n-a*a)**2 == n-a*a:
                    expected ^= word(basis[depth(a) % d])
            assert full[n] == expected
            counts["odd coefficients"] += 1
    for d in range(3, 256, 2):
        assert {(2*j) % d for j in range(d)} == set(range(d))
        counts["permutations"] += 1
    print("Packed checks", dict(counts))


def moment_panel():
    step, stop = 1 << 23, 1 << 16
    log_two = arb(2).log()
    cutoffs = range(32, 40)
    mass = arb(0)
    weighted = arb(0)
    excess = {b: arb(0) for b in cutoffs}
    scalars = []
    for k in range(512, stop):
        p = step*k+1
        if not fmpz(p).is_prime():
            continue
        price = arb(p)/(k*(p*p-1))
        width = arb(p).log()/log_two
        mass += price
        weighted += price*width
        for b in cutoffs:
            if p > 1 << b:
                excess[b] += price*(width-b)
        scalars.append((log2(p), 1/(k*p*(1-1/p**2))))
    assert len(scalars) == 5011
    assert abs(weighted-fsum(y*v for y, v in scalars)) < arb("1e-23")
    for b in cutoffs:
        assert abs(excess[b]-fsum(max(0, y-b)*v for y, v in scalars)) < arb("1e-23")
    first = step*stop+1
    tail = arb(first**2)/((first**2-1)*step*(stop-1))
    tail_width = (arb(first).log()+1)/log_two
    for b in cutoffs:
        excess[b] += tail*(tail_width-b)
    return mass+tail, weighted+tail*tail_width, excess


def discrete_checks():
    checked = 0
    for m in range(21, 274, 2):
        for b in range(32, 40):
            k = (m-1)//b
            gap = m-k*b
            for t in range(1, k+3):
                assert t*gap+max(0, m-t*b) >= (k+1)*gap
            if k > 4:
                continue
            for length in range(k+1):
                for widths in combinations_with_replacement(range(64, 81), length):
                    if sum(widths) >= 2*m:
                        assert sum(max(0, w-2*b) for w in widths) >= 2*(k+1-length)*gap
                    checked += 1
    print("Discrete width checks", checked)


def pricing():
    mass, weighted, excess = moment_panel()
    print("Mass, weighted", mass.str(14), weighted.str(14))
    supply = 6_151_504
    previous = arb(supply)*55_532_140/(1 << 64)
    assert supply*mass/2 > previous
    first = {}
    fixed = tuple(costs())
    for d in range(3, 256, 2):
        m = d+18
        linear = weighted/m
        best = linear
        selected = 0
        for b, over in excess.items():
            k = (m-1)//b
            bound = (mass+over/(m-k*b))/(k+1)
            if bound < best:
                best, selected = bound, b
        for name, bound in (("linear", linear), ("best", best)):
            if supply*bound < previous:
                first.setdefault(name, d)
            else:
                assert supply*bound > previous
        if d not in (31, 63, 127, 255) and d != first.get("best"):
            continue
        risk = supply*best
        print("d, best b, linear risk, best risk", d, selected,
              (supply*linear).str(14), risk.str(14))
        for density in ("1", ".99"):
            p = nominal(HEIGHT, 32)*arb(density)
            goal = arb(str(TARGET))+risk
            rows = int(((1-goal).log()/(1-p).log()).ceil().unique_fmpz())
            assert 1-(1-p)**(rows-1) < goal < 1-(1-p)**rows and rows <= supply
            net = 1-(1-p)**rows-risk-arb(str(LOSS))
            print("density, rows, net, slower s/row", density, rows, net.str(14),
                  round((31_557_600-fixed[-1])/rows, 9))
    assert set(first) == {"linear", "best"}
    print("First odd periods", first)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with ctx.workprec(192), localcontext() as context:
        context.prec = 55
        census()
        further_controls()
        collision(3)
        collision(5)
        packing()
        discrete_checks()
        pricing()
