"""Dyadic root graph, slope variation and constant leading-pair covers."""

from collections import Counter
from math import comb, isqrt


def valuation(n):
    return (n & -n).bit_length()-1 if n else 10**9


def determinant(a, b):
    return a[0]*b[1]-a[1]*b[0]


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]


def add(a, b, scale=1):
    return a[0]+scale*b[0], a[1]+scale*b[1]


def gauss(modulus, slope):
    a, b = (modulus, 0), (slope, 1)
    while True:
        if dot(a, a) > dot(b, b):
            a, b = b, a
        norm, cross = dot(a, a), dot(a, b)
        if 2*abs(cross) <= norm:
            break
        b = add(b, a, -((2*cross+norm)//(2*norm)))
    assert abs(determinant(a, b)) == modulus
    assert 3*dot(a, a)**2 <= 4*modulus**2
    return a, b


def directions(d, sigma):
    a, b = gauss(d, sigma)
    if a[1] % 2 == 0:
        a, b = b, a
    if b[1] % 2 == 0:
        results = (a, add(a, b), add(a, b, -1))
    else:
        results = (a, b, add(a, b, 2))
    assert abs(determinant(*results[:2])) == d
    assert all(determinant(results[i], results[i-1]) for i in range(3))
    assert all(y % 2 == 1 and (x-sigma*y) % d == 0 for x, y in results)
    return results


def value(x, j):
    return 2*x*x+x+9*j*j-2*j


def slope(x, j, k, modulus):
    ell, b = 9*(4*x+1), 18*j-2
    a, c = 1, 0
    for _ in range(k):
        a, c = a*ell-18*b*c, b*a+ell*c
    return c*pow(a, -1, modulus) % modulus


def linear_minimum(s, h, x, j, target, alpha, beta, complete=False):
    """Search every feasible first coefficient, optionally the entire period."""
    ell, b = 9*(4*x+1), 18*j-2
    c = 9*((target-value(x, j))//s)
    det = ell*(ell**2+18*b*b)
    left = (ell*alpha+18*b*beta)*pow(det, -1, s*s) % (s*s)
    right, rem = divmod((ell*ell-18*b*b)*beta-2*ell*b*alpha, s)
    assert not rem
    right = right*pow(det, -1, s) % s
    assert (left*(ell*ell-18*b*b)-18*s*b*right-alpha) % (s*s) == 0
    assert (left*2*ell*b+s*ell*right-beta) % (s*s) == 0
    q = 2*c*s+b*b
    first = -left*ell*q-right*s*b*ell
    second = -9*(left*b*q+right*s*(b*b+c*s))
    rho = b*pow(4*x+1, -1, s) % s
    center = (-first)//(s*s)
    radius = s//h+2
    if complete:
        radius = s//2+1
    best = None
    for m in range(center-radius, center+radius+1):
        u = first+m*s*s
        v = (second+rho*m*s*s) % (s**3)
        cost = h*(abs(u)+min(v, s**3-v))
        best = cost if best is None else min(cost, best)
    return best


def graph(bits, stats):
    s = 1 << bits
    d = isqrt(s)
    target = (-2*pow(9, -1, s)) % s
    inverse = {value(x, 0) % s: x for x in range(s)}
    roots = [inverse[(target-value(0, j)) % s] for j in range(s)]
    for a in range(d):
        x = roots[a] % d
        inv = pow(4*x+1, -1, d)
        sigma = (2-18*a)*inv % d
        tau = ((target-value(x, a))//d)*inv % d
        vectors = directions(d, sigma)
        for b in range(d):
            j = a+d*b
            assert roots[j] == x+d*((tau+sigma*b) % d)
            stats["root words"] += 1
            stats["lost carry"] += roots[j] != x+d*(sigma*b % d)
        for k in (1, 2, 3):
            r0 = slope(roots[a], a, k, s)
            for dx, dy in (*vectors, add(vectors[0], vectors[0])):
                r1 = slope(roots[a]+d*dx, a+d*dy, k, s)
                for t in (-3, -1, 2, 5):
                    j = (a+t*d*dy) % s
                    assert roots[j] == (roots[a]+t*d*dx) % s
                    assert (slope(roots[j], j, k, s)-r0-t*(r1-r0)) % s == 0
                    stats["line checks"] += 1
                if dy % 2 == 0:
                    stats["nonprimitive"] += valuation(r1-r0) > bits//2+1+valuation(k)
    for k in (1, 2, 3):
        shifts = [1 << i for i in range(bits)]
        slopes = [slope(x, j, k, s) for j, x in enumerate(roots)]
        lam = 1+valuation(k)
        for j, r in enumerate(slopes):
            for delta in shifts:
                assert min(bits, valuation(slopes[(j+delta) % s]-r)) == min(
                    bits, lam+valuation(delta))
                stats["slope changes"] += 1
        if k == 1:
            continue
        c = 1 << (bits-2)
        period = max(1, c >> lam)
        for start in range(period):
            (b, a), _ = gauss(c, slopes[start] % c)
            alpha, beta = a*(s//c), b*(s//c)
            assert alpha or beta
            stats["constant classes"] += 1
            stats["wrong sign"] += (slopes[start]*alpha+beta) % s != 0
            stats["neighbor"] += (slopes[start+1]*alpha-beta) % s != 0
            for j in range(start, s, period):
                assert (slopes[j]*alpha-beta) % s == 0
                stats["pair words"] += 1
                if bits != 12 or k != 2:
                    continue
                top = (abs(alpha)+9*abs(beta))*96**2
                if 10*top >= s*s:
                    continue
                lower = linear_minimum(s, 96, roots[j], j, target, alpha, beta)
                stats["small top"] += 1
                if top*s+lower >= s**3:
                    if not stats["blocked"]:
                        print("blocked j,x,t,alpha,beta,top*S,linear,S^3",
                              j, roots[j], target, alpha, beta, top*s, lower, s**3)
                    stats["blocked"] += 1


def physical():
    r = 166096404
    for k, bits in ((2, 102213180), (3, 97703776)):
        assert bits % 4 == 0
        power = k*(2*bits-r+3)
        gap = bits-power
        loose = power+4*k
        margins = []
        for degree in range(2, 129):
            loss = 2+800*(degree+1)+800*comb(degree+1, 2)
            lower = bits//2-loss
            upper = loose+8+degree*(530-bits//4)
            margins.append(lower-upper)
        assert min(margins) > 0 and bits-loose > 3462+784
        lam = 1+valuation(k)
        c = 2*gap+16
        assert c <= bits and 100*164 < 256**2
        assert 324*2**lam*2 < 2**12
        print("degree, looser gap, min high-degree margin, constant cover bits,",
              "free bits, lower cover exponent", k, bits-loose, min(margins),
              c-lam, bits-c+lam, 2*gap-13-lam)


def witness():
    """Independent quadratic representation in u,v and a complete residue search."""
    s, h, j, x, target = 4096, 96, 769, 21, 910
    alpha, beta = -128, 0
    linear, b = 4*x+1, 18*j-2
    tau, rem = divmod(target-value(x, j), s)
    assert not rem
    a = alpha*pow(9*linear**2+2*b*b, -1, s*s) % (s*s)
    z, rem = divmod(-2*b*a, s)
    assert not rem
    assert (a*(9*linear**2-2*b*b)-2*b*z*s-alpha) % (s*s) == 0
    assert 18*linear*b*a+9*s*linear*z == 0
    first = -a*(18*tau*s+b*b)*linear-z*b*linear*s
    second = -a*(18*tau*s+b*b)*b-z*(b*b*s+9*tau*s*s)
    rho = b*pow(linear, -1, s) % s

    def distance(q):
        return abs((q+s**3//2) % (s**3)-s**3//2)

    best = min(distance(first+m*s*s)+distance(second+m*rho*s*s) for m in range(s))
    assert h*best >= s**3
    assert h*best == linear_minimum(s, h, x, j, target, alpha, beta, complete=True)
    print("complete witness minimum, clipped search", h*best,
          linear_minimum(s, h, x, j, target, alpha, beta))


if __name__ == "__main__":
    stats = Counter()
    for bits in (4, 8, 12):
        graph(bits, stats)
    print(dict(stats))
    assert all(stats[key] for key in (
        "lost carry", "nonprimitive", "neighbor", "wrong sign", "blocked"))
    physical()
    witness()
