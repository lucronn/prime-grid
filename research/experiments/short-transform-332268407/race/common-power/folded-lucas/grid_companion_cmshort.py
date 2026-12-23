"""One-residue 2-isogeny edges for both positive companion parities."""
from collections import Counter
from functools import cache
from math import gcd
from time import process_time

from flint import ctx, fmpz, fmpz_mpoly_ctx, nmod_poly

from grid_proth_companions import hilbert, phi2, trace_norm


def edge_identity():
    """Compare the two descriptions of the entire 2-neighborhood over Z."""
    z, x, u, y = fmpz_mpoly_ctx.get(["z", "x", "u", "y"]).gens()
    for c, shift in ((16, 0), (4, 54)):
        source = (u+c)**3 - (z+shift)*u
        b = (u+c*c)**3 - shift*u*u
        if shift:
            s, t = trace_norm(z)
            left = (x*x-s*x+t).resultant(phi2(x, y), "x")
            a = u*u
            target = (a**4*y*y - y*a*(b**3 + 36*b*b*a - 1916*b*a*a - 50976*a**3)
                      + (b+54*a)*(b+246*a)**3)
            right = source.resultant(target, "u")
            assert right == c**24*left
        else:
            right = source.resultant(y*u*u-b, "u")
            assert right == c**6*phi2(z, y)
        print("Symbolic neighbor identity", c)


def vertex(u, c, n):
    shift = 54 if c == 4 else 0
    return ((u+c)**3 * pow(u, -1, n) - shift) % n


def matches(z, n, d, c, level):
    """Check one j or the unordered 3-isogenous pair against its class polynomial."""
    if c == 16:
        value = 0
        for coefficient in reversed(hilbert(d, level)):
            value = (value*z + coefficient) % n
        return value == 0
    s, t = trace_norm(z)
    if gcd(s*s - 4*t, n) != 1:
        return False
    a = b = 0
    for coefficient in reversed(hilbert(3*d, level)):
        a, b = (coefficient-t*b) % n, (a+s*b) % n
    return a == b == 0


def starting_edge(n, d, c, r):
    return (gcd(r, n) == 1
            and matches(vertex(r, c, n), n, d, c, 0)
            and matches(vertex(c**3*pow(r, -1, n), c, n), n, d, c, 1))


@cache
def seeds(p, d, c):
    """Find initial edges for scaled controls, using only the first two levels."""
    z = nmod_poly([0, 1], p)
    if c == 4:
        s, t = trace_norm(z)
        a, b = 0*z, 0*z
        for coefficient in reversed(hilbert(3*d, 0)):
            a, b = coefficient-t*b, a+s*b
        options = a.gcd(b).roots()
    else:
        options = nmod_poly(hilbert(d, 0), p).roots()
    found = []
    for value, _ in options:
        shift = 54 if c == 4 else 0
        for root, _ in ((z+c)**3 - (int(value)+shift)*z).roots():
            r = int(root)
            if starting_edge(p, d, c, r):
                found.append(r)
    return sorted(found)


def follows(r, s, c, n):
    return (r*(s*s+3*c*s-r)+c**3*s) % n == 0


def skip(r, t, c, n):
    """Check two edges after eliminating the middle parameter s = num/den."""
    num = r*(r-c**3*t) % n
    den = (3*c*r+c**3+r*(t*t+3*c*t)) % n
    return gcd(den, n) == 1 and (num*num-(t*t+3*c*t)*num*den-c**3*t*den*den) % n == 0


def verify_seed(d, T, a, k, seed, hint=0, record=None):
    """Verify a positive companion from one initial edge and an even-case base."""
    if (d < 10 or d % 12 != 10 or not 1 <= a <= 16 or k < 1 or T <= 0
            or T % 3 == 0 or T % (1 << k) or any(e != 1 for _, e in fmpz(d).factor())):
        return False
    n = d*T*T + 3**a
    c = 4 if a % 2 else 16
    if n >= (d*4**k)**2 or not starting_edge(n, d, c, seed):
        return False
    size = (n-1) & (1-n)
    if size > 64 or (size > 2 and not 1 < hint < n):
        return False
    h = (n-1)//size
    unity = pow(hint, h, n) if size > 2 else n-1
    if pow(unity, size//2, n) != n-1:
        return False
    table = {pow(unity, size-2*i, n): pow(unity, i, n) for i in range(size//2)}
    half = c//2
    constant = half*half
    num, den = (seed+constant) % n, 1
    for _ in range(k-1):
        # Compute a square root of num/den with a single power and no inversion.
        product = num*den % n
        power = pow(product, (h-1)//2, n)
        adjust = table.get(product*power*power % n)
        if adjust is None:
            return False
        v = num*power*adjust % n
        square = v*v % n
        if square*den % n != num:
            return False
        if record is not None:
            record.append((square-constant) % n)
        den = (v+half) % n
        num = (square-c*v+constant+constant*den) % n
    # The final edge is implicit. Materialize it only for independent checks.
    if record is not None and k > 1:
        record.append((num*pow(den, -1, n)-constant) % n)
    return True


def successors(r, p, c):
    z = nmod_poly([0, 1], p)
    return [int(s) for s, _ in (r*(z*z+3*c*z-r)+c**3*z).roots()]


def exercise():
    counts = Counter()
    exponents = set()
    for d, k in ((10, 2), (10, 3), (10, 4), (58, 4), (10, 5), (10, 6)):
        for multiplier in (1, 5, 7, 11):
            base = d*(multiplier << k)**2
            for a in range(1, 17):
                n = base + 3**a
                if n >= (d*4**k)**2:
                    continue
                c = 4 if a % 2 else 16
                exponents.add(a)
                if not fmpz(n).is_prime():
                    p = int(fmpz(n).factor()[0][0])
                    assert p <= d*4**k
                    live = seeds(p, d, c)
                    if live:
                        counts[c, "composite with seeds"] += 1
                    for _ in range(k-1):
                        live = [s for r in live for s in successors(r, p, c)]
                    assert not live
                    counts[c, "composite"] += 1
                    continue
                counts[c, "prime"] += 1
                roots = seeds(n, d, c)
                assert roots
                hint = 0
                if c == 16:
                    hint = 2
                    while fmpz(hint).jacobi(n) != -1:
                        hint += 1
                path = []
                assert verify_seed(d, multiplier << k, a, k, roots[0], hint, path)
                assert not verify_seed(d, multiplier << k, a, k, 0, hint)
                assert len(path) == k
                assert all(follows(r, s, c, n) for r, s in zip(path, path[1:]))
                for i, r in enumerate(path, 1):
                    end = vertex(c**3*pow(r, -1, n), c, n)
                    assert matches(end, n, d, c, i)
                    counts[c, "endpoints"] += 1
                for r, s, t in zip(path, path[1:], path[2:]):
                    assert skip(r, t, c, n)
                    options = [v for v in successors(r, n, c) if follows(v, t, c, n)]
                    assert options == [s]
                    counts[c, "skips"] += 1
                if k >= 3 and not counts[c, "two-step controls"]:
                    r = path[0]
                    expected = {t for s in successors(r, n, c) for t in successors(s, n, c)}
                    accepted = {t for t in range(n) if skip(r, t, c, n)}
                    assert accepted == expected and len(accepted) == 4
                    counts[c, "two-step controls"] = n
    assert len(exponents) == 16
    print("By C", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    ctx.threads = 1
    start = process_time()
    edge_identity()
    exercise()
    print("CPU s", round(process_time()-start, 3))
