"""Sixth-power existence on the norm-one torus and a slow prime-correct solver."""

from collections import Counter
from fractions import Fraction
from math import gcd
from random import Random

from binary_rank import timed
from character import jacobi
from cubic_lift import pool
from cubic_pivot import conj, sample, symbol
from cubic_pivot_check import ONE, multiply, power, torus
from cubic_resolvent import norm, product_eis
from signed_root import SEED, factors, pivot, pivots, run_controls


def inverse(z, n):
    return z[0], -z[1] % n


def negative(z, n):
    return -z[0] % n, -z[1] % n


def sixth(z, n):
    cube = multiply(multiply(z, z, n), z, n)
    return multiply(cube, cube, n)


def cayley(t, n):
    a = 3*t*t % n
    den = pow(1+a, -1, n)
    return (1-a)*den % n, 2*t*den % n


def adjusted(w, anchor, j, n):
    """Real and imaginary parts of (1+w sqrt(-3))^6 times conjugate(P_j)."""
    v = w*w % n
    u = v*v % n
    r = (1-45*v+135*u-27*u*v) % n
    i = w*(6-60*v+54*u) % n
    if not j:
        return r, i
    a, b = anchor
    return multiply((r, i), (2*a-b, -j*b), n)


def verify(n, anchor, t, j, sign, w):
    if j not in (-1, 0, 1) or sign not in (-1, 1) or gcd(1+3*t*t, n) != 1:
        return False
    r, i = adjusted(w, anchor, j, n)
    return (i-t*r if sign == 1 else r+3*t*i) % n == 0


def images(n):
    values = {}
    for t in range(n):
        if gcd(1+3*t*t, n) == 1:
            values[t] = cayley(t, n)
    assert len(set(values.values())) == len(values)
    return values


def trace_target(d, sign):
    x, y = 2*d[0]-d[1], d[1]
    return x*x if sign == 1 else 3*y*y


def trace_grid(n, anchor, valid, residues, counts):
    reachable = {((u**3-3*u)**2) % n for u in range(n)}
    for t in valid:
        a = 1+t, 2*t
        for adjusted_pivot in ((1, 0), anchor, conj(anchor)):
            d = product_eis(a, adjusted_pivot)
            x, y = 2*d[0]-d[1], d[1]
            m = norm(d)
            regular = gcd(m*x*y, n) == 1
            z = torus(d, n)
            for sign, arg in ((1, z), (-1, negative(z, n))):
                root = arg in residues
                scalar = trace_target(d, sign)*pow(m, -1, n) % n in reachable
                assert not root or scalar
                if regular:
                    assert scalar == root
                    counts["regular trace"] += 1
                elif scalar and not root:
                    if not counts["spurious"]:
                        print("singular false trace n, D, sign", n, d, sign)
                    counts["spurious"] += 1
                else:
                    counts["singular agreement"] += 1


def grid():
    fixed = pivots()
    counts = Counter()
    worst = {}
    examples = {}
    for n in range(7, 2048, 24):
        fs = factors(n)
        choice = pivot(n, fixed)
        if choice is None:
            counts["no pivot"] += 1
            assert len(fs) == 1 and fs[0][1] > 1
            continue
        anchor, _ = choice
        g = torus(anchor, n)
        valid = images(n)
        residues = {sixth(z, n) for z in valid.values()}
        if n <= 255:
            trace_grid(n, anchor, valid, residues, counts)
        passed = set()
        local_sizes = [p-1 if p % 3 == 1 else p+1 for p, _ in fs]
        for j, correction in ((0, ONE), (1, g), (-1, inverse(g, n))):
            if n <= 255:
                pairs = [adjusted(w, anchor, j, n) for w in range(n)]
            for t, z in valid.items():
                y = multiply(z, correction, n)
                for sign, arg in ((1, y), (-1, negative(y, n))):
                    ok = arg in residues
                    local = all(power(arg, size//6, p, Counter()) == ONE
                                for (p, _), size in zip(fs, local_sizes))
                    assert ok == local
                    if n <= 255:
                        # Check every w, including bad poles which must fail.
                        roots = {w for w, (r, i) in enumerate(pairs)
                                 if (i-t*r if sign == 1 else r+3*t*i) % n == 0}
                        assert bool(roots) == ok and roots <= valid.keys()
                        assert all(sixth(valid[w], n) == arg for w in roots)
                        counts["cleared tests"] += n
                    counts["adjustments"] += 1
                    if ok:
                        assert t not in passed
                        passed.add(t)
                        counts["positive" if sign == 1 else "negative"] += 1
        tag = "prime" if fs == [(n, 1)] else "composite"
        counts[tag] += 1
        counts[tag+" passes"] += len(passed)
        counts[tag+" unit arguments"] += len(valid)
        counts["singular arguments"] += n-len(valid)
        if tag == "prime":
            assert len(passed) == len(valid)
            continue
        p, q = fs[0][0], fs[1][0]
        assert 6*p*q*len(passed) <= n*local_sizes[0]*local_sizes[1]
        kind = "repeated" if any(e > 1 for _, e in fs) else "squarefree"
        worst[kind] = max(worst.get(kind, (0, 0)), (Fraction(len(passed), n), n))
        if n <= 255 or n in (847, 1519):
            examples[n] = len(passed), len(valid)
    print("torus census", dict(counts), "worst", worst, "examples", examples)


def prime_solver(n, choice, words, counts, short=False):
    """Compute one large power per argument and one per pivot. Tiny controls only."""
    m = (n-1)//2
    while m % 3 == 0:
        m //= 3
    length = (n-1)//m
    assert n < 2**18
    exponent = pow(6, -1, m)
    anchor, pivot_code = choice
    g = torus(anchor, n)
    base = power(g, exponent, n, counts)
    error = multiply(sixth(base, n), inverse(g, n), n)
    h = negative(multiply(error, error, n), n)
    # At a prime h generates the 2- and 3-primary part. Tabulate only on this grid.
    powers = [ONE]
    for _ in range(1, length):
        powers.append(multiply(powers[-1], h, n))
    logs = {z: i for i, z in enumerate(powers)}
    counts["pivot powers"] += 1
    if len(logs) != length or multiply(powers[-1], h, n) != ONE or error not in logs:
        counts["bad pivot subgroup"] += 1
        return False
    for raw in words:
        counts["attempts"] += 1
        if short:
            ell, orientation, a = raw
            label = symbol(n, ell, orientation)
            if label is None:
                counts["nonunit"] += 1
                return False
            z = torus(a, n)
        else:
            t = raw % n
            if gcd(1+3*t*t, n) != 1:
                counts["singular"] += 1
                return False
            z = cayley(t, n)
        proposal = power(z, exponent, n, counts)
        residual = multiply(sixth(proposal, n), inverse(z, n), n)
        if residual not in logs:
            counts["outside subgroup"] += 1
            return False
        j = next(j for j in (0, 1, -1) if (logs[residual]+j*logs[error]) % 3 == 0)
        code = logs[residual]+j*logs[error]
        sign = -1 if code % 2 else 1
        code += length//2 if sign < 0 else 0
        assert code % 6 == 0
        if j:
            proposal = multiply(proposal, base if j == 1 else inverse(base, n), n)
        result = multiply(proposal, powers[(-code//6) % length], n)
        if short:
            d = product_eis(a, anchor if j == 1 else conj(anchor)) if j else a
            x, y = 2*d[0]-d[1], d[1]
            if gcd(norm(d)*x*y, n) != 1:
                counts["singular"] += 1
                return False
            if (label+j*pivot_code) % 3 or jacobi(norm(d), n) != sign:
                counts["wrong prediction"] += 1
                return False
            u = 2*result[0] % n
            if (norm(d)*(u**3-3*u)**2-trace_target(d, sign)) % n:
                counts["failed trace"] += 1
                return False
            assert sixth(result, n) == (torus(d, n) if sign == 1 else negative(torus(d, n), n))
            counts["positive trace" if sign == 1 else "negative trace"] += 1
            continue
        if result == (n-1, 0):
            result = ONE
        if gcd(1+result[0], n) > 1:
            counts["pole"] += 1
            return False
        w = result[1]*pow(1+result[0], -1, n) % n
        if not verify(n, anchor, t, j, sign, w):
            counts["failed"] += 1
            return False
        counts["verified"] += 1
    return True


def controls():
    costs = Counter()
    with timed(costs, "pool"):
        cases = pool()
    with timed(costs, "setup"):
        fixed = pivots()
        rng = Random(SEED)
        words = [rng.getrandbits(164) for _ in range(13)]
    run_controls(cases, "sixth", lambda n, c: prime_solver(n, pivot(n, fixed), words, c),
                 costs["pool"])
    with timed(costs, "bank"):
        bank = sample()[:13]
    run_controls(cases, "short sixth", lambda n, c: prime_solver(n, pivot(n, fixed), bank, c, True),
                 costs["pool"])
    print("pivot and word setup ms", 1000*costs["setup"])
    print("bank setup ms", 1000*costs["bank"])


if __name__ == "__main__":
    grid()
    controls()
