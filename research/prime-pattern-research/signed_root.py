"""Exhaustive signed-root certificates and small factor-free proposal controls."""

from collections import Counter
from fractions import Fraction
from math import comb, gcd, isqrt, prod
from random import Random

from binary_rank import timed
from character import jacobi
from cubic_lift import cubic, fields, pool
from cubic_pivot import conj, generator, sample, symbol
from cubic_resolvent import norm, product_eis, split_root
from cubic_sign import ONE, mul
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


SEED = 20261216
CAPS = [1, 2, 2, 3, 4, 5, 6, 7]+[8]*12


def factors(n):
    return factor(n, primes_through(isqrt(n)))


def phi_power(p, e):
    return (p-1)*p**(e-1)


def image_count(p, e, d):
    index = gcd(d, p-1)
    return 1+sum(phi_power(p, e-j)//index for j in range(0, e, d))


def signed_grid():
    total = Counter()
    worst = {}
    for n in range(7, 2048, 24):
        fs = factors(n)
        phi = prod(phi_power(p, e) for p, e in fs)
        units = {x for x in range(n) if gcd(x, n) == 1}
        assert len(units) == phi
        prime = fs == [(n, 1)]
        repeated = any(e > 1 for _, e in fs)
        tag = "prime" if prime else "repeated" if repeated else "squarefree"
        if not prime and len(fs) == 1:
            tag = "prime power"
        total[tag] += 1
        total["residues"] += n
        euler = {x for x in units if pow(x, (n-1)//2, n) in (1, n-1)}
        assert len(euler) == 2*prod(gcd((n-1)//2, phi_power(p, e)) for p, e in fs)
        if not prime:
            assert 4*len(euler) <= phi
        for d in (2, 4):
            positive = {pow(x, d, n) for x in range(n)}
            negative = {(-x) % n for x in positive}
            local = [image_count(p, e, d) for p, e in fs]
            overlap = prod(a if (p-1) % (2*d) == 0 else 1
                           for (p, _), a in zip(fs, local))
            assert len(positive) == prod(local) and len(positive & negative) == overlap
            signed = positive | negative
            count = len(signed & units)
            assert count*prod(gcd(d, p-1) for p, _ in fs) == 2*phi
            assert euler == {x for x in units if pow(pow(x, (n+1)//(2*d), n), d, n)
                             in (x, n-x)}
            if prime:
                assert len(signed) == n and euler == units
                continue
            if tag == "prime power":
                assert count == phi
                continue
            assert 2*count <= phi
            if d == 4 and 4*count > phi:
                assert len(fs) == 2 and repeated and all(p % 4 == 3 for p, _ in fs)
                total["fourth-root exceptions"] += 1
            for kind, value in (("units", Fraction(count, phi)), ("all", Fraction(len(signed), n))):
                key = tag, d, kind
                if key not in worst or value > worst[key][0]:
                    worst[key] = value, n
    print("signed census", dict(total), "worst (fraction, first N)", worst)


def twist(n, m, x, y, t):
    u, v = 1-9*t*t, 3*t*(1-t*t)
    return m*pow(1+3*t*t, 3, n) % n, (x*u-3*y*v) % n, (y*u+x*v) % n


def parameter(n, m, x):
    return -64*x*x*pow(27*m, -1, n) % n


def trace_sum(n, c):
    # J(J+3)^2 = 27C/64, so U=J+2 satisfies U^3-3U = 2+27C/64.
    x = (2+27*c*pow(64, -1, n)) % n
    index = (n-3)//4
    out = ONE
    for bit in bin(index)[2:]:
        out = mul(out, out, n, 1, x)
        if bit == "1":
            out = mul(out, (-2, 1, 0), n, 1, x)
    return (3*out[0]+6*out[2])*pow(2*pow(-3, index, n), -1, n) % n


def binomial_sum(n, c):
    # Twice each coefficient is integral, even when index-j is a zero divisor.
    index = (n-3)//4
    ratio = -c*pow(64, -1, n) % n
    total = 2
    for j in range(1, index//3+1):
        coeff = 2*comb(index-j, 2*j)+comb(index-j-1, 2*j-1)
        total += coeff*pow(ratio, j, n)
    return total*pow(2, -1, n) % n


def cleared(n, m, x, y, f, sign):
    if gcd(m*x*y*f, n) != 1:
        return None
    numerator = (-4*x*x*sign*f*f-27*m) % n
    if numerator == 0:
        return "equal"
    if cubic(numerator, 12*x, m, x) % n == 0:
        return "mixed"
    return None


def direct(n, m, x, y, f, sign):
    if any(gcd(a, n) != 1 for a in (m, x, y, f)):
        return None
    c = parameter(n, m, x)
    q = c*sign*f*f*pow(16, -1, n) % n
    if q == 1:
        g = 1
    else:
        if gcd(q-1, n) != 1:
            return None
        g = (c*pow(8*(q-1), -1, n)-1) % n
        if g*g % n != q:
            return None
        root = 27*m*(q-1)*pow(12*x, -1, n) % n
        assert cubic(root, 1, m, x) % n == 0
    assert (4*g*pow(f, -1, n))**2 % n == sign*c % n
    return "equal" if q == 1 else "mixed"


def joint_grid():
    counts = Counter()
    bank = list(fields())
    for n in range(7, 256, 24):
        fs = factors(n)
        prime = fs == [(n, 1)]
        for m, x, y, labels in bank:
            if gcd(m*x*y, n) == 1 and labels[n % m] == 0:
                break
        else:
            counts["no field"] += 1
            continue
        squares = {a*a % n for a in range(n)}
        split = all(labels[p % m] == 0 for p, _ in fs)
        statuses = Counter()
        for t in range(n):
            a, b, h = twist(n, m, x, y, t)
            assert (4*a-b*b-3*h*h) % n == 0
            answers = set()
            for f in range(n):
                for sign in (-1, 1):
                    reply = direct(n, a, b, h, f, sign)
                    assert reply == cleared(n, a, b, h, f, sign)
                    counts["verifications"] += 1
                    if reply:
                        answers.add(reply)
                        counts[reply] += 1
            if gcd(a*b*h, n) != 1:
                assert not answers
                statuses["singular"] += 1
                continue
            c = parameter(n, a, b)
            signed = c in squares or -c % n in squares
            assert ("equal" in answers) == signed
            assert ("mixed" in answers) == (signed and split)
            f = trace_sum(n, c)
            assert f == binomial_sum(n, c)
            status = cleared(n, a, b, h, f, jacobi(c, n))
            if prime:
                assert status
                if (c+8) % n == 0:
                    assert f and status in ("mixed", "equal")
                    counts["C=-8"] += 1
            statuses[status or "failed"] += 1
        if prime:
            assert abs(statuses["mixed"]-3*(n-7)//4) <= 1
        print("joint", n, "field", m, "split", split, dict(statuses))
    print("joint grid", dict(counts))


def pivots():
    return [(ell, split_root(ell), generator(ell, split_root(ell)))
            for ell in primes_through(163) if ell % 3 == 1]


def pivot(n, fixed):
    for ell, w, anchor in fixed:
        code = symbol(n, ell, w)
        if code:
            return anchor, code
    return None


def joint(n, bank, fixed, caps, words, counts):
    anchor, code = pivot(n, fixed)
    for (ell, w, d), cap, row in zip(bank, caps, words):
        label = symbol(n, ell, w)
        if label is None:
            counts["nonunit bank"] += 1
            return False
        if label:
            d = product_eis(d, anchor if label != code else conj(anchor))
        m, x, y = norm(d), 2*d[0]-d[1], d[1]
        for raw in row[:cap]:
            counts["attempts"] += 1
            a, b, h = twist(n, m, x, y, raw % n)
            if gcd(a*b*h, n) != 1:
                counts["singular"] += 1
                return False
            c = parameter(n, a, b)
            f = trace_sum(n, c)
            status = cleared(n, a, b, h, f, jacobi(c, n))
            counts[status or "failed"] += 1
            if not status:
                return False
            if status == "mixed":
                break
        else:
            counts["exhausted"] += 1
            return False
    return True


def scalar(n, exponent, d, words, counts, truncated):
    if truncated:
        exponent >>= exponent.bit_length()//2
    for raw in words:
        counts["attempts"] += 1
        r = raw % n
        if gcd(r, n) != 1:
            counts["nonunit"] += 1
            return False
        w = pow(r, exponent, n)
        if pow(w, d, n) not in (r, n-r):
            counts["failed"] += 1
            return False
    return True


def run_controls(cases, name, keep, setup=0):
    costs = Counter()
    counts = Counter()
    with timed(costs, name):
        kept = [v for v in cases if keep(v, counts)]
        hits = {v for v in kept if prove(*cases[v])}
        assert all(replay(*cases[v]) for v in hits)
    expected = {v for v in cases if factors(v) == [(v, 1)]}
    assert hits == expected.intersection(kept)
    print(name, "kept, hits, misses, ms before setup", len(kept), len(hits),
          sorted(expected-hits), 1000*(costs[name]+setup), dict(counts))


def controls():
    costs = Counter()
    with timed(costs, "pool"):
        cases = pool()
    with timed(costs, "scalar setup"):
        rng = Random(SEED)
        uniform = [rng.getrandbits(164) for _ in range(32)]
    with timed(costs, "joint setup"):
        fixed = pivots()
        bank = sample()[:20]
        rng = Random(SEED)
        words = [[rng.getrandbits(164) for _ in range(8)] for _ in bank]
    run_controls(cases, "uniform", lambda n, counts: True, costs["pool"])
    with timed(costs, "extra"):
        extra = primes_through(997)
    run_controls(cases, "TF997", lambda n, counts: all(n == p or n % p for p in extra),
                 costs["pool"]+costs["extra"])
    for r in (1, 2, None):
        for truncated in (False, True):
            def check(n, counts):
                d = 2**(r or (cases[n][0]-1))
                return scalar(n, (n+1)//(2*d), d, uniform, counts, truncated)
            run_controls(cases, f"signed r={r or 'n-1'} truncated={truncated}", check, costs["pool"])
    for label, caps in (("increasing", CAPS), ("eight", [8]*20)):
        run_controls(cases, label, lambda n, counts: joint(n, bank, fixed, caps, words, counts),
                     costs["pool"])
    print("scalar, joint setup ms", 1000*costs["scalar setup"], 1000*costs["joint setup"])


if __name__ == "__main__":
    signed_grid()
    joint_grid()
    controls()
