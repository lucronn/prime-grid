"""Primitive root alignment in a generalized Fermat family."""
from collections import Counter
from hashlib import sha256
from math import expm1, gcd, log1p
from time import process_time

from flint import arb, ctx, fmpz


def full_screen():
    degree = 1 << 19
    count = 1 << 23
    first = (1 << 314) + 3
    shift = 320
    assert first % 6 == 1 and first + 6*count < 1 << 315
    log10 = arb(10).log()
    for b in (first, first + 6*(count-1)):
        log_n = degree*arb(b << shift).log()/log10
        assert 100_061_946 < log_n and log_n + arb(2)**-100 < 100_061_947
    eligible = [q for q in range(2*degree+1, 1 << 24, 2*degree) if fmpz(q).is_prime()]
    assert eligible == [7_340_033, 13_631_489]
    flags = bytearray(count)
    for index, q in enumerate(eligible):
        # Enumerate exactly the odd powers of one primitive 2D-th root.
        exponent = (q-1)//(2*degree)
        root = next(pow(g, exponent, q) for g in range(2, q)
                    if pow(g, (q-1)//2, q) == q-1)
        assert pow(root, degree, q) == q-1
        stride = root*root % q
        inverse = pow(6 << shift, -1, q)
        offset = (first << shift) % q
        y = root
        hits = 0
        for i in range(degree):
            t = (y-offset)*inverse % q
            if i % 127 == 0:
                assert pow((first+6*t) << shift, degree, q) == q-1
            for pos in range(t, count, q):
                assert not flags[pos] & (1 << index)
                flags[pos] |= 1 << index
                hits += 1
            y = y*stride % q
        assert y == root
        for t in range(0, count, 977):
            assert bool(flags[t] & (1 << index)) == (pow((first+6*t) << shift, degree, q) == q-1)
        print("Prime, first root, positions", q, root, hits)
    histogram = [flags.count(i) for i in range(4)]
    assert histogram == [7_489_382, 576_132, 300_079, 23_015]
    print("Counts by mask, digest", histogram, sha256(flags).hexdigest())
    products = Counter((3+6*t).bit_count() for t, mask in enumerate(flags) if not mask)
    left = sum(products.values())
    print("Squares, minimum, mean, maximum extra products",
          634*degree-1, min(products)*degree,
          round(sum(k*n for k, n in products.items())*degree/left, 2), max(products)*degree)
    p = 1.781072417990198*24/(634*degree)
    print("Rough-survivor rate, independent whole-grid chance", p, -expm1(left*log1p(-p)))
    print("Modeled primes and upper mean false passes with uniform roots", left*p,
          left*(1-p)/degree)


def multiplicity():
    """Count squarefree labels and the corresponding root proposals exactly."""
    counts = Counter()
    for t in range(8192):
        n = (1 << 20) + 16*t + 1
        factors = fmpz(n).factor()
        if all(q % 16 == 1 and e == 1 for q, e in factors):
            counts[len(factors)] += 1
    assert counts == {1: 1178, 2: 184, 3: 7}
    weights = [sum(total*8**((r-1)*power) for r, total in counts.items())
               for power in range(3)]
    print("Eligible labels by distinct factor count, zero/one/two root choices", counts, weights)
    for n, rank in ((17, 1), (17*97, 2), (17*97*113, 3)):
        roots = {x for x in range(n) if pow(x, 8, n) == n-1}
        assert len(roots) == 8**rank
        for x in roots:
            aligned = {pow(x, k, n) for k in range(1, 16, 2)}
            assert len(aligned) == 8 and aligned <= roots


def reduced(poly, degree, shift=0):
    result = [0]*degree
    for j, coeff in poly.items():
        wraps, pos = divmod(j+shift, degree)
        result[pos] += (-1)**wraps * coeff
    return result


def carry_candidates(p, q, s):
    """Absolute nearest-integer quotients of all possible digit differences."""
    unit = 1 << s
    return {(abs(a-sign*b) + unit//2)//unit
            for a in set(p) for b in set(q) for sign in (-1, 1)
            if abs(a-sign*b) % unit != unit//2}


def evaluate(poly, a):
    value = 0
    for coefficient in reversed(poly):
        value = value*a + coefficient
    return value


def small():
    degree = 16
    s, u = 18, 14
    bases = [b for b in range(1 << u, 2 << u) if fmpz(b).is_prime()][:512]
    assert len(bases) == 512
    labels = []
    planted = {}
    independent = 0
    for b in bases:
        a = b << s
        n = a**degree + 1
        prime = bool(fmpz(n).is_prime())
        planted.setdefault(prime, a)
        # The obvious root generator computes the whole proof except its tail.
        y = 3
        for _ in range(degree):
            y = pow(y, b, n)
        for _ in range(s*degree-degree.bit_length()):
            y = y*y % n
        assert y == pow(3, (n-1)//(2*degree), n)
        assert (pow(y, degree, n) == n-1) == prime
        odd = [pow(a, j, n) for j in range(1, 2*degree, 2)]
        assert (y in odd) == prime
        labels.append((b, n, odd, prime))
        # A known proper divisor can supply intentionally conflicting roots.
        f = next((q for q in (97, 193, 257, 353) if n % q == 0), None)
        if f and (n//f) % f:
            g = n//f
            y = (a+(a**3-a)*f*pow(f, -1, g)) % n
            assert pow(y, degree, n) == n-1 and y not in odd
            independent += 1
    assert len(planted) == 2 and independent
    print("Reduced candidates, primes, conflicting CRT roots",
          len(labels), sum(row[3] for row in labels), independent)
    formulas = [({0: 1, j: c}, {0: 1, j: -c})
                for j in range(1, degree) for c in (1, 2, 3, 17, 257, 65537)]
    formulas += [({j: 1, j+3: 2}, {0: 1, 3: 2}) for j in range(1, degree, 2)]
    formulas += [({3: 1, 0: a, 1: -1}, {0: 1}) for a in planted.values()]
    formulas += [({3: 1, 0: 1 << e, 1: -1}, {0: 1}) for e in range(33, 49)]
    totals = Counter()
    for num, den in formulas:
        p, q = reduced(num, degree), reduced(den, degree)
        automatic = any(p == reduced(den, degree, j) for j in range(1, 2*degree, 2))
        height = max(map(abs, p))+max(map(abs, q))
        assert height < 1 << (2*s+u-1)
        kind = "automatic" if automatic else "short" if height < 1 << (s+u) else "wide"
        carries = carry_candidates(p, q, s) - {0}
        totals[kind, "formulas"] += 1
        for b, n, odd, prime in labels:
            a = b << s
            top, bottom = evaluate(p, a) % n, evaluate(q, a) % n
            if gcd(bottom, n) != 1:
                totals[kind, "nonunit"] += 1
                continue
            aligned = any((top-bottom*z) % n == 0 for z in odd)
            root = (pow(top, degree, n)+pow(bottom, degree, n)) % n == 0
            assert not aligned or root
            assert not prime or aligned == root
            if kind != "wide":
                assert aligned == automatic
            if aligned and not automatic:
                assert any(c % b == 0 for c in carries)
            totals[kind, "aligned"] += aligned
            totals[kind, "roots"] += root
    print("Formula counts", dict(totals))
    assert totals["wide", "aligned"] == 2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    small()
    multiplicity()
    full_screen()
    print("CPU seconds", round(process_time()-start, 3))
