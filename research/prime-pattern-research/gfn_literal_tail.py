"""Literal base-three ancestors and signs at a large dyadic projection."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, lcm, prod

import gmpy2 as g
from flint import fmpz, fmpz_poly

from gfn_cm_base_three import certified, rank
from structure import primes_through


def norm_controls(exponent, limit):
    totals = Counter()
    for power in range(2, limit+1):
        u = 1 << power
        for d in range(1, u//2+1, 2):
            r = prod(int(q) for q, _ in fmpz(d).factor())
            x = 3**(exponent*(u//2)*(d//r))
            polynomial = fmpz_poly.cyclotomic(2*r)
            value = int(polynomial(x))
            assert (pow(3, exponent*u*d//2, value)+1) % value == 0
            if d == 1:
                assert value % 4 == 2 and value//2 % 3 == 2
                totals["pure"] += 1
                continue
            assert value % 2 and abs(int(polynomial[1])) == 1
            k = polynomial.degree()//2
            assert 2**(3*k) < 2*(x-1)
            root = [Fraction(1)]
            for j in range(1, k+1):
                cross = sum(root[i]*root[j-i] for i in range(1, j))
                coefficient = (Fraction(int(polynomial[j]))-cross)/2
                assert coefficient.denominator == 1 << (2*j-j.bit_count())
                root.append(coefficient)
                totals["coefficients"] += 1
            estimate = sum(c*x**(k-i) for i, c in enumerate(root))
            assert estimate.denominator == root[-1].denominator
            assert estimate.numerator//estimate.denominator == isqrt(value)
            assert isqrt(value)**2 < value
            totals["mixed"] += 1
            totals["repeated"] += r != d
    print("Odd exponent, norm controls", exponent, dict(totals))


def quotient_controls():
    for f, prime in ((4, 5), (8, 41), (16, 17)):
        x = 3**(f//2)
        assert fmpz(prime).is_prime() and prime % 3 == 2
        assert (x+1) % prime == 0 and (x+1) % (prime**2)
        quotient = (x**prime+1)//(x+1)
        assert quotient % 3 == 1 and quotient % prime == 0
        assert quotient//prime % 3 == 2 and quotient//prime % prime
    # At the next two steps the old prime occurs exactly once in the new norm.
    assert (3**10+1)//10 == 5*1181 and fmpz(1181).is_prime()
    phi20 = fmpz_poly.cyclotomic(20)
    second = int(phi20(3**1181))//int(phi20(3))
    assert second % 1181 == 0 and second//1181 % 1181 and second//1181 % 3 == 2
    for multiplier in (1, 3, 5, 7, 9, 11):
        y = 3**(5*multiplier)
        assert (y**4-1) % 1181 == 0 and (y**4-1) % 1181**2
    for exponent, multiplicity in ((5, 2), (25, 3)):
        value = 3**(2*exponent)+1
        assert value % 5**multiplicity == 0 and value % 5**(multiplicity+1)
    print("Quotient, primitive, exit and repeated-valuation checks", 3, 2, 6, 2)


def projected_windows():
    f, a = 256, 4
    tally = Counter()
    for w in (1, 5):
        for h in range(1, 1024, 2):
            # λ₂ relative to the generator satisfies m·index = 1 mod F·2^j/A.
            seen = []
            for j in range(1, 11):
                modulus = (f << j)//a
                for k in (-1, 0, 1):
                    m = (k << j)-w*(h % (1 << j))
                    phase = pow(m, -1, modulus)
                    for old_j, old_m, old_phase in seen:
                        if j-old_j > 3:
                            continue
                        overlap = (phase-old_phase) % ((f << old_j)//a) == 0
                        assert overlap == (m == old_m)
                        tally["same" if overlap else "apart"] += 1
                    seen.append((j, m, phase))
    # h=129 and k=0 force agreement mod 128, but not as integers.
    assert pow(-1, -1, 128) == pow(-129, -1, 16384) % 128
    print("Projected window pairs", dict(tally))


def term_roots(f, a, w, n, h, b, c, ell):
    """Formal nonzero roots in X, then rotations multiplying T in the radical model."""
    m = n*c-h*b
    phase = Fraction(ell, a)
    formal = {(Fraction(-c, b), ((i-phase)/b) % 1) for i in range(b)}
    angle = phase+Fraction(b, f*w*n)
    leaves = {((angle+i)/m) % 1 for i in range(abs(m))}
    return formal, leaves


def row_mask(points, labels):
    return sum(1 << labels.setdefault(p, len(labels)) for p in points)


def leaf_controls():
    for w in (1, 5):
        f, a, n, h = 4096, 4, 8, 3
        formal, leaves = {}, {}
        rows, lifted = [], []
        root_sets = {}
        slopes = {}
        normalized = []
        roots = {}
        odd_parts = set()
        for b in range(1, 16):
            if not b % n:
                continue
            for c in range(-2, 9):
                m = n*c-h*b
                if abs(m) > 24:
                    continue
                assert 2*a*15*24 < f*n and 5*24 <= f//2
                for ell in range(a):
                    original, terms = term_roots(f, a, w, n, h, b, c, ell)
                    root_sets[b, c, ell] = original
                    assert len(original) == b and len(terms) == abs(m)
                    projections = {}
                    for t in terms:
                        d, rem = divmod(t.denominator, f*n)
                        assert not rem and d % 2 and w*abs(m) % d == 0
                        assert slopes.setdefault(t, Fraction(c, b)) == Fraction(c, b)
                        angle = t*d*n % 1
                        assert angle.denominator == f
                        assert projections.setdefault(d, angle) == angle
                    rows.append(row_mask(original, formal))
                    lifted.append(row_mask(terms, leaves))
                    scale = gcd(b, c)
                    v, u = b//scale, c//scale
                    power = v & -v
                    assert (n*u-h*v) % (2*power) == power
                    group = set()
                    for i in range(scale):
                        rho = (Fraction(i, scale)-Fraction(ell, a*scale)) % 1
                        delta = (rho-Fraction(v, f*n*w)) % 1
                        d, remainder = divmod(delta.denominator, f*n//power)
                        assert not remainder and d % 2 and lcm(w, scale) % d == 0
                        odd_parts.add(d)
                        group.add((v, u, rho))
                    normalized.append(row_mask(group, roots))
        assert len(rows) < f//a
        joint = [r | (s << len(formal)) for r, s in zip(rows, lifted, strict=True)]
        merged = [r | (s << len(formal)) for r, s in zip(rows, normalized, strict=True)]
        assert rank(merged) == rank(normalized) == rank(rows)
        print("Normalized roots and odd orders", len(roots), sorted(odd_parts))
        assert rank(joint) == rank(rows) == rank(lifted)
        split = 0
        for (b, c, ell), original in root_sets.items():
            if b % 2 or c % 2 or ell % 2:
                continue
            first = root_sets[b//2, c//2, ell//2]
            second = root_sets[b//2, c//2, (ell+a)//2]
            assert first.isdisjoint(second) and first | second == original
            split += 1
        assert split == len(rows)-rank(joint)
        print("Exact doubling relations", split)
        print("w, terms, formal roots, leaves, common rank",
              w, len(rows), len(formal), len(leaves), rank(rows))
    # When b reaches 1+Fn/A the second observation simply repeats the first.
    left = term_roots(16, 4, 1, 2, 1, 1, 1, 0)
    right = term_roots(16, 4, 1, 2, 1, 9, 5, -1)
    assert left[0].isdisjoint(right[0]) and left[1] == right[1]
    print("Out-of-range collision", left[1])


def signs(p, h, rotation, y, prime_check=False):
    assert h % 16 == 3
    x = g.powmod(3, h//8, p)
    square = x*x % p
    assert square == g.powmod(3, h//4, p)
    assert 3*square*square % p == g.powmod(3, h//2, p)
    assert 3**3*pow(x, 8, p) % p == y
    values = (1-x, 1+x, 1-3*x, 1-3*square, 1-rotation*x*square,
              1-rotation*3**6*pow(x, 15, p))
    assert values[-1]*x % p == (x-rotation*y*y) % p
    outcomes = [int(g.jacobi(v, p)) for v in values]
    assert outcomes[0]*outcomes[1] == g.jacobi(1-square, p)
    if prime_check:
        assert all(g.powmod(v, (p-1)//2, p) == s % p
                   for v, s in zip(values, outcomes, strict=True))
    if 0 in outcomes:
        return None
    return sum(int(s < 0) << j for j, s in enumerate(outcomes))


def higher(p, h, y, w, f, rotation, word):
    x = g.powmod(3, h//8, p)
    generator = g.powmod(y, w*f//8, p)
    roots = {pow(generator, i, p): i for i in range(8)}
    assert len(roots) == 8 and generator*generator % p == rotation
    values = (1-x, 1+x, 1-3*x, 1-rotation*x**3, 1-x*x)
    indices = [roots[g.powmod(v, (p-1)//8, p)] for v in values]
    for j, index in zip((0, 1, 2, 4), indices[:4], strict=True):
        assert index % 2 == (word >> j) & 1
    assert (indices[0]+indices[1]) % 8 == indices[4]
    assert all(pow(rotation, t % 4, p) == pow(v, (p-1)//4, p)
               for t, v in zip(indices, values, strict=True))
    return tuple(indices[:2]), tuple(indices[i] % 4 for i in (0, 2, 3))


def comparisons():
    f, a = 4096, 4
    for w in (1, 5):
        groups = {order: Counter() for order in {1, w}}
        panels = {order: (set(), set()) for order in groups}
        digest = sha256()
        for i in range(500000):
            h = 3+16*i
            p = 1+f*w*h
            if p % 3 != 2 or not g.is_probab_prime(p):
                continue
            y = g.powmod(3, h, p)
            odd = 1 if pow(y, f, p) == 1 else w
            group = groups[odd]
            if group["done"]:
                continue
            rotation = pow(y, w*f//a, p)
            if g.jacobi(1-y, p) != 1 or g.jacobi(1-rotation*y, p) != 1:
                continue
            assert fmpz(p).is_prime() and pow(y, f*odd//2, p) == p-1
            assert pow(rotation, a//2, p) == p-1
            word = signs(p, h, rotation, y, group["regular"] < 3)
            if word is None:
                group["zero"] += 1
                continue
            if not group[word]:
                digest.update(f"{p} {odd} {word}\n".encode("ascii"))
                group["seen"] += 1
                if group["seen"] == 64:
                    group["sign_last"] = i
                    group["sign_count"] = group["regular"]+1
            for seen, cell in zip(panels[odd], higher(p, h, y, w, f, rotation, word), strict=True):
                seen.add(cell)
            group["done"] = group["seen"] == 64 and all(len(s) == 64 for s in panels[odd])
            group[word] += 1
            group["regular"] += 1
            group["last"] = i
            if all(x["done"] for x in groups.values()):
                break
        for odd, group in groups.items():
            print("Comparison W w, last index, regular, zeros, words", w, odd,
                  group["sign_last"], group["sign_count"], group["zero"], group["seen"])
            print("All panels through i, regular, order 8 and 4 counts",
                  group["last"], group["regular"], *map(len, panels[odd]))
        print("Comparison digest", digest.hexdigest())


def actual(e, low, high):
    f, a = 1 << (4*e), 2*e
    trial = prod(q for q in primes_through(65535) if q % a == 1)
    assert 2*a*15*9 < f*8 and 9*high <= f//2
    seen = set()
    tally = Counter()
    digest = sha256()
    for d in range(low+(11-low) % 48, high, 48):
        b = 16*d
        p = g.mpz(b)**e+1
        need_control = tally["controls"] < 32
        if need_control and gcd(trial, int(p)) != 1:
            continue
        possible = g.is_probab_prime(p)
        if not possible and not need_control:
            continue
        parts = fmpz(d).factor()
        if any(power != 1 for _, power in parts):
            continue
        h = d**(e-1)
        y = g.powmod(3, h, p)
        if not possible:
            assert g.powmod(3, (p-1)//2, p) != p-1
            tally["controls"] += 1
            word = signs(p, h, b, y)
            tally["composite_zero"] += word is None
            continue
        assert certified(p, [2, *(int(q) for q, _ in parts)])
        assert pow(y, f*d//2, p) == p-1
        word = signs(p, h, b, y)
        if word is None:
            tally["prime_zero"] += 1
        elif word not in seen:
            assert fmpz(int(p)).is_prime()
            assert word == signs(p, h, b, y, True)
            digest.update(f"{d} {word}\n".encode("ascii"))
            seen.add(word)
        tally["prime"] += 1
        if len(seen) == 64 and not need_control:
            break
    print("Actual E, last d, tally, words, digest", e, d, dict(tally), len(seen), digest.hexdigest())


def parameters():
    # Ratios after cancelling the common powers of F and n.
    a = 1 << 24
    c = (1 << 32)+2
    assert 4*a*c < 1 << 512
    assert (1 << 369)*c <= 1 << 511
    assert 2*a*a*(2*c+1) < 1 << 512
    for margin, weight in ((372, 1), (800, 1 << 369)):
        bound = (1 << 32)+2*weight
        assert (1 << 369)*2*weight <= 1 << (margin-1)
        assert 4*a*weight*bound < 1 << margin
        # Count only requested queries. Allow all odd powers independently.
        assert a*a*(1 << 27)**2*4*weight**2*((1 << 33)+1) < 1 << 1024
    for s in range(4, 11):
        f = s << 23
        assert f-512 > 0 and (39-s)*(1 << 23)-369 > f
    print("Shift-four spans", (4 << 23)-512, (10 << 23)-512)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact arithmetic controls")
    parameters()
    norm_controls(1, 8)
    for exponent in (3, 5, 9, 15):
        norm_controls(exponent, 7)
    quotient_controls()
    projected_windows()
    leaf_controls()
    comparisons()
    actual(8, 570001, 2000001)
    actual(16, 2000001, 5000001)
