"""Small exact controls for reciprocal quarter shifts and high power residues."""

from collections import Counter
from math import gcd, isqrt
from random import Random

from character import jacobi
from prime_norm_window_wheel_narrowfold import primes_to


R = 166_096_404


def multiply(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def evaluate(a, z):
    value = 0
    for v in reversed(a):
        value = z*value+v
    return value


def reduce_shifts(a, shift, u):
    # Remove negative exponents first. Both reduction rules use f(Z) = 0.
    terms = Counter({i-shift: v for i, v in enumerate(a)})
    for j in range(-shift, 0):
        v = terms.pop(j, 0)
        terms[j+4] -= u*v
        terms[j+8] -= v
    for j in range(len(a)-1-shift, 7, -1):
        v = terms.pop(j, 0)
        terms[j-4] -= u*v
        terms[j-8] -= v
    assert all(0 <= j <= 7 or not v for j, v in terms.items())
    return [terms[i] for i in range(8)]


def bounds():
    for j in range(2, 16):
        q = 1 << j
        rows = []
        for depth in (7*q//4-1, 7*q//8):
            h = (R//4-1-2079-2078*depth)//q-3
            assert 2079+2078*depth+q*(h+3) <= R//4-1
            assert 2079+2078*depth+q*(h+4) > R//4-1
            rows.append(h)
        print("power, ordinary, centered height bits", q, *rows)


def polynomials():
    rng = Random(335)
    stats = Counter()
    for u in (3, 9, 27, 51, 123, 171, 225, 453):
        for case in range(6):
            p = [rng.randint(-9, 9) for _ in range(8)]
            den = [rng.randint(-9, 9) for _ in range(8)]
            if case == 0:
                p = [1]+[0]*7
                den = [0]*7+[1]
            base_num, base_den = rng.choice([(2, 1), (3, 2), (5, 7), (6, 1)])
            a, b = p, den
            for j in range(1, 5):
                a, b = multiply(a, a), multiply(b, b)
                if j < 2:
                    continue
                q = 1 << j
                raw = [base_den*x-base_num*y for x, y in zip(a, b)]
                depth = 7*q//8
                for shift, steps in ((0, 7*q//4-1), (4*depth, depth)):
                    reduced = reduce_shifts(raw, shift, u)
                    height = max(map(abs, p+den))
                    bound = (base_num+base_den)*(8*height)**q*(1+u)**steps
                    norm = sum(map(abs, reduced))
                    assert 0 < norm <= bound
                    stats["reductions"] += 1
                    for bits in (5, 9, 31, 512):
                        z = 1 << bits
                        n = z**8+u*z**4+1
                        value = evaluate(reduced, z)
                        x, y = evaluate(p, z), evaluate(den, z)
                        direct = base_den*pow(x, q, n)-base_num*pow(y, q, n)
                        assert (value*pow(z, shift, n)-direct) % n == 0
                        if 2*bound <= z:
                            assert value and abs(value) < n and direct % n
                            stats["lifted"] += 1
                        if gcd(y, n) == 1:
                            ratio = x*pow(y, -1, n) % n
                            assert (base_den*pow(ratio, q, n)-base_num) % n == (
                                direct*pow(y, -q, n)) % n
                            stats["units"] += 1
                        stats["evaluations"] += 1
    z = 2
    for u in range(3, 28, 6):
        n = z**8+u*z**4+1
        for x in range(2, n):
            b = pow(x, 4, n)
            if gcd(x, n) == 1 and b < 32 and isqrt(b)**2 != b:
                break
        else:
            continue
        break
    assert x**4 != b and gcd(x, n) == 1 and b < 32 and isqrt(b)**2 != b
    print("without height cap", z, u, n, x, b)
    assert reduce_shifts([2**4-16], 0, u) == [0]*8
    print("polynomial checks", dict(stats))


def jacobi_controls():
    primes = primes_to(66000)
    stats = Counter()
    for r in (8, 12, 16):
        l = 1 << r
        for u in range(3, 226, 6):
            n = l*l+u*l+1
            assert isqrt(n) < 66000
            label = all(n % p for p in primes if p*p <= n)
            stats["labels"] += 1
            stats["primes"] += label
            plus = jacobi(pow(2, r, u-2)+1, u-2)
            minus = jacobi(pow(2, r, u+2)-1, u+2)
            if (u+2) % 4 == 3:
                minus = -minus
            assert plus == jacobi(2-u, l+1)
            assert minus == jacobi(2+u, l-1)
            stats["wrong sign"] += minus != jacobi(-2-u, l-1)
            inv = pow(1 << (r//2), -1, n)
            forms = (((l+1)*inv, 2-u, plus), ((l-1)*inv, -2-u, minus),
                     (2*l+u, u*u-4, plus*minus))
            any_pass = False
            for x, b, symbol in forms:
                assert (x*x-b) % n == 0 and jacobi(x, n) == symbol
                if label:
                    assert pow(x, (n-1)//2, n) == symbol % n
                if symbol == -1:
                    assert (pow(b, (n-1)//4, n) == n-1) == label
                    stats["negative signs"] += 1
                    any_pass = True
            stats["eligible"] += any_pass
            stats["eligible primes"] += any_pass and label
            assert pow(9, (n-1)//4, n) == pow(3, (n-1)//2, n)
            assert (pow(9, (n-1)//4, n) == n-1) == label
    print("square roots", dict(stats))


def group_controls():
    for j in range(3, 6):
        q = 1 << j
        for two in (False, True):
            group = {(a, c) for a in range(1, q, 2) for c in range(q)
                     if not two or c % 2 == ((a*a-1)//8) % 2}
            assert len(group) == q*q//(4 if two else 2)
            h = q//2 if two else q
            subgroup = {(a, c) for a, c in group if (a-1) % h == 0}
            assert len(subgroup) == q
            for a, c in group:
                for b, d in group:
                    result = a*b % q, (a*d+c) % q
                    assert result in group
                    if (a, c) in subgroup and (b, d) in subgroup:
                        assert result in subgroup and (a*d+c-b*c-d) % q == 0
            for size in [1 << k for k in range(j+1) if 1 << k <= h]:
                allowed = [a for a in range(1, q, 2) if (a-1) % size == 0]
                assert size*len(allowed) <= q
            print("degree, base two, order, abelian index", q, two, len(group),
                  len(group)//len(subgroup))


if __name__ == "__main__":
    bounds()
    polynomials()
    jacobi_controls()
    group_controls()
