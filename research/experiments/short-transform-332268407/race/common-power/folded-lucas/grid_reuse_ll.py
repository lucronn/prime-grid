"""Orient the missing LL radicals by a quartic character of Q(sqrt(2))."""
from collections import Counter
from math import gcd, isqrt, prod
from pathlib import Path
import sys
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

ARCHIVE = Path(__file__).resolve().parents[2] / "cofactor"
sys.path.insert(0, str(ARCHIVE))
sys.path.insert(0, str(ARCHIVE / "reuse/refresh-20261217"))
import ll_radicals as ll
from cm_coverage import archive_factors


def times(left, right):
    """Multiply in Z[t], t^2 = 2."""
    a, b = left
    c, d = right
    return a*c + 2*b*d, a*d + b*c


def norm(pair):
    a, b = pair
    return a*a - 2*b*b


def positive_generator(n, root):
    """Generator of the ideal t = root modulo n by norm-Euclidean division."""
    assert (root*root - 2) % n == 0
    current = (n, 0)
    divisor = (-root, 1)
    while divisor != (0, 0):
        c, d = divisor
        den = norm(divisor)
        x, y = times(current, (c, -d))
        nearest = ((2*x+den)//(2*den), (2*y+den)//(2*den))
        u, v = times(nearest, divisor)
        remainder = current[0]-u, current[1]-v
        assert abs(norm(remainder)) < abs(den)
        current, divisor = divisor, remainder
    if norm(current) < 0:
        current = times(current, (1, 1))
    a, b = current
    if a < 0:
        a, b = -a, -b
    assert a > 0 and norm((a, b)) == n and (a+b*root) % n == 0
    return a, b


def character(pair):
    """Artin exponent modulo 4 for a totally positive generator."""
    a, b = pair
    x, y = 1, 0
    for index in range(8):
        if (x, y) == (a % 3, b % 3):
            return (b*pow(a, -1, 4) - index) % 4
        x, y = (x+2*y) % 3, (x+y) % 3
    raise ValueError("Generator divisible by 3")


def prime_action(q, t):
    """Independent Frobenius calculation in the four-dimensional residue ring."""
    assert fmpz(q).is_prime() and (t*t-2) % q == 0
    theta = fmpz_mod_poly_ctx(q).gen()
    relation = theta**4 - 6*theta**2 + 6
    observed = pow(theta, q+1, relation)
    square = theta**2
    other = t*(square - 3)
    actions = (square, other, -square, -other)
    assert actions.count(observed) == 1
    return actions.index(observed)


def check_generators():
    """Prove the finite character table by generating all units modulo 48."""
    table = {(1, 0): 0}
    for a, b in ((3, 1), (5, 1), (5, 2), (7, 1)):
        q = norm((a, b))
        exponent = prime_action(q, -a*pow(b, -1, q) % q)
        assert character((a, b)) == exponent
        entries = list(table.items())
        for item, value in entries:
            x, y = times(item, (a, b))
            key = x % 48, y % 48
            new = (value + exponent) % 4
            if key not in table:
                table[key] = new
                entries.append((key, new))
            assert table[key] == character(key) == new
        print("Generator, norm, exponent, subgroup", (a, b), q, exponent, len(table))
    units = {(x, y) for x in range(48) for y in range(48)
             if gcd(norm((x, y)), 48) == 1}
    assert table.keys() == units and len(units) == 1024


def predicted_action(p, f):
    """Compute solely from the exponent and the known divisor."""
    t = pow(2, (p+1)//2, f)
    return (p-character(positive_generator(f, t))) % 4


def root_sign(exponent, c24):
    assert exponent % 2 == int(c24 in (7, 17))
    return 1 if exponent < 2 else -1


def oriented_root(c, root):
    """Check either supplied root on the small prime controls by reciprocity."""
    if c % 24 != 17:
        return int(fmpz(root).jacobi(c)) * root % c
    # The two squares can be found by enumeration on these tiny examples.
    for a in range(1, isqrt(c)+1, 2):
        b = isqrt(c-a*a)
        if a*a + b*b != c:
            continue
        if (a+b*root) % c:
            b = -b
        assert (a+b*root) % c == 0 and a*b % 3
        return (1 if a*b % 3 == 1 else -1) * root % c
    raise ValueError("Missing Gaussian representation")


def controls():
    counts = Counter()
    for p in range(5, 1000, 2):
        if not ll.prime(p):
            continue
        m = (1 << p)-1
        for c in range(2*p+1, min(m, 500_000), 2*p):
            if c % 24 not in ll.CLASSES or m % c or not ll.prime(c):
                continue
            f = m//c
            exponent = predicted_action(p, f)
            sign = root_sign(exponent, c % 24)
            t = pow(2, (p+1)//2, c)
            assert prime_action(c, t) == character(positive_generator(c, t)) == exponent
            report = ll.check_control(p, c)
            assert sign == report["sign"]
            for root in (report["R"], c-report["R"]):
                assert oriented_root(c, root) == report["R"]
            # Check the full CRT lift with the predicted sign.
            scale = 2 if c % 24 == 7 else t
            local = sign * scale * report["U_mod_C"] * report["R"] % c
            other = ll.traces(pow(2, p-2), f)[0]
            predicted = local + c*((other-local)*pow(c, -1, f) % f)
            state = 4
            for _ in range(p-2):
                state = (state*state-2) % m
            assert predicted == state
            counts[c % 24, sign] += 1
    print("Class, predicted sign and checks", sorted(counts.items()))
    assert sum(counts.values()) == 83 and len(counts) == 6


def archive():
    known = archive_factors()
    signs = Counter()
    bits = []
    for row in ll.archive_cases():
        p, f = row["p"], int(row["f"])
        assert prod(known[p]) == f
        # No archive word or unreported divisor enters the prediction.
        exponent = predicted_action(p, f)
        sign = root_sign(exponent, row["c_mod_24"])
        direct = sum(prime_action(q, pow(2, (p+1)//2, q)) for q in known[p])
        assert (p-direct) % 4 == exponent
        bits.append(f.bit_length())
        signs[sign] += 1
        print(p, row["c_mod_24"], exponent, f"{sign:+d}")
    print("Predicted signs, min and max known-divisor bits", signs, min(bits), max(bits))
    assert sum(signs.values()) == 16


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    check_generators()
    controls()
    archive()
    print("CPU seconds", process_time()-start)
