"""Signed collisions in a variable binary exponent and the following square stream."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd, isqrt
from time import process_time_ns

from flint import arb, ctx

from character import jacobi
from structure import primes_through


S = 166_096_404
E = S-2
TRIAL = tuple(primes_through(17)[1:])
LABEL = tuple(primes_through(2**14)[1:])


def target(m, low, z, g, loss, w, size, reciprocal):
    log_two = arb(2).log()
    words = (4*S+3)**m
    assert words < 2**(loss-50)
    assert 2*g-E+30 < -90_000
    assert S//(m+1)-z > 5000
    if m == 2:
        assert 2*S*(2*S+1) < 2**size
    else:
        assert (2*S+3)*words < 2**size
    # Across all bases, multiplication and trace together.
    assert 512*9*2**40 < 2**(96-43)
    delta = 1/arb(reciprocal)
    euler = ((arb(2)**(w*delta)-1)*(1+2/arb(w))+1
             +arb(2)**(size+1-w*(1-delta)))
    assert reciprocal >= 20
    first = low//2-48
    big = 2*arb("1.0001")*(1+z*log_two)/2**40
    smooth = (2*arb("1.0001")*(1+2*low*log_two)*euler.exp()
              *arb(2)**(-delta*(first-loss))/(1-2*arb(2)**(-delta*low/2)))
    assert low*2**20 >= z
    omitted = big+smooth+20*arb(2)**(-43)
    assert omitted < arb(".05")
    # Active bits above a zero must be numerous for a nonzero multiple of r.
    assert (first-3)//(m+1)-2 > loss
    assert 512*words*(4*(1+z*log_two)+1) < 2**(loss-15)
    mixed = 512*words*arb(2)**(-loss)*(4*(1+z*log_two)+1)
    assert mixed < arb(2)**(-15)
    a, c = g*log_two, z*log_two
    weight = 2*a-c-(a+1)*(a/c).log()-7*(1+a-c)/c
    assert weight > c
    assert arb("1.41")/(26*log_two)+3/arb(2)**13 < arb(".079")
    holes = (arb(".079")+arb("1.001")*omitted).exp()*low/26
    rough = (1+arb(2)**(-90_000))*2*holes/weight
    selected = (rough+mixed)*100_000_000/(arb(".999319")*4_972_340)
    years = selected*4_972_340*arb("26.11")/arb("365.25")
    assert selected < (arb(".00025") if m == 2 else arb(".006"))
    print("Bound", m, "Euler, bad, log weight, rough, mixed, selected, years, speedup",
          *(x.str(12) for x in (euler, omitted, weight, rough, mixed, selected, years,
                                1/(1-selected))))


def exponent(k, i):
    return k >> i if i >= 0 else k << -i


def word_checks(s, words):
    """Compare the exact signed power exponents with their bitwise coefficient rows."""
    rows = range(2**(s-1)+1, 2**s, 2)
    counts = Counter()
    for word in words:
        coeff = Counter()
        for i, sign in word:
            coeff[i] += sign
        c = sum(v << -i for i, v in coeff.items() if i <= 0)
        weights = [c]
        for bit in range(1, s):
            weights.append(2*weights[-1]+coeff[bit])
        if 0 in weights:
            last_zero = max(i for i, w in enumerate(weights) if not w)
            assert sum(map(abs, weights)) <= len(word)*2**(s-1-last_zero)
            counts["inactive"] += 1
        counts["words"] += 1
        for k in rows:
            actual = sum(sign*exponent(k, i) for i, sign in word)
            assert actual == sum(w for i, w in enumerate(weights) if k & (1 << i))
            counts["checks"] += 1
            counts["zero"] += actual == 0
    return counts


def words():
    for s in (5, 6):
        terms = list(product(range(2-s, s), (-1, 1)))
        selections = (word for size in range(1, 5)
                      for word in combinations_with_replacement(terms, size))
        print("Bit reconstruction", s, dict(word_checks(s, selections)))
    examples = [
        ((0, 1), (1, -1), (1, -1), (7, 1), (8, -1), (8, -1), (11, 1), (11, -1)),
        ((-2, 1), (-1, -1), (-1, -1), (8, 1), (10, -1), (9, -1), (10, -1), (11, 1)),
        ((3, 1),)*4+((2, -1),)*2+((1, 1), (1, -1)),
    ]
    print("Eight-slot words", dict(word_checks(12, examples)))


def field_order(a, p, trace):
    # Enumerate powers in the companion algebra for a trace.
    if not trace:
        return next(i for i in range(1, p) if pow(a, i, p) == 1)
    x, y = 1, 0
    for i in range(1, p+2):
        x, y = -y % p, (x+a*y) % p
        if (x, y) == (1, 0):
            return i
    raise AssertionError((a, p))


def joint_controls():
    counts = Counter()
    for p in (11, 13, 17, 19, 23, 29, 31, 37, 41):
        for trace in (False, True):
            for a in range(3, 9):
                if trace and (a*a-4) % p == 0:
                    continue
                order = field_order(a, p, trace)
                field_sign = jacobi(a*a-4, p) if trace else 1
                assert (p-field_sign) % order == 0
                counts["nonsplit"] += field_sign < 0
                r = order//(order & -order)
                for c in (1, 3, 7, 9, 15, 31):
                    modulus = r//gcd(r, c)
                    for offset in (0, 1, 3):
                        size = 2*p*modulus+5
                        actual = sum((4*x+1) % p == 0 and (c*x+offset) % r == 0
                                     for x in range(size))
                        expected = 0 if offset % gcd(r, c) else size/(p*modulus)
                        assert abs(actual-expected) < 1
                        counts["tests"] += 1
                        if actual > 1+size/(p*r):
                            counts["wrong unit"] += 1
    assert counts["nonsplit"] and counts["wrong unit"]
    print("Joint controls", dict(counts))


def parameter(n, sign):
    for a in range(2 if sign == 1 else 3, 258):
        if sign == 1:
            value = jacobi(a, n)
            if value <= 0:
                return a if value else 0
        else:
            pair = (jacobi(a+2, n), jacobi(a-2, n))
            if 0 in pair:
                return 0
            if pair == (-1, 1):
                return a
    raise AssertionError(("no parameter", n))


def stream(k, s, n, a, sign):
    """Save all successive leading exponents, then each paid tail exponent."""
    e, x = 1, a
    y = (a*a-2) % n
    yield e, x
    for bit in bin(k)[3:]:
        e = 2*e+int(bit)
        if sign == 1:
            x = x*x % n
            if bit == "1":
                x = x*a % n
        elif bit == "1":
            x, y = (x*y-a) % n, (y*y-2) % n
        else:
            x, y = (x*x-2) % n, (x*y-a) % n
        yield e, x
    for _ in range(s-1 if sign == 1 else s-2):
        e *= 2
        x = (x*x-(0 if sign == 1 else 2)) % n
        yield e, x


def contradicts(saved, e, x, sign, n, m, counts):
    for value, target in ((x, 0), ((-x) % n, m//2)):
        for f in saved.get(value, ()):
            counts["equalities"] += 1
            if (e-f) % m == target or (sign < 0 and (e+f) % m == target):
                counts["compatible"] += 1
                continue
            return True
    if sign < 0 and x == 0 and 2*e % m != m//2:
        return True
    saved.setdefault(x, []).append(e)
    return False


def replay(n, k, s, a, sign):
    if sign == 1:
        return pow(a, k << (s-1), n) == n-1
    u, v, w, z = 1, 0, 0, 1
    for bit in bin(k << (s-2))[2:]:
        u, v, w, z = ((u*u+v*w) % n, v*(u+z) % n,
                      w*(u+z) % n, (w*v+z*z) % n)
        if bit == "1":
            u, v, w, z = (u*a+v) % n, -u % n, (w*a+z) % n, -w % n
    return (u+z) % n == 0


def arm(interval, sign, gate):
    start = process_time_ns()
    counts = Counter()
    labels = {}
    warning = None
    for s in interval:
        m = 2**s
        end = 2*s-(1 if sign == 1 else 2)
        for k in range(m//2+1, m, 2):
            n = m*k+sign
            if any(n % p == 0 for p in TRIAL):
                continue
            labels[n] = False
            a = parameter(n, sign)
            if not a:
                counts["seed exit"] += 1
                continue
            if gate:
                saved = {1 if sign == 1 else 2: [0]}
            before = counts["compatible"]
            for position, (e, x) in enumerate(stream(k, s, n, a, sign), 1):
                if position == end:
                    break
                if gate and contradicts(saved, e, x, sign, n, m, counts):
                    counts["exits"] += 1
                    counts["saved"] += end-position
                    break
            counts["steps"] += position-1
            if position == end and x == (n-1 if sign == 1 else 0):
                assert replay(n, k, s, a, sign)
                labels[n] = True
                if counts["compatible"] > before and warning is None:
                    warning = n, k, s, a, sign
    counts["ns"] = process_time_ns()-start
    return labels, counts, warning


def census():
    for interval in (range(5, 10), range(10, 15)):
        for sign in (1, -1):
            control, full, _ = arm(interval, sign, False)
            results, gate, warning = arm(interval, sign, True)
            assert results == control
            assert full["steps"] == gate["steps"]+gate["saved"]
            for n, prime in results.items():
                limit = isqrt(n)
                assert prime == all(n % p for p in LABEL if p <= limit)
            print("Census", interval, sign, len(control), sum(control.values()),
                  dict(full), dict(gate), "warning", warning)
    # A prescribed fallback prime with two genuinely different prefix exponents.
    p = 2113
    assert p == 33*64+1 and all(p % d for d in range(2, isqrt(p)+1))
    base = next(a for a in range(2, 258) if pow(a, 32, p) == p-1)
    assert jacobi(base, p) == -1 and pow(base, 33, p) == p-base
    print("Compatible prime", p, base, 33, 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the prefix assertions")
    ctx.prec = 224
    target(2, 1664, 55_000_000, 83_000_000, 128, 64, 57, 20)
    target(8, 6400, 18_000_000, 48_000_000, 320, 272, 263, 80)
    words()
    joint_controls()
    census()
