"""The complete self-conjugate symbol vector from one shifted square."""

from collections import Counter
from functools import cache

from gfn_conjugate_spin import complete_factors, symbols
from gfn_cross_pair import valuation
from gfn_upper_unit import quarter_log


def log_terms(x, a):
    """Return x^k/k modulo 4A, before the exact division by four."""
    modulus = 4 << a
    terms = []
    power = 1
    for k in range(1, 2*(a+3)):
        power *= x
        even = k & -k
        term = (power//even)*pow(k//even, -1, modulus) % modulus
        if term:
            terms.append((k, term))
    return terms


def uniformizers(a, base):
    order = 1 << a
    terms = log_terms(base, a)
    result = {}
    for j in range(1, order, 2):
        inverse = pow(j, -1, order)
        total = sum(term if k*inverse % order >= order//2 else -term for k, term in terms)
        assert total % 4 == 0
        result[j] = j*(total//4) % order
    return result


def from_conjugates(a, base):
    order = 1 << a
    values = uniformizers(a, base)
    panel = []
    for g in range(3, order, 2):
        mult = (g-1) & -(g-1)
        u = (g-1)//mult
        panel.append(sum(values[j] for j in range(u, order, order//mult)) % order)
    return tuple(panel)


@cache
def angles(a, t):
    d = 1 << (a-t)
    for_u = []
    for u in range(1, d, 2):
        v = pow(u, -1, d)
        correction = int(pow(u, -1, 2*d) >= d)+int(v >= d//2)
        for_u.append((u, v, correction))
    return for_u


def fast(a, base, *, corrections=True):
    order = 1 << a
    half = order//2
    s = valuation(base)
    odd = base >> s
    panel = [0]*(half-1)
    for t in range(1, a-1):
        j = 1 << t
        if s*j >= a+2 and t > 2:
            break
        d = order//j
        terms = log_terms(base**j, a) if s*j < a+2 else []
        for u, v, sign in angles(a, t):
            total = sum(term if v*k % d >= d//2 else -term for k, term in terms)
            assert total % 4 == 0
            value = u*(total//4)
            if corrections:
                if s == 2 and t == 1:
                    value += half
                if s == 1 and t == 2:
                    value -= half//2
                if s == 1 and t == 1:
                    value += (half//2)*(odd-3+2*sign)
            panel[(j*u)//2-1] = value % order
    return tuple(panel)


def shifted(a, base):
    order = 1 << a
    return (base//2+order//8)**2 % order


def check_formula():
    compared = direct = 0
    failures = Counter()
    for a in range(4, 10):
        order = 1 << a
        for base in range(2, 65, 2):
            expected = fast(a, base)
            assert expected == from_conjugates(a, base)
            compared += len(expected)
            omitted = fast(a, base, corrections=False)
            for i, (x, y) in enumerate(zip(expected, omitted, strict=True), 1):
                if x != y:
                    failures[valuation(base), valuation(2*i)] += 1
            if a <= 6:
                factors = complete_factors(base**(order//2)+1, order)
                if factors:
                    assert expected == tuple(symbols(base, order, factors))
                    direct += len(expected)
    print("Uniformizer sums, direct products, correction failures", compared, direct, dict(failures))


def check_classes():
    for a in range(4, 11):
        order = 1 << a
        vectors = {}
        keys = {}
        naive = {}
        splits = 0
        for base in range(2, order+1, 2):
            x = base//2
            y = (x*x+(order//2)*(x % 4 in (1, 2))) % order
            key = shifted(a, base)
            assert ((1+order//4)*(key-(order//8)**2)-y) % order == 0
            row = fast(a, base)
            assert row == fast(a, base+order)
            assert row[0] == quarter_log(4*y, a)
            assert vectors.setdefault(key, row) == row
            assert keys.setdefault(row[0], key) == key
            splits += naive.setdefault(x*x % order, row[0]) != row[0]
        assert len(keys) == len(vectors) and splits > 0
        print("a, classes, failures with ordinary square", a, len(keys), splits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable identity checks")
    check_formula()
    check_classes()
