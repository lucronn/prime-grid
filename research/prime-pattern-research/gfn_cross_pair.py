"""Check reciprocity between two smooth generalized Fermat inputs at full order."""

from collections import Counter
from decimal import Decimal
from functools import cache
from itertools import combinations_with_replacement, product
from math import gcd, prod

from gfn_conjugate_spin import complete_factors


def valuation(n):
    return (n & -n).bit_length()-1


def norm_index(a, b, x):
    order = 1 << a
    modulus = order**2
    if b == 0:
        norm = pow(1-x, order//2, modulus)
    else:
        seed = 1+pow(x, 1 << (b-1), modulus)
        norm = pow(seed, 1 << (a-b), modulus)
    inverse = pow(norm, -1, modulus)
    assert inverse % order == 1
    return ((1-inverse)//order) % order


def tree(a, base, other, g):
    """Traverse the two-child Steinberg identity without assuming sparse support."""
    order = 1 << a
    stack = [(other, g, base, 1)]
    total = 0
    while stack:
        left, h, right, j = stack.pop()
        x = left*right
        depth = valuation(x)
        if depth > a:
            continue
        d = (h+j) % order
        b = 0 if not d else a-valuation(d)
        total += h*norm_index(a, b, x)
        if b == 2 and depth == 2:
            total += valuation(left)*(order//2)
        stack.extend(((left, h, x, d), (x, d, right, j)))
    return total % order


@cache
def support(a, s, t):
    """Generate sparse supports from odd, coprime positive pairs only."""
    order = 1 << a
    groups = {}
    for m in range(1, a//t+1, 2):
        for n in range(1, (a-m*t)//s+1, 2):
            if gcd(m, n) != 1:
                continue
            w = m*t+n*s
            for b in range(a+1):
                value = w-1 if b <= 1 else (w << (b-1))-b
                if value >= a:
                    break
                assert value >= b
                ds = [0] if b == 0 else range(1 << (a-b), order, 1 << (a-b+1))
                for d in ds:
                    g = (d-n)*pow(m, -1, order) % order
                    groups.setdefault(g, []).append((m, n, b, value))
    return groups


@cache
def contribution(a, b, m, x):
    order = 1 << a
    code = -pow(m, -1, order)*norm_index(a, b, x)
    if b == 2 and valuation(x) == 2:
        code += order//2
    return code % order


def compact(a, base, other, terms):
    return sum(contribution(a, b, m, (other**m*base**n) % (2 << a))
               for m, n, b, _ in terms) % (1 << a)


@cache
def local_data(a, base):
    order = 1 << a
    n = base**(order//2)+1
    factors = complete_factors(n, order)
    if factors is None:
        return None
    assert prod(factors) == n
    result = {}
    for q, exponent in Counter(factors).items():
        root = pow(base, -1, q)
        indices = {pow(root, i, q): i for i in range(order)}
        assert len(indices) == order and pow(root, order//2, q) == q-1
        unit = (n//q**exponent)*pow(order//2, -1, q) % q
        result[q] = (exponent, unit, indices)
    return result


def direct(a, base, other, g):
    """Evaluate all marked places over the odd primes in the two norms."""
    order = 1 << a
    h = pow(g, -1, order)
    main = local_data(a, base)
    secondary = local_data(a, other)
    total = simple = noderv = oriented = rational = 0
    shared = 1
    for q, (n, beta, index) in main.items():
        argument = (1-other*pow(base, -g, q)) % q
        at = (q-1)//order
        if argument:
            value = index[pow(argument, at, q)]
            total += n*value
            simple += value
            noderv += n*value
            oriented += n*value
            rational += n*index[pow(pow(base, g, q)-other, at, q)]
            continue
        m, alpha, _ = secondary[q]
        shared *= q**min(m, n)
        tame = (-1)**(m*n)*pow(alpha, n, q)*pow(beta, -m, q)
        total += index[pow(tame, at, q)]
        simple += index[pow(-alpha*pow(beta, -1, q), at, q)]
        noderv += index[pow(tame*pow(order//2, n-m, q), at, q)]
    if shared == 1:
        assert (oriented-rational) % order == 0
    for q, (m, _, index) in secondary.items():
        argument = (1-base*pow(other, -h, q)) % q
        if argument:
            value = g*index[pow(argument, (q-1)//order, q)]
            total -= m*value
            simple -= value
            noderv -= m*value
        else:
            assert shared % q == 0
    return -total % order, shared, (total-simple) % order, (total-noderv) % order


def finite_checks():
    for a, cap in ((4, 64), (5, 48), (6, 32)):
        order = 1 << a
        rows = list(range(2, cap+1, 2))
        if a == 4:
            rows.extend((82, 122))
        if a == 5:
            rows.append(7536)
        skipped = [c for c in rows if local_data(a, c) is None]
        rows = [c for c in rows if c not in skipped]
        count = Counter()
        for base, positive in combinations_with_replacement(rows, 2):
            norm = base**(order//2)+1
            groups = support(a, valuation(base), valuation(positive))
            for other in (positive, -positive):
                common = gcd(norm, other**(order//2)+1)
                collected = 1
                for g in range(1, order, 2):
                    terms = groups.get(g, ())
                    predicted = compact(a, base, other, terms)
                    observed, shared, simple, noderv = direct(a, base, other, g)
                    assert observed == predicted, (a, base, other, g, predicted, observed)
                    assert shared == gcd(norm, pow(base, g, norm)-other)
                    assert gcd(collected, shared) == 1
                    collected *= shared
                    count["checks"] += 1
                    count["nonzero"] += bool(observed)
                    count["overlap"] += shared > 1
                    count["drop multiplicity"] += bool(simple)
                    count["drop derivative"] += bool(noderv)
                    count["drop quartic"] += any(b == 2 and w == 2 for _, _, b, w in terms)
                    if base == other:
                        assert tree(a, base, other, g) == predicted
                        count["tree"] += 1
                assert collected == common
        print("a, resolved, direct controls, skipped", a, len(rows), dict(count), skipped)


def key(a, base, other):
    modulus = 2 << a
    first = base*other % modulus
    shorter = base if valuation(base) <= valuation(other) else other
    return first, first*shorter**2 % modulus


def check_classes():
    for a, s, t in ((9, 1, 1), (9, 1, 2), (9, 3, 1), (10, 2, 2)):
        order = 1 << a
        groups = support(a, s, t)
        assert all(len(terms) == 1 for terms in groups.values())
        by_key = {}
        by_panel = {}
        width = 1 << (a+1-s-t)
        pairs = 0
        for x, y in product(range(1, width, 2), repeat=2):
            base, other = x << s, y << t
            data = key(a, base, other)
            panel = tuple(compact(a, base, other, terms) for terms in groups.values())
            assert by_key.setdefault(data, panel) == panel
            assert by_panel.setdefault(panel, data) == data
            pairs += 1
        expected = 1 << (a-s-t+max(0, a-2-3*min(s,t)-max(s,t)))
        assert len(by_key) == len(by_panel) == expected
        print("a, s, t, class pairs, signatures", a, s, t, pairs, expected)


def physical():
    a = 24
    order = 1 << a
    shifts = (1, 4, 5, 6, 7, 8, 9, 10)
    assert (a-1)**2 < 1 << 20
    assert 2*16-5 >= a
    def endpoints(s):
        lo, hi = 3256033567 << 8, 3536515888 << 8
        low = ((lo+(1 << s)-1) >> s) | 1
        high = ((hi >> s)-1) | 1
        return low << s, high << s

    tested = 0
    for s, t in product(shifts, repeat=2):
        groups = support(a, s, t)
        assert all(len(v) == 1 for v in groups.values())
        assert len(groups) <= 188
        if s == 1 or s == t:
            print("s, t, support, b histogram", s, t, len(groups),
                  sorted(Counter(v[0][2] for v in groups.values()).items()))
        reverse = support(a, t, s)
        assert set(reverse) == {pow(g, -1, order) for g in groups}
        for base, other in product(endpoints(s), endpoints(t)):
            assert (valuation(base), valuation(other)) == (s, t)
            first, second = key(a, base, other)
            if s <= t:
                short, long = base, other
            else:
                short, long = other, base
            modulus = 1 << (a+1-s-t)
            odd = first >> (s+t)
            square = (second >> (s+t))*pow(odd, -1, modulus) % modulus
            assert square == short**2 % modulus
            reduced = min(s, t)
            long_square = 0
            if square:
                inverse = pow(square >> (2*reduced), -1, modulus)
                long_square = (odd**2*inverse << (2*max(s,t))) % modulus
            assert long_square == long**2 % modulus
            for g, terms in groups.items():
                m, n, b, expected = terms[0]
                h = pow(g, -1, order)
                observed = compact(a, base, other, terms)
                assert observed and valuation(observed) == expected
                assert observed == tree(a, base, other, g)
                assert (observed+g*compact(a, other, base, reverse[h])) % order == 0
                left, right = (long_square, square) if s <= t else (square, long_square)
                reconstructed = first*pow(left, m//2, modulus)*pow(right, n//2, modulus)
                assert contribution(a, b, m, reconstructed % (2*order)) == observed
                tested += 1
    print("Physical nonzero evaluations", tested)


def incidence():
    k = Decimal(1 << 55)
    bt = 4*(1+Decimal(1)/32)/(k*(k/32).ln())
    assert 3*1672*1673+1 > 1 << 23
    top = 3536515888 << 8
    for shift, bits, other in ((1, 78, 1), (1, 75, 4), (4, 72, 4)):
        assert top**2+1 < ((1 << (shift+other))-1)*(1 << bits)
    for row, shallow, quota in ((".884", 3814565, 1653816), (".534", 3717087, 1653856)):
        for size in (shallow, quota):
            pairs = size*(size-1+65535*Decimal(row))/2
            print("List, all-integer upper, progression upper", size, pairs/(k-1), pairs*bt)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable product checks")
    finite_checks()
    check_classes()
    physical()
    incidence()
