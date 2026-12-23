"""Fixed cross-coordinate coefficients via properly reduced binary forms."""
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinjoin import (
    ideal_count, palindromes, raw_labels,
)

work = Counter()


def reduced(a, b, c):
    """Return the reduced form together with its determinant-one substitution."""
    x, y, u, v = 1, 0, 0, 1
    while True:
        shift = (a-b)//(2*a)
        b, c = b+2*a*shift, c+b*shift+a*shift*shift
        y, v = y+shift*x, v+shift*u
        if a < c or (a == c and b >= 0):
            assert -a < b <= a and x*v-y*u == 1
            return (a, b, c), (x, y, u, v)
        a, b, c = c, -b, a
        x, y, u, v = y, -x, v, -u


def chain(n, z, stats):
    delta = (4 << n)-z*z
    classes = [reduced(1 << q, -z, 1 << (n-q))[0] for q in range(n+1)]
    period = classes[1:].index(classes[0])+1
    assert n % period == 0
    assert classes == [classes[q % period] for q in range(n+1)]
    assert len(set(classes)) == period
    for q, (a, b, c) in enumerate(classes):
        assert reduced(a, -b, c)[0] == classes[n-q]
    if delta > 4 << (n//2):
        assert period == n
        stats["full by size"] += 1
    elif period < n:
        stats["short period"] += 1
    stats["chains"] += 1
    return classes, period


@cache
def prime_powers(number):
    factors = []
    p = 3
    while number > 1:
        work["trial divisors"] += 1
        if p*p > number:
            p = number
        e = 0
        while number % p == 0:
            number //= p
            e += 1
        if e:
            assert p % 2 and p != 5
            factors.append((p, e))
        p += 2
    return tuple(factors)


@cache
def roots_minus_five(modulus):
    work["root trials"] += modulus
    return tuple(i for i in range(modulus) if (i*i+5) % modulus == 0)


def local(p, e, cross):
    """Roots of b² = -20c² modulo p^e for each nonnegative e."""
    if e == 0:
        return (0,)
    modulus = p**e
    if cross*cross % modulus == 0:
        return range(0, modulus, p**((e+1)//2))
    scale = gcd(cross, modulus)
    inner = modulus//(scale*scale)
    return tuple(scale*((2*(cross//scale)*u) % inner+j*inner)
                 for u in roots_minus_five(inner) for j in range(scale))


def root_forms(delta, cross):
    remaining = delta-20*cross*cross
    factors = prime_powers(remaining)
    for powers in product(*(range(e//2+1) for _, e in factors)):
        content = prod(p**j for j, (p, _) in zip(powers, factors))
        r = remaining//(content*content)
        roots = [0]
        for j, (p, e) in zip(powers, factors):
            exponent = e-2*j
            if not exponent:
                continue
            modulus = p**exponent
            step = (r//modulus)*pow(r//modulus, -1, modulus)
            roots = [(b+step*u) % r for u in local(p, exponent, cross) for b in roots]
            if not roots:
                break
        for b in roots:
            if b % 2 == 0:
                b -= r
            assert (b*b+delta) % (4*r) == 0
            last = (b*b+delta)//(4*r)
            if gcd(r, b, last) == 1:
                yield content, r, b, last
            else:
                work["imprimitive root forms"] += 1


def reference(n):
    raw = defaultdict(set)
    words = Counter()
    for q in range(1, n, 2):
        p = n-q
        for (t, a, b), (v, x, y) in product(palindromes(p), palindromes(q)):
            z = (2*t*v-a*x-5*b*y)//4
            cross = abs(a*y-b*x)//8
            words[q, z, cross, t, v] += 1
        for z0, delta in raw_labels(n):
            z = -z0 if q == 1 else z0
            for t, _ in raw_labels(p):
                for v, _ in raw_labels(q):
                    spare = delta-((t*t << q)-z*t*v+(v*v << p))
                    if spare >= 0 and spare == 20*isqrt(spare//20)**2:
                        raw[z0, isqrt(spare//20)].add((q, t, v))
    return raw, words


def label_pairs(n, delta, cross, targets, classes, period, stats):
    paired = Counter()
    expected = set()
    for content, r, b, last in root_forms(delta, cross):
        form, (_, _, u, v) = reduced(r, b, last)
        stats["primitive forms"] += 1
        stats["wrong classes"] += form not in targets
        key = content, abs(b)
        if form in classes[1:-1]:
            expected.add(key)
        for q, (a, b1, c, d) in targets.get(form, ()):
            t = content*(a*v-b1*u)
            other = content*(c*v-d*u)
            if t % 4 == 3:
                t, other = -t, -other
            assert t % 4 == other % 4 == 1
            paired[key] += 1
            yield q, t, other
    if period == n:
        assert paired == Counter(expected)
        stats["matched orbits"] += len(paired)


def split_classes(n, z0):
    targets = defaultdict(list)
    for q in range(1, n, 2):
        form, matrix = reduced(1 << q, z0 if q == 1 else -z0, 1 << (n-q))
        targets[form].append((q, matrix))
    return targets


def compare(n, stats):
    raw, words = reference(n)
    counts = Counter()
    for z0, delta in raw_labels(n):
        classes, period = chain(n, z0, stats)
        targets = split_classes(n, z0)
        for cross in range(isqrt((delta-1)//20)+1):
            instances = set()
            for q, t, other in label_pairs(n, delta, cross, targets, classes, period, stats):
                assert (q, t, other) not in instances
                instances.add((q, t, other))
                p = n-q
                z = -z0 if q == 1 else z0
                left, right = (4 << p)-t*t, (4 << q)-other*other
                assert left > 0 and right > 0
                g = gcd(left, right, t*other-2*z, 4*cross)
                assert gcd(delta, cross, left) == gcd(delta, cross, right) == g
                weight = ideal_count(g)
                if cross:
                    assert weight % 2 == (isqrt(g)**2 == g)
                    stats["nonsquare gcd"] += isqrt(g)**2 != g
                    stats["square gcd above one"] += g > 1 and isqrt(g)**2 == g
                else:
                    assert weight % 2 == 0
                    weight //= 2
                    stats["zero cross"] += 1
                stats["nonprimitive pairs"] += gcd(t, other) > 1
                stats["q=1"] += q == 1
                stats["wrong unit weights"] += weight != 1
                if weight:
                    counts[q, z, cross, t, other] = weight
            assert instances == raw[z0, cross]
            stats["signed pairs"] += len(instances)
            stats["coefficients"] += n//2
    assert counts == words
    stats["word pairs"] += sum(words.values())


def square_case():
    n, z, cross = 15, 233, 49
    delta = (4 << n)-z*z
    classes, period = chain(n, z, Counter())
    pairs = list(label_pairs(n, delta, cross, split_classes(n, z),
                             classes, period, Counter()))
    assert (7, 17, 13) in pairs
    g = gcd(delta, cross, (4 << 8)-17**2)
    direct = sum(t == 17 and v == 13 and 2*t*v-a*x-5*b*y == 4*z
                 and abs(a*y-b*x) == 8*cross
                 for (t, a, b), (v, x, y) in product(palindromes(8), palindromes(7)))
    assert g == 49 and direct == ideal_count(g) == 3
    print("Square gcd", g, "multiplicity", direct)


def check(lengths):
    stats = Counter()
    for n in lengths:
        compare(n, stats)
    print("Lengths", lengths, dict(stats))
    return stats


if __name__ == "__main__":
    result = check((3, 5, 7, 9))+check((11, 13))
    extras = Counter()
    for n in (15, 17):
        for z, _ in raw_labels(n):
            chain(n, z, extras)
    print("Extra classes", dict(extras))
    print("Total", dict(result+extras))
    square_case()
    print("Local tables", prime_powers.cache_info().currsize,
          roots_minus_five.cache_info().currsize)
    print("Local work", dict(work))
