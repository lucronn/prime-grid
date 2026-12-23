"""Reciprocity and exact product joins for generalized Fermat trial factors."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement, islice
from math import gcd, isqrt, prod
from time import process_time


K = 1 << 20
A = 223
D = 4*K
LIMIT = 2048


def primes(n):
    sieve = bytearray([1])*(n+1)
    for p in range(2, isqrt(n)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((n-p*p)//p+1)
    return [i for i in range(2, n+1) if sieve[i]]


def trial_primes(start=1, stop=LIMIT):
    small = primes(isqrt(4*K*stop+1))
    for j in range(start, stop+1):
        q = 4*K*j+1
        assert q > small[-1]
        if all(q % p for p in small):
            yield q


def root_target(q, k, a, degree):
    """Solve v^degree = -2^(-ak) by reducing to the exact image subgroup."""
    g = gcd(degree, q-1)
    w = (q-1)//g
    y = -pow(2, -a*k, q) % q
    if pow(y, w, q) != 1:
        return None
    return g, w, pow(y, pow(degree//g, -1, w), q)


# Both rings have T^2 = trace*T - 1. For d = 3 take T = omega,
# for d = 4 take T = i. Elements are integer pairs in the basis (1,T).
def mul(left, right, trace):
    a, b = left
    c, e = right
    return a*c-b*e, a*e+b*c+trace*b*e


def norm(pair, trace):
    a, b = pair
    return a*a+trace*a*b+b*b


def ring_pow(pair, exponent, trace, p):
    result = (1, 0)
    while exponent:
        if exponent % 2:
            a, b = mul(result, pair, trace)
            result = a % p, b % p
        c, e = mul(pair, pair, trace)
        pair = c % p, e % p
        exponent //= 2
    return result


def orientation(q, d):
    """Return T modulo q and the primary associate of the prime above q."""
    assert d in (3, 4) and (q-1) % d == 0
    trace = d-4
    for base in range(2, q):
        root = pow(base, (q-1)//d, q)
        if (root*root-trace*root+1) % q == 0:
            break
    left, right = (q, 0), (-root, 1)
    while right != (0, 0):
        a, b = right
        denominator = norm(right, trace)
        num = mul(left, (a+trace*b, -b), trace)
        quotient = tuple((x+denominator//2)//denominator for x in num)
        cx, cy = mul(quotient, right, trace)
        left, right = right, (left[0]-cx, left[1]-cy)
        assert norm(right, trace) < denominator
    a, b = left
    for _ in range(2*d):
        if d == 3 and b % 3 == 0 and a % 3 == 1:
            break
        if d == 4 and b % 2 == 0 and (a+b) % 4 == 1:
            break
        if d == 3:
            a, b = mul((a, b), (0, -1), trace)
        else:
            a, b = -b, a
    else:
        raise AssertionError("missing primary associate")
    assert norm((a, b), trace) == q and (a+b*root) % q == 0
    return root, a, b


@cache
def reciprocal_table(p, d):
    """Exponent of the d-th symbol for a rational denominator p."""
    assert p % d in (1, d-1)
    trace = d-4
    roots = [ring_pow((0, 1), j, trace, p) for j in range(d)]
    table = []
    for x in range(p):
        value = x, 1
        size = norm(value, trace)
        if size % p == 0:
            table.append(None)
            continue
        if p % d == 1:
            # Product over the split primes equals the quotient of
            # the two local powers in the same orientation.
            square = mul(value, value, trace)
            quotient = tuple(v*pow(size, -1, p) % p for v in square)
            symbol = ring_pow(quotient, (p-1)//d, trace, p)
        else:
            symbol = ring_pow(value, (p*p-1)//d, trace, p)
        table.append(roots.index(symbol))
    return table


def prime_signatures(q, d, alphabet):
    if d == 2:
        # q = 1 mod 8, so the sign at 2 is always positive.
        values = {p: int(p != 2 and pow(q, (p-1)//2, p) != 1) for p in alphabet}
        return q-1, values
    root, a, b = orientation(q, d)
    values = {}
    for p in alphabet:
        if p == 2 and d == 4:
            values[p] = (-b//2) % 4
        elif b % p == 0:
            values[p] = 0
        else:
            values[p] = reciprocal_table(p, d)[a*pow(b, -1, p) % p]
        assert values[p] is not None
    return root, values


def axis_values():
    """Products of two smooth axes stay in [2^24, 2^25)."""
    alphabet = [p for p in primes(113) if p != 3]
    axis = {}
    for a in range(1 << 12, isqrt((1 << 25)-1)+1):
        rem = a
        factors = []
        for p in alphabet:
            while rem % p == 0:
                rem //= p
                factors.append(p)
        if rem == 1:
            axis[a] = tuple(factors)
    return alphabet, axis


def projected(q, target, alphabet):
    g, w, eta = target
    degrees = []
    if w % 2 == 0:
        degrees.append(4 if w % 4 == 0 else 2)
    if w % 3 == 0:
        degrees.append(3)
    for d in degrees:
        root, logarithms = prime_signatures(q, d, alphabet)
        require = pow(eta, w//d, q)
        index = next(i for i in range(d) if pow(root, i, q) == require)
        yield d, index, logarithms


def direct(q, v):
    return pow((v**4 << A) % q, K, q) == q-1


def distinct_grid():
    """Check two splits of the same family by exact modular multiplication."""
    left = [p for p in primes(65535) if p > 16384]
    right = [b for b in range(4096, 8192) if b % 3]
    assert min(left) > max(right) and len(left)*len(right) == 12_677_302
    exponent = 215
    assert (min(left)*min(right))**4 << exponent > 1 << 319
    assert (max(left)*max(right))**4 << exponent < 1 << 331
    trial = list(islice(trial_primes(131_073, 131_600), 10))
    assert len(trial) == 10
    selected = []
    start = process_time()
    for q in trial:
        target = root_target(q, K, exponent, D)
        matches = set()
        if target:
            g, _, eta = target
            table = defaultdict(list)
            for b in right:
                table[eta*pow(b, -g, q) % q].append(b)
            for p in left:
                matches.update(p*b for b in table.get(pow(p, g, q), ()))
        selected.append(matches)
    middle = process_time()

    # Opposite side, no whole-prime or character prefilter, fold the
    # coefficient into the powered key. Every collision is retained.
    for q, matches in zip(trial, selected):
        table = defaultdict(list)
        for p in left:
            table[pow((p**4 << exponent) % q, K, q)].append(p)
        reference = {p*b for b in right for p in table.get(-pow(b**4, -K, q) % q, ())}
        assert reference == matches
        assert all(pow((v**4 << exponent) % q, K, q) == q-1 for v in matches)
    distinct = set().union(*selected)
    assert sum(bool(s) for s in selected) == 3
    assert sum(map(len, selected)) == len(distinct) == 278
    assert trial[0] == 549_789_368_321 and 71_967_235 in selected[0]
    print("Distinct grid, trial primes, positive lists, factor incidences, exclusions",
          len(left)*len(right), len(trial), sum(bool(s) for s in selected),
          sum(map(len, selected)), len(distinct))
    print("Filtered join, independent check CPU seconds", round(middle-start, 6),
          round(process_time()-middle, 6))
    print("Sample witness", trial[0], min(selected[0]))


def joined(q, target, alphabet, axis):
    """Keep all collisions for each powered key and deduplicate equal bases."""
    g, _, eta = target
    prime_powers = {p: pow(p, g, q) for p in alphabet}
    prior = defaultdict(list)
    hits = set()
    for a, factors in axis.items():
        key = prod(prime_powers[p] for p in factors) % q
        prior[key].append(a)
        match = eta*pow(key, -1, q) % q
        hits.update(a*b for b in prior.get(match, ()))
    return hits


def small_controls():
    checked = 0
    for k in (4, 8, 16, 32, 64, 128, 256, 512):
        for t in range(1, 101):
            base = 2*t*t
            n = base**k+1
            x = pow(base, k//4, n)
            h = t*(x-pow(x, 3, n)) % n
            assert h*h % n == base and pow(h, 2*k, n) == n-1
            checked += 1
    tests = 0
    for q in primes(400):
        if q % 16 != 1:
            continue
        for r in range(1, 6):
            degree = 4 << r
            target = root_target(q, 4, 3, degree)
            actual = {v for v in range(1, q) if pow(8*v**(1 << r), 4, q) == q-1}
            expected = set()
            if target:
                g, w, eta = target
                expected = {v for v in range(1, q) if pow(v, g, q) == eta}
                signs = {pow(v, (q-1)//2, q) for v in expected}
                assert len(expected) == g and len(signs) == 1+w % 2
            assert actual == expected
            tests += q-1
    print("Square-root identities, exhaustive prime/base pairs", checked, tests)


def main():
    start = process_time()
    small_controls()
    # 10^3 < 2^10 and 2^103 < 10^32 give conservative length checks.
    assert 319*K*3 > 100_000_000*10
    assert 331*K*32 < 108_000_000*103
    alphabet, axis = axis_values()
    products = sorted({a*b for a, b in combinations_with_replacement(axis, 2)})
    sample = {v: None for v in products[::max(1, len(products)//256)][:256]}
    for a, b in combinations_with_replacement(axis, 2):
        if a*b in sample:
            sample[a*b] = axis[a]+axis[b]
    assert all(prod(factors) == v for v, factors in sample.items())
    print("Alphabet, axes, distinct products, sampled", len(alphabet), len(axis),
          len(products), len(sample))
    qs = list(trial_primes())
    print("Prime count and range", len(qs), min(qs), max(qs))

    stats = Counter()
    root_lists = {}
    for q in qs:
        target = root_target(q, K, A, D)
        stats["all"] += len(sample)
        if not target:
            assert not any(direct(q, v) for v in sample)
            continue
        root_lists[q] = target
        stats["image"] += len(sample)
        tables = list(projected(q, target, alphabet))
        for d, index, signatures in tables:
            root = q-1 if d == 2 else orientation(q, d)[0]
            for p, value in signatures.items():
                assert pow(p, (q-1)//d, q) == pow(root, value, q)
                stats["symbol_checks"] += 1
        g, w, eta = target
        for v, factors in sample.items():
            hit = direct(q, v)
            checks = {d: (sum(signatures[p] for p in factors)-idx) % d
                      for d, idx, signatures in tables}
            if not (checks.get(2, 0) or checks.get(4, 0) % 2):
                stats["quadratic"] += 1
            if not (checks.get(2, 0) or checks.get(4, 0)):
                stats["quartic"] += 1
            if not any(checks.values()):
                stats["with_cubic"] += 1
            assert not hit or not any(checks.values())
            assert hit == (pow(v, g, q) == eta)
            stats["hits"] += hit
    print("Successive comparisons", dict(stats))
    assert stats == {"all": 46_336, "image": 20_736, "symbol_checks": 2_436,
                     "quadratic": 15_071, "quartic": 13_448,
                     "with_cubic": 8_910, "hits": 62}

    # Matched workloads include prime-specific setup and collision handling.
    chosen = list(islice(root_lists, 0, 4))+list(root_lists)[-4:]
    start_direct = process_time()
    reference = {q: {v for v in products if direct(q, v)} for q in chosen}
    start_join = process_time()
    matches = {q: joined(q, root_target(q, K, A, D), alphabet, axis) for q in chosen}
    end = process_time()
    assert matches == reference
    assert sum(map(len, matches.values())) == 3050
    print("Complete joins, comparisons, actual factors", len(chosen), len(chosen)*len(products),
          sum(map(len, matches.values())))
    print("Direct, join and total CPU seconds", round(start_join-start_direct, 6),
          round(end-start_join, 6), round(end-start, 6))
    distinct_grid()


if __name__ == "__main__":
    main()
