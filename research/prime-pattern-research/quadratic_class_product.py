"""Gaussian row products, exact odd-content removal and binary allocation equations."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, prod
from time import process_time

from flint import fmpz

from quadratic_gaussian import norm_pairs
from quadratic_linear import prime_powers, projective_directions
from quadratic_theta_block import theta
from structure import primes_through


def mul(z, w):
    x, y = z
    a, b = w
    return x*a-y*b, x*b+y*a


def conjugate(z):
    return z[0], -z[1]


def power(z, exponent, modulus):
    result = 1, 0
    while exponent:
        if exponent & 1:
            x, y = mul(result, z)
            result = x % modulus, y % modulus
        x, y = mul(z, z)
        z = x % modulus, y % modulus
        exponent //= 2
    return result


@cache
def factor(n):
    return tuple((int(p), int(e)) for p, e in fmpz(n).factor())


@cache
def split_prime(p):
    # Cornacchia's descent for a small split prime.
    assert p % 4 == 1
    nonresidue = 2
    while pow(nonresidue, (p-1)//2, p) == 1:
        nonresidue += 1
    r, s = p, pow(nonresidue, (p-1)//4, p)
    while s*s > p:
        r, s = s, r % s
    t = isqrt(p-s*s)
    assert s*s+t*t == p
    return (s, t) if s % 2 else (t, s)


@cache
def choices(p, e):
    z = split_prime(p)
    powers = [(1, 0)]
    for _ in range(e):
        powers.append(mul(powers[-1], z))
    return tuple(mul(powers[e-i], conjugate(powers[i])) for i in range(e+1))


def gaussian_product(columns, allocation, scale):
    value = scale, 0
    for (p, e), a in zip(columns, allocation):
        value = mul(value, choices(p, e)[a])
    return value


def decomposed(factors):
    columns = []
    scale = 1
    for p, e in factors:
        if p % 4 == 1:
            columns.append((p, e))
        elif e % 2:
            return [], 0
        else:
            scale *= p**(e//2)
    return columns, scale


def direct_allocations(factors):
    columns, scale = decomposed(factors)
    if scale:
        for allocation in product(*(range(e+1) for _, e in columns)):
            yield gaussian_product(columns, allocation, scale)


def selected(z, binary, odd):
    x, y = z
    return y % odd == 0 and (y-binary*x) % (4*binary) == 0


def normalized(z):
    return abs(z[0]), abs(z[1])


def strip(factors, odd):
    content = 1
    reduced = []
    for p, e in factors:
        j = 0
        while odd % p == 0 and 2*j < e:
            if 2*j+1 == e:
                return None
            odd //= p
            content *= p
            j += 1
        if e > 2*j:
            reduced.append((p, e-2*j))
    return reduced, content, odd


@cache
def character(p, q):
    a, b = split_prime(q)
    inverse = pow(q, -1, p)
    value = ((a*a-b*b)*inverse % p, 2*a*b*inverse % p)
    bit = int(pow(q, (p-1)//2, p) != 1)
    order = p-1 if p % 4 == 1 else p+1
    assert power(value, order//2, p) == ((-1)**bit % p, 0)
    return value, bit


def local_rows(columns, odd):
    for p, _ in prime_powers(odd):
        order = p-1 if p % 4 == 1 else p+1
        entries = [character(p, q) for q, _ in columns]
        mask = sum(bit << i for i, (_, bit) in enumerate(entries))
        yield p, order, [u for u, _ in entries], mask


def bit_system(rows, columns, lower, bit, active, binary):
    if 4*bit <= binary:
        modulus = 8*bit
        value = 1, 0
        mask = 0
        for i, ((q, e), a) in enumerate(zip(columns, lower)):
            u = power(split_prime(q), (e-2*a) % modulus, modulus)
            x, y = mul(value, u)
            value = x % modulus, y % modulus
            if q % 8 == 5:
                mask |= 1 << i
        delta = (value[1]*pow(value[0], -1, modulus)-binary) % modulus
        if delta % (4*bit):
            yield 0, 1
            return
        yield mask & active, int(delta != 0)
    for p, order, units, mask in rows:
        if order % (4*bit):
            continue
        value = 1, 0
        for u, (_, e), a in zip(units, columns, lower):
            exponent = ((e-2*a) % order)*(order//(4*bit)) % order
            x, y = mul(value, power(u, exponent, p))
            value = x % p, y % p
        if value not in ((1, 0), (p-1, 0)):
            yield 0, 1
            return
        yield mask & active, int(value[0] == p-1)


def solutions(equations, active, counts):
    pivots = {}
    for row, rhs in equations:
        counts["binary equations"] += 1
        while row:
            lead = row & -row
            if lead not in pivots:
                pivots[lead] = row ^ lead, rhs
                break
            known, value = pivots[lead]
            row ^= known ^ lead
            rhs ^= value
        if not row and rhs:
            counts["inconsistent"] += 1
            return
    free = active ^ sum(pivots)
    counts["unique bit layers"] += not free
    counts["free bit layers"] += bool(free)
    ordered = sorted(pivots, reverse=True)
    assignment = free
    while True:
        word = assignment
        for lead in ordered:
            row, rhs = pivots[lead]
            if ((word & row).bit_count() ^ rhs) & 1:
                word |= lead
        yield word
        if not assignment:
            break
        assignment = (assignment-1) & free


def solve(factors, binary, odd, counts, dyadic=True):
    data = strip(factors, odd)
    if data is None:
        counts["odd valuation failures"] += 1
        return set()
    reduced, content, modulus = data
    counts["content removals"] += content > 1
    columns, scale = decomposed(reduced)
    if not scale or not columns:
        counts["inert or scalar"] += 1
        return set()
    counts["reduced allocations"] += prod(e+1 for _, e in columns)
    rows = list(local_rows(columns, modulus))
    parity = sum((e % 2) << i for i, (_, e) in enumerate(columns))
    if any((mask & parity).bit_count() % 2 for _, _, _, mask in rows):
        counts["genus failures"] += 1
        return set()
    # An odd exponent allows exactly one choice in every conjugate pair.
    orient = parity & -parity
    partial = [(0,)*len(columns)]
    bit = 1
    while partial and bit <= max(e for _, e in columns):
        following = []
        for lower in partial:
            active = sum(1 << i for i, ((_, e), a) in enumerate(zip(columns, lower)) if a+bit <= e)
            if bit == 1:
                active &= ~orient
            equations = bit_system(rows, columns, lower, bit, active, binary if dyadic else 0)
            for word in solutions(equations, active, counts):
                following.append(tuple(a+bit*((word >> i) & 1) for i, a in enumerate(lower)))
        partial = following
        counts["partial allocations"] += len(partial)
        bit *= 2
    answers = set()
    counts["verified allocations"] += len(partial)
    for allocation in partial:
        z = gaussian_product(columns, allocation, scale*content)
        if selected(z, binary, odd) or (orient and selected(conjugate(z), binary, odd)):
            answers.add(normalized(z))
    return answers


def expand_row(rows, binary, odd):
    """Direct group-ring operand, with all admissible lifts of a nonunit row."""
    directions = [g for g in projective_directions(odd) if gcd(g[0]**2+g[1]**2, odd) == 1]
    result = Counter()
    for x, half_y in rows:
        y = 2*half_y
        slope = y*pow(x, -1, 4*binary) % (4*binary)
        for a, b in directions:
            if (x*b-y*a) % odd == 0:
                result[slope, a, b] += 1
    return result


def diagonal(left, right, binary, extra):
    period = (4 if extra else 2)*binary
    folded = Counter()
    for (slope, a, b), count in left.items():
        folded[slope % period, a, b] += count
    return sum(count*folded[(slope+binary) % period, a, b]
               for (slope, a, b), count in right.items())


def norm_cases():
    for a in range(7, 1024, 8):
        for spacing in ((16, 32, 48, 64, 80, 96) if a <= 511 else (512,)):
            slots = range(1, 1+isqrt((a*a-1)//2)//spacing, 2)
            if slots and all(gcd(a, spacing*s) == 1 for s in slots):
                yield a, spacing, slots


def cold_start():
    for helper in (factor, split_prime, choices, character, prime_powers):
        helper.cache_clear()


def single_pass(cases):
    counts = Counter()
    cold_start()
    start = process_time()
    answers = {}
    for a, spacing, slots in cases:
        level = spacing//2
        binary = level & -level
        odd = level//binary
        for s in slots:
            answers[a, spacing, s] = 0
        for b in range(5, a//2+1, 8):
            norm = b*(a-2*b)
            counts["norm pairs"] += 1
            if norm < level*level:
                continue
            counts["inside range"] += 1
            values = solve(factor(norm), binary, odd, counts)
            counts["multiple allocations"] += len(values) > 1
            for u, v in values:
                s = v//level
                assert s in slots and v == level*s and u*u+v*v == norm
                answers[a, spacing, s] += 1
    print("Single pass including recovery CPU", process_time()-start, factor.cache_info(), dict(counts))
    return answers


def run_blocks():
    cases = list(norm_cases())
    streamed = single_pass(cases)
    cold_start()
    counts = Counter()
    start = process_time()
    queries = {}
    for a, spacing, slots in cases:
        for j in slots:
            level = spacing*j//2
            binary = level & -level
            odd = level//binary
            total = 0
            for b in range(5, a//2+1, 8):
                first = a-2*b
                counts["norm pairs"] += 1
                if first*b < level**2:
                    continue
                counts["inside range"] += 1
                values = solve(factor(first*b), binary, odd, counts)
                total += len(values)
                counts["multiple allocations"] += len(values) > 1
            queries[a, spacing, j] = total
    solved = process_time()
    print("Block factorization counts", factor.cache_info(), split_prime.cache_info())
    answers = {}
    for a, spacing, slots in cases:
        for j in reversed(slots):
            value = queries[a, spacing, j]
            for s in range(3*j, slots.stop, 2*j):
                value -= answers[a, spacing, s]
                counts["subtractions"] += 1
            answers[a, spacing, j] = value
    recovered = process_time()
    assert answers == streamed
    for (a, spacing, j), count in answers.items():
        assert count == len(theta(a*a-2*(spacing*j)**2))
    compared = process_time()
    pairs = norm_pairs(1023)

    @cache
    def operand(degree, binary, odd):
        return expand_row(pairs[degree], binary, odd)

    for (a, spacing, j), target in queries.items():
        level = spacing*j//2
        binary = level & -level
        odd = level//binary
        value = 0
        for b in range(5, a//2+1, 8):
            first = a-2*b
            if not pairs[first] or not pairs[b]:
                continue
            left = operand(first, binary, odd)
            right = operand(b, binary, odd)
            hit = diagonal(left, right, binary, True)
            assert diagonal(left, right, binary, False) == 2*hit
            counts["group products"] += 1
            value += hit
            if hit and gcd(first*b, odd) > 1:
                counts["nonunit hits"] += hit
        assert value == target
    assert len(answers) == 526 and sum(c % 2 for c in answers.values()) == 209
    print("Blocks, labels, total count, odd, operand cache", len(cases), len(answers),
          sum(answers.values()), sum(c % 2 for c in answers.values()), operand.cache_info())
    print("Solver, recovery, direct check, group controls CPU", solved-start, recovered-solved,
          compared-recovered, process_time()-compared, dict(counts))


def hecke_checks():
    pairs = norm_pairs(255)
    counts = Counter()
    witness = None
    for a in range(5, 256, 8):
        for b in range(5, 256, 8):
            left = Counter()
            for x, y in pairs[a]:
                for u, v in pairs[b]:
                    z = mul((x, 2*y), (u, -2*v))
                    left[z if z[0] > 0 else (-z[0], -z[1])] += 1
            right = Counter()
            for d in range(1, gcd(a, b)+1, 2):
                if a % d or b % d:
                    continue
                norm = a*b//(d*d)
                for y in range(-isqrt(norm)//2, isqrt(norm)//2+1):
                    square = norm-4*y*y
                    if square > 0 and isqrt(square)**2 == square:
                        right[d*isqrt(square), 2*d*y] += 1 if d % 4 == 1 else -1
                if d == 1 and left != right:
                    counts["corrections needed"] += 1
                    if witness is None and left:
                        witness = a, b, dict(left), dict(right)
            assert left == right
            counts["products"] += 1
    print("Hecke checks", dict(counts), witness)


def allocation_cases():
    primes = [p for p in primes_through(97) if p % 4 == 1]
    moduli = (1, 5, 7, 9, 17, 23, 31, 41, 49, 119)
    for p, q in combinations(primes, 2):
        for i, j in product(range(1, 5), repeat=2):
            n = p**i*q**j
            if n % 8 == 1:
                for odd in moduli:
                    yield "pair", n, odd
    for triple in combinations(primes, 3):
        n = prod(triple)
        if n % 8 == 1:
            for odd in (7, 17, 119):
                yield "triple", n, odd
    for odd in moduli:
        for x in range(1, 128, 2):
            if gcd(x, odd) == 1:
                yield "planted", x*x+64*odd*odd, odd


def allocation_checks(dyadic):
    cases = list(allocation_cases())
    cold_start()
    start = process_time()
    factors = [factor(n) for _, n, _ in cases]
    factored = process_time()
    counts = Counter()
    answers = [solve(f, 8, odd, counts, dyadic) for f, (_, _, odd) in zip(factors, cases)]
    solved = process_time()
    for f, values, (kind, _, odd) in zip(factors, answers, cases):
        expected = set()
        for z in direct_allocations(f):
            counts["full allocations"] += 1
            if selected(z, 8, odd):
                expected.add(normalized(z))
        assert expected == values
        counts[kind] += 1
        counts[kind+" hits"] += len(values)
        if kind == "planted":
            assert values
    print("Dyadic, factor, solve, explicit verification CPU", dyadic, factored-start, solved-factored,
          process_time()-solved, factor.cache_info(), dict(counts))


if __name__ == "__main__":
    run_blocks()
    hecke_checks()
    allocation_checks(False)
    allocation_checks(True)

