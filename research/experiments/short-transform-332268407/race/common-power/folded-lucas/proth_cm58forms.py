"""Unweighted norm counts modulo three for the CM conductor test."""

from collections import Counter, deque
from itertools import product
from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz

from proth_cm58 import principal_depth
from proth_diffusion_fareywhole import divisors, lift


FORMS = (2, 232, 928, 3712, 14848)


def gate(counts):
    a, _, h1, h2, h3 = counts
    return a % 3 != 0 and all((x-a) % 3 == 0 for x in (h1, h2, h3))


def literal(n, d):
    count = 0
    for y in range(1, isqrt(n//d)+1):
        sq = n-d*y*y
        count += isqrt(sq)**2 == sq
    return count


def cornacchia(n, d, factors):
    """Enumerate primitive points from both square roots at each factor."""
    roots, modulus = [0], 1
    for p, e in factors:
        assert e == 1 and d % p
        if fmpz(-d).jacobi(p) != 1:
            return set()
        r = int(fmpz(-d % p).sqrtmod(p))
        inverse = pow(modulus, -1, p)
        roots = [x+modulus*((y-x)*inverse % p) for x in roots for y in (r, -r)]
        modulus *= p
    assert modulus == n
    result = set()
    for x in roots:
        a = n
        while x*x > n:
            a, x = x, a % x
        square, rem = divmod(n-x*x, d)
        y = isqrt(square)
        if not rem and y*y == square:
            assert x > 0 and y > 0
            result.add((x, y))
    return result


def evaluate(S, direct=False, roots=False):
    n = 1+58*S*S
    factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
    assert prod(p**e for p, e in factors) == n
    tau = prod(e+1 for p, e in factors)
    a = prod(e+1 if p % 8 in (1, 3) else int(e % 2 == 0) for p, e in factors)
    signed = prod(e+1 if p % 4 == 1 else int(e % 2 == 0) for p, e in factors)
    h = [0]*4
    for d in divisors(factors):
        if d*d >= n:
            continue
        y = S if d == 1 else lift(S, d)[1]
        for j in range(4):
            h[j] += y % (2 << j) == 0
    counts = (a//2, *h)
    assert a % 2 == 0 and 2*h[0] == tau and 4*h[1] == tau+signed
    good = all(principal_depth(p, S) >= 3 for p, _ in factors)
    if max(e for _, e in factors) <= 3:
        assert gate(counts) == (good and all(e % 2 for _, e in factors))
    if direct:
        assert counts == tuple(literal(n, d) for d in FORMS)
    if roots:
        sets = [cornacchia(n, d, factors) for d in FORMS]
        assert counts == tuple(map(len, sets))
        print("u=12, i, factors, A points, H0 points, counts", (S//4096-3073)//6,
              factors, sorted(sets[0]), sorted(sets[1]), counts)
    return counts, factors, good


def scan():
    start = process_time()
    direct = 0
    for u in (4, 5, 6):
        for i in range(24):
            evaluate((1+6*i) << u, direct=True)
            direct += 1
    print("Direct labels, counts, seconds", direct, direct*len(FORMS), process_time()-start)
    for i in (1203, 1369):
        evaluate((3073+6*i) << 12, roots=True)
    stats = Counter()
    words = set()
    start = process_time()
    for i in range(11_071):
        counts, factors, good = evaluate((3073+6*i) << 9)
        prime = len(factors) == 1 and factors[0][1] == 1
        assert not prime or gate(counts)
        stats["prime"] += prime
        stats["CM pass"] += good
        stats["trit pass"] += gate(counts)
        stats["disagreements"] += good != gate(counts)
        if all(e == 1 for p, e in factors):
            words.add(tuple(c*counts[1] % 3 for c in counts))
    print("Reduced labels, normalized squarefree words, seconds",
          dict(stats), len(words), process_time()-start)


def signatures(allow_squares):
    """Close the divisor polynomial over the two genus classes and eight phases."""
    start = (0, 0, 1, (1, 0, 0, 0, 0, 0, 0, 0), True)
    seen = {start}
    todo = deque([start])
    completed = set()
    while todo:
        genus, phase, a, row, good = todo.popleft()
        if genus == phase == 0:
            counts = (2*a % 3, *(2*sum(row[::2**j]) % 3 for j in range(4)))
            assert gate(counts) == good
            completed.add(counts)
        for g, b in product(range(2), range(8)):
            sums = tuple((x+row[i-b]) % 3 for i, x in enumerate(row))
            for e in range(1, 3 if allow_squares else 2):
                if e == 2:
                    sums = tuple((x+row[(i-2*b) % 8]) % 3 for i, x in enumerate(sums))
                genus_factor = e-1 if g else e+1
                next_state = ((genus+g*e) % 2, (phase+b*e) % 8,
                              a*genus_factor % 3, sums, good and not (g or b or e == 2))
                if next_state not in seen:
                    todo.append(next_state)
                    seen.add(next_state)
    return completed, len(seen)


def closure():
    squarefree, size = signatures(False)
    normalized = {tuple(x*w[1] % 3 for x in w) for w in squarefree}
    phases = sorted({v[2:] for v in normalized})
    assert len(normalized) == 28 and len(phases) == 14
    print("Squarefree states, normalized words, phase patterns", size, len(normalized), phases)
    full, size = signatures(True)
    visible = {(a, h1, h2, h3) for a, h0, h1, h2, h3 in full}
    failures = visible-{(1,)*4, (2,)*4}
    lines = 0
    for v in product(range(3), repeat=4):
        if next((x for x in v if x), 0) != 1:
            continue
        assert any(tuple((1+t*x) % 3 for x in v) in failures for t in (1, 2))
        lines += 1
    print("With squares, states, five counts, four visible, obstructed directions",
          size, len(full), len(visible), lines)


def forcing(u, square):
    conditions = [(p, c*pow(29, -1, p) % p) for p, c in ((31, 1), (37, 2), (61, 4))]
    powers = [(31, 1), (37, 1), (61, 1)]
    if square:
        conditions.append((59**2, 1+59*30))
        powers.append((59, 2))
    for signs in product((1, -1), repeat=len(conditions)):
        first, period = 0, 1
        for sign, (m, root) in zip(signs, conditions):
            index = (sign*root*pow(2, -u, m)-3073)*pow(6, -1, m) % m
            first += period*((index-first)*pow(period, -1, m) % m)
            period *= m
        for i in range(first, 2**26, period):
            s = 3073+6*i
            ok = True
            for p, e in powers:
                modulus = p**(e+1)
                residue = (1+58*s*s*pow(2, 2*u, modulus)) % modulus
                assert residue % p**e == 0
                ok = ok and residue != 0
            if ok:
                yield i


def forced_checks():
    for u in (12, 166_096_403):
        for square in (False, True):
            cases = sorted(forcing(u, square))
            assert len(cases) == len(set(cases))
            print("Forced", u, square, len(cases), cases[:8])
            if u == 12:
                for i in cases[:6]:
                    counts, factors, _ = evaluate((3073+6*i) << u)
                    tau = prod(e+1 for _, e in factors)
                    assert counts == (0, tau//2, tau//4, tau//8, tau//16)
                    if square:
                        assert all(x % 3 == 0 for x in counts)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    scan()
    closure()
    forced_checks()
    print("Total CPU", round(process_time()-start, 6))
