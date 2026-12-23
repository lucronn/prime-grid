"""Replace three prime pairs with six new primes without changing five power sums."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd, isqrt, prod

from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen_directions import windows
from prime_thirteen_moments import prime, sums
from structure import primes_through


def norm(a, b):
    return a*a+a*b+b*b


def multiply(z, w):
    # The norm of a+b*t for t²=t−1. Same convention as quaternion_product.
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c+b*d


@cache
def choices(p, e):
    if p % 3 == 2:
        assert e % 2 == 0
        return [(p**(e//2), 0)]
    if p == 3:
        result = (1, 0)
        for _ in range(e):
            result = multiply(result, (1, 1))
        return [result]
    a, b = next((a, b) for a in range(1, isqrt(p)+1)
                for b in range(a+1, isqrt(p)+1) if norm(a, b) == p)
    powers = [(1, 0)]
    for _ in range(e):
        powers.append(multiply(powers[-1], (a, b)))
    conjugates = [(u+v, -v) for u, v in reversed(powers)]
    return [multiply(u, v) for u, v in zip(powers, conjugates, strict=True)]


@cache
def distances(n):
    pieces = [choices(int(p), e) for p, e in fmpz(n).factor()]
    products = [(1, 0)]
    for piece in pieces:
        products = [multiply(z, w) for z in products for w in piece]
    answers = set()
    for a, b in products:
        assert norm(a, b) == n
        u, v, w = sorted((abs(a), abs(b), abs(a+b)))
        assert 0 < u < v and w == u+v and norm(u, v) == n
        answers.add((u, v, w))
    # None of these norms is a square or three times a square.
    assert 2*len(answers) == prod(map(len, pieces))
    return sorted(answers)


def pairs(pivot, triple):
    return {pivot+sign*x for x in triple for sign in (-1, 1)}


def triples(step):
    for a, b in combinations(range(1, 6), 2):
        if a+b <= 6:
            yield a*step, b*step, (a+b)*step


def hidden_tests(questions):
    divisors = primes_through(719)
    for limit in (1, 13, 719):
        screen = prod(p for p in divisors if p <= limit)
        all_sites, targets = Counter(), Counter()
        total, hit, asked, found = 0, 0, 0, 0
        expected = 0.0
        for pool, selected in questions:
            local, held = Counter(), Counter()
            for n, count in pool.items():
                if n < 2 or (n > limit and gcd(n, screen) != 1):
                    continue
                if n <= limit and not prime(n):
                    continue
                local[n] = count
                if selected[n]:
                    held[n] = selected[n]
            all_sites.update(local)
            targets.update(held)
            local_hits = sum(k for n, k in local.items() if prime(n))
            total += local.total()
            hit += local_hits
            asked += held.total()
            found += sum(k for n, k in held.items() if prime(n))
            if held:
                expected += held.total()*local_hits/local.total()
        print("Limit, all, five known, within-window expected hits", limit,
              (hit, total), (found, asked), round(expected, 3))
        print("Distinct", (sum(map(prime, all_sites)), len(all_sites)),
              (sum(map(prime, targets)), len(targets)))


def search():
    scores = Counter()
    out = []
    hits = set()
    seven = 0
    questions = []
    for first, step in windows():
        line = tuple(first+i*step for i in range(13))
        assert all(prime(n) for n in line)
        pool, selected = Counter(), Counter()
        questions.append((pool, selected))
        for original in triples(step):
            n = norm(*original[:2])
            options = distances(n)
            assert original in options
            t = original[-1]//step
            for index in range(t, 13-t):
                pivot = line[index]
                old = pairs(pivot, original)
                assert old <= set(line)
                for triple in options:
                    if triple == original:
                        continue
                    new = pairs(pivot, triple)
                    assert len(new) == 6 and not new.intersection(line)
                    if 7 in new:
                        seven += 1
                    if triple[0] % 7:
                        assert any(v % 7 == 0 for v in new)
                        if 7 not in new:
                            continue
                    pool.update(new)
                    missing = {x for x in new if not prime(x)}
                    count = 6-len(missing)
                    scores[count] += 1
                    if count >= 5:
                        selected.update(missing or new)
                    if count != 6:
                        continue
                    altered = tuple(sorted((set(line)-old) | new))
                    assert sums(line) == sums(altered)
                    assert sums(line, 6)[-1] != sums(altered, 6)[-1]
                    assert all(is_prime(x) for x in altered)
                    assert (line, altered) not in hits
                    hits.add((line, altered))
                    out.append((first, step, index+1, original, triple, sorted(old), sorted(new)))
    print("Allowed after seven, prime count histogram", sorted(scores.items()))
    print("Includes 7", seven, "changes", len(hits), "windows", len({line for line, _ in hits}),
          "distinct new lines", len({v for _, v in hits}))
    for hit in out:
        print("First, step, pivot row, old and new triples, removed and added primes", hit)
    hidden_tests(questions)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    search()
