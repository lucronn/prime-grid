"""A reflected norm product with a built-in selector at three."""

from collections import Counter, defaultdict
from itertools import permutations, product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddideal import ideal_half, roots, tau
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


def eisenstein_pairs(limit):
    """Enumerate A,C of total Eisenstein norm at most limit."""
    bound = isqrt(4*limit//3)
    groups = defaultdict(list)
    for a in range(-bound, bound+1):
        for b in range(-bound, bound+1):
            w = a*a-a*b+b*b
            if w <= limit and w % 2:
                groups[w].append((a, b))
    counts = Counter()
    for w, first in groups.items():
        for t, second in groups.items():
            y = w+t
            if y > limit or y % 3 == 0:
                continue
            for a, b in first:
                for c, d in second:
                    x = 2*a*c-a*d-b*c+2*b*d+t-w
                    if x % 4 == 1:
                        row = 2*(a % 2)+b % 2
                        col = 2*(c % 2)+d % 2
                        assert row and col and row != col and x*x < 2*y*y
                        counts[y, x, row, col] += 1
    return counts


def signed_half(x, y):
    n = 2*y*y-x*x
    total = 0
    for h in divisors(gcd(x, y)):
        for t in divisors(n//(h*h)):
            z = h*h*t
            if z*z >= n:
                continue
            count = sum((x//h-e*(y//h)) % t == 0 for e in roots(t))
            total += count*((0, 1, -1)[z % 3]+(0, 1, -1)[(n//z) % 3])
    assert total % 2 == 0
    return total//2


def factor(limit):
    series = defaultdict(list)
    seen = set()
    for m in range(isqrt(limit)+1):
        remaining = limit-m*(m+1)
        if remaining < 0:
            break
        radius = isqrt(remaining)
        for r in range(-radius, radius+1):
            q = m*(m+1)+r*r
            s = (r*(r+2*m+1)-m*(m+1))//2
            a, b = 2*m+1, 2*r
            assert 4*q+1 == a*a+b*b and 8*s-1 == b*b+2*a*b-a*a
            assert (q, s) not in seen
            seen.add((q, s))
            series[q].append((s, r >= 0))
    return series


def coefficients(series, y):
    answer, wrong_sign, nonnegative = Counter(), Counter(), Counter()
    q = y//2-1
    for j in range(q//3+1):
        for s, keep_first in series.get(q-3*j, ()):
            for t, keep_second in series.get(j, ()):
                answer[s-3*t] += 1
                wrong_sign[s+3*t] += 1
                if keep_first and keep_second:
                    nonnegative[s-3*t] += 1
    return answer, wrong_sign, nonnegative


def folded(counts, modulus):
    result = Counter()
    for address, value in counts.items():
        result[address % modulus] += value
    return result


def check(series, direct, lo, hi):
    stats = Counter()
    orientations = list(permutations((1, 2, 3), 2))
    for y in range(lo, hi+1, 2):
        if y % 3 == 0:
            continue
        answer, wrong_sign, nonnegative = coefficients(series, y)
        expected = {}
        radius = isqrt(2*y*y)
        for x in range(1-4*((radius+1)//4), radius+1, 4):
            n = 2*y*y-x*x
            v = (x-1)//4
            actual = signed_half(x, y)
            expected[v] = actual
            assert answer[v] == actual
            assert all(direct[y, x, i, j] == 2*actual for i, j in orientations)
            stats["labels"] += 1
            stats["negative"] += x < 0
            stats["common"] += gcd(x, y) > 1
            if x % 3 == 0:
                assert actual == 0
                stats["rejected"] += 1
                continue
            assert n % 3 == 1
            assert (actual ^ ideal_half(x, y)[0]) & 1 == 0
            stats["ordinary changed"] += (actual ^ (tau(n)//2)) & 1
            prime = all(n % d for d in range(2, isqrt(n)+1))
            if prime:
                assert actual == 1
                stats["primes"] += 1
            elif actual % 2:
                assert sum(e % 2 for _, e in factors(n)) == 1
                stats["false"] += 1
        assert all(v in expected for v in answer)
        for k in (3, 5, 7, 9):
            modulus = 1 << (k-2)
            reference = folded(expected, modulus)
            measured = folded(answer, modulus)
            sign = folded(wrong_sign, modulus)
            one_side = folded(nonnegative, modulus)
            for v in range(modulus):
                assert reference[v] == measured[v]
                stats["bins"] += 1
                stats["zero count"] += measured[v] == 0
                stats["no reflection"] += (sign[v] ^ measured[v]) & 1
                stats["one side"] += (one_side[v] ^ measured[v]) & 1
                stats["both signs"] += measured[v] & 1
    assert min(stats.values()) > 0
    print("Centers", lo, hi, dict(stats))


def forms(a, b):
    return a*a+b*b, b*b+2*a*b-a*a


def combined(a, b, c, d):
    q, s = forms(a, b)
    r, t = forms(c, d)
    return q+3*r, s-3*t


def dyadic():
    checked = lifts = ignored = 0
    for m in (4, 8, 16, 32):
        table = {}
        for a in range(1, m, 4):
            for b in range(0, m, 2):
                q, s = forms(a, b)
                key = q % (2*m), s % (2*m)
                assert key not in table and q % 4 == 1 and s % 8 == 7
                table[key] = a, b
        assert len(table) == m*m//8
        for (q, s), (c, d) in table.items():
            a, b = table[-3*q % (2*m), (2+3*s) % (2*m)]
            row = a, b, c, d
            first, second = combined(*row)
            assert first % (2*m) == (second-2) % (2*m) == 0
            g = b-a, a+b, 3*(c-d), -3*(c+d)
            u, v = forms(g[0], g[1])
            w, z = forms(g[2], g[3])
            assert (3*u+w, 3*v-z) == (6*first, 6*second)
            checked += 1
            for t in product(range(2), repeat=4):
                shifted = tuple(r+m*k for r, k in zip(row, t))
                _, h = combined(*shifted)
                linear = sum(p*k for p, k in zip(g, t))
                predicted = linear+(m//2)*sum(t)
                assert (h-second-2*m*predicted) % (2*m*m) == 0
                lifts += 1
                ignored += (h-second-2*m*linear) % (2*m*m) != 0
    print("Matches, high lifts and missing-correction errors", checked, lifts, ignored)


def odd_counts():
    total = 0
    for p in (3, 5, 7, 11, 13):
        freq = Counter()
        for row in product(range(p), repeat=4):
            q, s = combined(*row)
            freq[q % p, s % p] += 1
            total += 1
        for q in range(1, p):
            assert sum(freq[q, s] for s in range(p)) == (p**3-p if p > 3 else 36)
            if p == 3:
                assert [freq[q, s] for s in range(3)] == [0, 18, 18]
            if p == 5:
                assert all(freq[q, s] == 24 for s in range(p))
    print("Odd field tuples", total)


def shells():
    series = factor(255)
    tested = 0
    for y in range(2, 513, 2):
        q = y//2-1
        count = sum(len(series.get(q-3*j, ()))*len(series.get(j, ()))
                    for j in range(q//3+1))
        t = y//2
        expected = sum(d for d in divisors(t) if (t//d) % 2 and d % 3)
        assert count == expected
        tested += 1
    print("Shell counts through 128 and 512", 64, tested-64)


def margins():
    k, h, t = 166490646, 55745323, 15000000
    assert h+1-1024*(100000-2048) < -44000000
    assert 125+4*(h+100000-t)-3*h < -3854500
    assert 2*h+54999925 > h+108648096+2*(1 << 20)-1
    assert 8+h+2+t+k//2-(h+108648096) < -10402760
    base = 3*2**.5/4
    upper = base*(1+1/(1 << 20))
    for n in (15817711, 126541686):
        print("Expected term interval", n, base*n, upper*n, "loss", upper*n/2**37)


if __name__ == "__main__":
    data = eisenstein_pairs(128)
    terms = factor(63)
    print("Direct orientations and tuples", len(data), sum(data.values()))
    check(terms, data, 2, 48)
    check(terms, data, 50, 128)
    dyadic()
    odd_counts()
    shells()
    margins()
