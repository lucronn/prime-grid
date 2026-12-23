"""Exact last-branch cancellation and two-sided checks for signed diffusion."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_ordered import band, children, expand, functional, seeds
from proth_diffusion_slope import direct, known_point
from proth_diffusion_walk import EXPONENT


def fold(p, q):
    """Distance of q to an odd multiple of p."""
    return abs(q % (2*p)-p)


def tail_count(p, start, m, t):
    """Number of suffix addresses ending at q_final=2*m*t after a reset.

    start is |q-p| for the actual reset and fold(p,q) for its reference.
    For p odd and q even all tested t and starts are odd.
    """
    if m == 1:
        return int(t == start)
    if start < m*p:
        if t >= m*p:
            return 0
        return int((t-start) % (2*p) == 0) + int((t+start) % (2*p) == 0)
    count = 0
    for diff in (start-t, start+t):
        h, rem = divmod(diff, 2*p)
        count += int(rem == 0 and 0 <= h < m)
    return count


def corrections(states, m):
    """Subtract one periodic reference from every last-reset predecessor."""
    terms = Counter({(1, 1): -1})
    for (p, q, _), weight in states.items():
        if q > (m+1)*p:
            terms[p, q-p] -= weight
            terms[p, fold(p, q)] += weight
    return {key: c % 4 for key, c in terms.items() if c % 4}


def roots(d, k, m, p, leads):
    """Share each square test across all middles and starts for this p."""
    hits = Counter()
    for a, middles in leads.items():
        radicand = 4*d*m*m*p*p+a*p-(a*a << (2*k))
        if radicand < 0 or radicand % 8 != 1:
            continue
        root = isqrt(radicand)
        if root*root != radicand:
            continue
        for b in middles:
            for value in (root, -root):
                t, rem = divmod(value-2*m*p*b, a)
                if not rem and t > 0:
                    hits[t] += 1 if a > 0 else -1
    return hits


def last_reset(d, k, m, terms, leads):
    starts = {}
    for (p, start), coefficient in terms.items():
        starts.setdefault(p, []).append((start, coefficient))
    total = 0
    for p, entries in starts.items():
        for t, sign in roots(d, k, m, p, leads).items():
            for start, weight in entries:
                total += sign*weight*tail_count(p, start, m, t)
    return total % 4


def odd_leads(values):
    leads = {}
    for a, b, _ in values:
        if a % 2:
            leads.setdefault(a, []).append(b)
    return leads


def literal_suffix(state, length):
    paths = [children(state)[2]]
    for _ in range(length):
        paths = [child for parent in paths for child in children(parent)[:2]]
    return paths


def check_tails():
    paths = comparisons = high = 0
    states = {(1, 0, 4): 1}
    for k in range(1, 10):
        classes = Counter()
        for state, weight in states.items():
            p, q, s = state
            assert p*s-q*q == 4**k and max(p, s) <= 4**k
            classes[p, fold(p, q)] += weight
            for length in range(6):
                m = 1 << length
                start = abs(q-p)
                actual = literal_suffix(state, length)
                observed = Counter()
                for last_p, last_q, last_s in actual:
                    t, rem = divmod(last_q, 2*m)
                    assert not rem and t % 2 and last_s == 4*m*m*p
                    assert p*last_p == 4**k+t*t
                    observed[t] += 1
                assert sum(tail_count(p, start, m, t) for t in observed) == m
                for t, count in observed.items():
                    assert count == tail_count(p, start, m, t)
                high += int(start > m*p)
                comparisons += 1
                paths += m
        assert {key: w % 4 for key, w in classes.items() if w % 4} == {(1, 1): 1}
        states = expand(states)
    print("Suffix multisets, individual paths, outside periodic range", comparisons, paths, high)


def comparison():
    cases = groups = 0
    for d, limit in ((2, 7), (6, 7), (10, 7), (14, 7), (70, 7), (94, 5), (58, 14)):
        base = seeds(d)
        leads = odd_leads(base)
        levels = [{}, {(1, 0, 4): 1}]
        for r in range(2, limit+1):
            states = expand(levels[-1])
            levels.append(states)
            expected = Counter()
            distinct = set()
            for state, weight in states.items():
                s = state[2]
                k = r-((s & -s).bit_length()-1)//2
                expected[k] += weight*functional(base, state)
                distinct.add(s)
            total = band(d, r, base)
            assert total == expected[0] % 4
            for k in range(1, r):
                m = 1 << (r-k-1)
                terms = corrections(levels[k], m)
                if k <= r//2:
                    assert terms == {(1, 1): 3}
                value = last_reset(d, k, m, terms, leads)
                assert value == expected[k] % 4, (d, r, k, value, expected[k])
                total += value
                groups += 1
            n = 1+(4*d << (2*r))
            points = direct(n)
            assert total % 4 == 2*(len(points) % 2)
            if d == 58 and r in (5, 7, 10, 11, 12, 14):
                print("r, states, distinct s, points, mod 4, nonzero k",
                      r, len(states), len(distinct), len(points), total % 4,
                      sorted(k for k in expected if expected[k] % 4))
            if n == 385_025:
                assert len(points) == 3 and sum(gcd(x, y) == 1 for x, y in points) == 2
            if n == 237_569:
                assert {(abs(x), y) for x, y in points} == {(487, 20), (295, 388)}
            if d == 58 and r == 12:
                assert fmpz(n).is_prime() and total % 4 == 2
            cases += 1
    print("Full comparisons and individual last-reset groups", cases, groups)


def witness(d, r, point):
    """Follow the nonzero-weight parent of a supplied signed circle point."""
    x, y = point
    assert x % 4 == 1 and y % 4 == 0 and x*x+y*y == 1+(4*d << (2*r))
    a, b, c = (x+1)//2, y//4, (x-1)//8
    state = (1, 0, 4)
    word = []
    for k in range(1, r):
        p, q, s = state
        assert a*c > 0 and a*c+b*b == d << (2*(r-k))
        assert p*a+2*q*b-s*c == 1
        if b % 2 == 0:
            branch = 0
            b, c = b//2, c//4
        else:
            split = (a+2*b-c)//4
            if a*split < 0:
                branch = 1
                b, c = (a+b)//2, -split
                if q < s:
                    b = -b
            else:
                branch = 2
                a, b, c = -c, (b-c)//2, -split
                if q < p:
                    b = -b
        word.append(branch)
        state = children(state)[branch]
    assert (a, b, c) in seeds(d)
    assert functional({(a, b, c): 1}, state) == 1
    return word


def witness_checks():
    for r in (5, 12, 45):
        n = 1+(232 << (2*r))
        points = direct(n) if r < 45 else {known_point(93, 29)}
        for x, y in sorted(points):
            for middle in (y, -y):
                word = witness(58, r, (x, middle))
                resets = [i+1 for i, digit in enumerate(word) if digit == 2]
                print("Witness r, point, number of resets, first and last",
                      r, (x, middle), len(resets), resets[:1], resets[-1:])
    p = 3527
    assert fmpz(p).is_prime() and p % 4 == 3
    assert (1+29*pow(2, 2*1_359_129+3, p*p)) % (p*p) == 2586*p


def target():
    r = (EXPONENT-3)//2
    d = 58
    period = 120
    primes = (3, 5, 7, 11, 13, 17, 31, 41, 61, 97, 151, 241, 257, 331, 673)
    leads = odd_leads(seeds(d))
    # At k=1 the subtraction 4^k A^2 changes the odd square class mod 8.
    cases = {(a, k) for a in leads for k in range(period)
             if a % 8 == 1 or (k == 1 and a % 8 == 5)}
    initial = len(cases)
    for p in primes:
        assert fmpz(p).is_prime() and pow(4, period, p) == 1
        squares = {j*j % p for j in range(p)}
        cases = {(a, k) for a, k in cases
                 if (d*pow(4, r-k, p)+a-a*a*pow(4, k, p)) % p in squares}
    assert not cases
    # Independent pass from the signed divisors, testing Euler's criterion.
    divisors = {a for a in range(-d, d+1) if a % 2
                and any((d-b*b) % a == 0 for b in range(isqrt(d)+1))}
    assert divisors == leads.keys()
    checked = 0
    for a in divisors:
        for k in range(1, period+2):
            if (a-a*a*pow(4, k, 8)) % 8 == 1:
                assert any(pow(d*pow(4, r, p)*pow(4, -k, p)+a-a*a*pow(4, k, p),
                               (p-1)//2, p) == p-1 for p in reversed(primes))
            checked += 1
    print("Target k=1..r-1, classes after mod 8, independent cases", r-1, initial, checked)
    remainder_bits = 166_096_405  # proth_diffusion_cycles.prize_seeds()
    suffix = (remainder_bits-1-(d*d+d).bit_length())//4
    assert (d*d+d).bit_length()+4*suffix <= remainder_bits-1
    print("Last reset excluded through k, top prefix sufficient, suffix length",
          r//2, r-suffix, suffix)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    check_tails()
    comparison()
    witness_checks()
    target()
    print("CPU seconds", round(process_time()-start_time, 4))
