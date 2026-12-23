"""Check auxiliary square projections, chunked CRT joins and the large-input margins."""

from collections import Counter, defaultdict
from itertools import islice, product
from math import gcd, isqrt, prod

from gfn_aligned_supply import prime_count
from gfn_theta_line_circle_unit import edges, scan, successors


def weights(primes):
    modulus = prod(primes)
    return [modulus//p*pow(modulus//p, -1, p) for p in primes]


def mixed_check(primes):
    """Independent local sums, including N=0 at each added prime."""
    checks = singular = 0
    for p in primes:
        squares = {j*j % p for j in range(p)}
        allowed = [sum((2*u*u-t) % p in squares for u in range(p)) for t in range(p)]
        assert sum(allowed) == p*(p+1)//2
        total = 0
        for n in range(p):
            amount = sum(allowed[(2*a*a-c*c)*n % p] for a, c in product(range(p), repeat=2))
            if n == 1:
                assert 2*amount <= p*(p+1)**2
            if n == 0:
                singular += 2*amount > p*(p+1)**2
            total += amount
            checks += 1
        assert 2*total <= p**3*(p+3)
    assert singular
    print("Local mixed sums, singular failures of the unit estimate", checks, singular)


def compatible_pairs(head, tail, t):
    """Generate auxiliary label and full projected coordinate by local admissible tuples."""
    moduli = head+tail
    modulus = prod(moduli)
    lifts = weights(moduli)
    extra = weights(tail)
    groups = []
    for j, p in enumerate(moduli):
        squares = {v*v % p for v in range(p)}
        if j < len(head):
            choices = [(0, lifts[j]*u) for u in range(p) if (2*u*u-t) % p in squares]
        else:
            choices = [(extra[j-len(head)]*(2*u*u-sq), lifts[j]*u)
                       for u in range(p) for sq in squares]
        groups.append(choices)
    for items in product(*groups):
        yield sum(x for x, _ in items) % prod(tail), sum(y for _, y in items) % modulus


def direction_residues(head, n, t):
    """All compatible directions, without dividing by N."""
    groups = []
    for p, lift in zip(head, weights(head)):
        groups.append([(lift*a, lift*c) for a, c in product(range(p), repeat=2)
                       if ((2*a*a-c*c)*n-t) % p == 0])
    g = prod(head)
    for items in product(*groups):
        yield sum(x for x, _ in items) % g, sum(y for _, y in items) % g


def check_table(head, tail, capacity, order, targets):
    g, r = prod(head), prod(tail)
    modulus = g*r
    squares = {i*i % modulus for i in range(modulus)}
    counters = Counter()
    emitted = [defaultdict(list) for _ in targets]
    mixed = [0]*len(targets)
    for t in range(g):
        iterator = compatible_pairs(head, tail, t)
        seen = set()
        directions = [list(direction_residues(head, n, t)) for n in targets]
        chunks = 0
        while part := list(islice(iterator, capacity)):
            chunks += 1
            lists = defaultdict(list)
            for label, u in sorted(part):
                assert (label, u) not in seen
                seen.add((label, u))
                lists[label].append(u)
            for j, n in enumerate(targets):
                if chunks > 1:
                    counters["repeat"] += len(directions[j])
                for ra, rc in directions[j]:
                    for a in range(ra or g, order+1, g):
                        for c in range(rc, a+1, g):
                            if gcd(a, c) != 1:
                                continue
                            target = (2*a*a-c*c)*n
                            assert target % g == t
                            allowed = lists.get(target % r)
                            if not allowed:
                                counters["empty"] += 1
                                continue
                            emitted[j][a, c].append(allowed)
        counters["pairs"] += len(seen)
        for j, row in enumerate(directions):
            mixed[j] += len(row)*len(seen)
        # Compare to the full unchunked product, including rows with no direction.
        assert seen == {(d % r, u) for d in range(t, modulus, g) for u in range(modulus)
                        if (2*u*u-d) % modulus in squares}
    assert counters["pairs"] == prod(p*(p+1)//2 for p in head+tail)
    assert counters["pairs"] < modulus**2
    for j, n in enumerate(targets):
        direct_mixed = 1
        for p in head:
            sq = {v*v % p for v in range(p)}
            direct_mixed *= sum((2*u*u-(2*a*a-c*c)*n) % p in sq
                                for a, c, u in product(range(p), repeat=3))
        assert mixed[j] == direct_mixed*prod(p*(p+1)//2 for p in tail)
        prepared = []
        for a in range(1, order+1):
            for c in range(a+1):
                if gcd(a, c) != 1:
                    continue
                delta = 2*a*a-c*c
                pieces = emitted[j][a, c]
                allowed = sorted(u for row in pieces for u in row)
                expected = [u for u in range(modulus) if (2*u*u-delta*n) % modulus in squares]
                assert allowed == expected
                counters["wrong"] += any((2*u*u-delta) % modulus not in squares for u in allowed)
                if a <= 3:
                    for lo, hi in ((-11, 2*modulus+3), (modulus-3, modulus+9)):
                        actual = sorted(u for row in pieces for u in successors(lo, hi, modulus, row))
                        assert actual == [u for u in range(lo, hi+1)
                                          if (2*u*u-delta*n) % modulus in squares]
                        counters["wrap"] += 1
                prepared.extend((a, c, edges(a, c, order), row) for row in pieces)
                counters["directions"] += 1
        hits, tests, *_ = scan(n, order, modulus, prepared)
        literal = set()
        for y in range(1, isqrt(n//2)+1):
            x = isqrt(n+2*y*y)
            if 2*y < x and x*x-2*y*y == n:
                literal.add((x, y))
        assert hits == literal
        counters["points"] += len(hits)
        counters["trials"] += tests
        counters["nonunit"] += gcd(n, modulus) > 1
    return counters


def small_cases():
    total = Counter()
    for head, tail, capacity, order, starts in (
        ((5,), (7,), 13, 6, range(7)),
        ((5,), (7, 11), 223, 8, (0, 1, 5)),
        ((5, 7), (11,), 511, 36, (0, 1, 2, 5)),
    ):
        targets = [1+(5 << 9)*(1+6*j)*k for j in starts for k in (1, 4)]
        if prod(head+tail) == 35:
            targets.extend((41**2, 41**3, 7**4))
        result = check_table(head, tail, capacity, order, targets)
        assert result["repeat"] and result["wrong"], result
        total.update(result)
        print("G, R, targets, compatible pairs, dense pairs",
              prod(head), prod(tail), len(targets), result["pairs"], prod(head+tail)**2)
        print("Empty queries", result["empty"])
    assert total["nonunit"] and total["points"] and total["empty"]
    print("Toy totals", dict(total))


def margins():
    before, after = prime_count(2**25), prime_count(39_000_000)
    extra = 291_000
    assert before == 2_063_689 and after-before >= extra and 39_000_000**4 < 2**101
    count = before-2+extra
    q_low, q_high = 25*extra, 101*extra//4
    wheel_low, wheel_high = 48_402_916+q_low, 48_402_919+q_high
    b, x, chunk = 54_580_611, 166_096_418, 54_566_300
    assert b < wheel_low and wheel_high == 55_750_669
    lower2 = 2*(2+224_000_000+wheel_low)-3*332_192_835
    upper2 = 2*(4+224_000_000+wheel_high+50+b)-3*332_192_808
    assert lower2 > -2*218_700_000 and upper2 < -2*163_900_000
    width = 171_700_000-q_high-1
    assert 218_700_000//2-width < -54_900_010
    assert (54_000_000-163_900_000)//2 < -54_900_010
    assert wheel_high-53_900_000 < x-3*b
    assert 19**6 < 2**26 and 19**9 < 2**39
    assert 3*extra*2 < 2**25
    assert 48_402_919+26+2*extra < b
    assert x-count+32 < 3*b-60
    assert 2*wheel_high-count+30-(b-26)-chunk <= -204
    assert 2*wheel_low > 109_161_260
    assert 2*b+23+5 < 109_161_260
    print("Prime counts, phase bounds, complete setup log ceiling, repeated cost margin",
          before, after, lower2/2, upper2/2, 2*wheel_high-count+13,
          chunk+b-26-2*wheel_high+count-30)


if __name__ == "__main__":
    mixed_check((5, 7, 11, 13, 17, 19))
    small_cases()
    margins()
