"""Nearby quadratic floors, exact triangular minors, and toy timing controls."""

from collections import Counter
from math import gcd, isqrt

from binary_rank import timed
from dyadic import N_BITS, prove
from dyadic_check import replay
from overlap_check import factor
from smooth import row_rank
from structure import primes_through


def census():
    totals = Counter()
    first = {}
    primes = primes_through(32)
    for n in range(7, 1024, 2):
        b = n.bit_length()
        long = 3*b-2
        short = 2*b
        c = (1 << long)//n
        small = (1 << short)//n
        base = n+1
        parts = factor(n, primes)
        hits = misses = 0
        for x in range(base//2):
            t = x*x-1
            root = t > 0 and t % n == 0
            low = (t*c) >> long
            high = (t*(c+1)) >> long
            assert (low, high) == (t//n-root, t//n)
            product = t*(base+1)
            assert product//(base*base) == low
            assert (product+base)//(base*base) == high
            u, v = divmod(t, base)
            assert (t > 0 and u+v == n) == root
            if root:
                assert 1 < gcd(n, x-1) < n and 1 < gcd(n, x+1) < n
            hits += root
            observed = ((t*small) >> short) ^ ((t*(small+1)) >> short)
            if observed & 1 != root:
                first.setdefault("point", (n, x))
                misses += 1
                totals["false negative"] += root
            totals["indices"] += 1
        assert hits+1 == 1 << (len(parts)-1)
        totals["inputs"] += 1
        totals["nontrivial roots"] += hits
        totals["short errors"] += misses
        totals["short wrong parity"] += misses % 2
        if misses % 2:
            first.setdefault("parity", n)
        if len(parts) == 1 and parts[0][1] > 1:
            totals["proper powers"] += 1
    print("literal half intervals", dict(totals), "first short errors", first)


def minors():
    totals = Counter()
    for h in (12, 13, 16, 17, 20):
        width = 1 << h
        m = 1 << (h//2)
        indices = range(m//4, 3*m//8+1)
        columns = [(width+2*a-1)//(2*a) for a in indices]
        assert min(columns) > 0 and max(columns) < width//2
        assert len(set(columns)) == len(columns)
        for k in (1, 4, 7, 64):
            n = 2*k*width*width-1
            precision = 3*n.bit_length()-2
            c = (1 << precision)//n
            lower = []
            upper = []
            for row, a in enumerate(indices):
                left = right = 0
                for col, j in enumerate(columns):
                    x = a+2*k*width*j
                    t = x*x-1
                    q, r = divmod(t, n)
                    assert r and q == 2*k*j*j+(row >= col)
                    left |= ((t*c >> precision) & 1) << col
                    right |= ((t*(c+1) >> precision) & 1) << col
                assert left == right == (1 << (row+1))-1
                lower.append(left)
                upper.append(right)
            assert row_rank(lower) == row_rank(upper) == len(indices)
            assert row_rank(x ^ y for x, y in zip(lower, upper)) == 0
            totals["minors"] += 1
            totals["entries"] += len(indices)**2
    h = (N_BITS-1)//2
    assert N_BITS == 2*h+1 and h//2-3 >= 83_000_000
    print("minor controls", dict(totals), "target dimension 2^e+1, e", h//2-3)


def dyadic(n):
    precision = 3*n.bit_length()-2
    c = (1 << precision)//n
    parity = 0
    for x in range((n+1)//2):
        t = x*x-1
        parity ^= ((t*c) ^ (t*(c+1))) >> precision
    return parity % 2 == 0


def shifted(n):
    base = n+1
    square = base*base
    parity = 0
    for x in range(base//2):
        product = (base+1)*(x*x-1)
        parity ^= product//square ^ (product+base)//square
    return parity % 2 == 0


def modular(n):
    return all((x*x-1) % n for x in range(2, (n+1)//2))


def folded(n, k):
    mask = (1 << n)-1
    modulus = (k << n)-1
    parity = 0
    for x in range(2, (modulus+1)//2):
        t = x*x-1
        first = (t >> n)+k*(t & mask)
        second = (first >> n)+k*(first & mask)
        parity ^= second == modulus
    return not parity


def odd_lifts(n, k):
    base = k << n
    modulus = base-1
    p = 1 << (n-1)
    low = {a*(a+1)//2 % p for a in range(p)}
    assert len(low) == p
    hits = set()
    for a in range(p):
        occupied = False
        for c in range(-(k//2), (k+1)//2):
            u = a+2*p*c
            if u < 0:
                u = -1-u
            t = u*(u+1)//2
            assert 0 <= u < k*p and t % p == a*(a+1)//2 % p
            assert (2*k*k*t-(k*a+c)*(k*(a+1)+c)) % modulus == 0
            product = (base+1)*t
            lower = product//(base*base//8)
            upper = (product+base//8)//(base*base//8)
            assert upper-lower == (t > 0 and t % modulus == 0)
            if upper != lower:
                assert not occupied
                occupied = True
                hits.add(min(2*u+1, modulus-2*u-1))
    return hits


def degree(n, support):
    """Binary Möbius transform, indexed by the subsets of a low word."""
    values = bytearray(1 << n)
    for x in support:
        values[x] = 1
    for bit in range(n):
        step = 1 << bit
        for i in range(step, len(values), step*2):
            for j in range(i, i+step):
                values[j] ^= values[j-step]
    return max(i.bit_count() for i, bit in enumerate(values) if bit)


def joint_checks(candidates, pool):
    totals = Counter()
    seen = set()
    for v in pool:
        n, k = candidates[v]
        roots = {x for x in range(2, (v+1)//2) if (x*x-1) % v == 0}
        assert roots == odd_lifts(n, k)
        assert roots.isdisjoint(seen)
        seen.update(roots)
        blocks = {}
        for x in roots:
            high, low = divmod(x, 1 << (n-1))
            blocks.setdefault(high, []).append(low)
        for support in blocks.values():
            d = degree(n-1, support)
            assert len(support) >= 1 << (n-1-d)
            totals["nonempty blocks"] += 1
            totals["full degree"] += d == n-1
        totals["roots"] += len(roots)
        totals["low words"] += 1 << (n-1)
    print("odd lift and Boolean degree controls", dict(totals))


def compare():
    costs = Counter()
    with timed(costs, "common"):
        candidates = {}
        base = primes_through(64)
        for n in range(7, 12, 2):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        pool = [v for v in candidates if all(v % p for p in base)]
    with timed(costs, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        deep = [v for v in pool if all(v == p or v % p for p in extra)]
    with timed(costs, "labels"):
        primes = primes_through(isqrt(max(pool)))
        positive = [v for v in pool if factor(v, primes) == [(v, 1)]]
    print("raw, TF64, prime, total positions",
          len(candidates), len(pool), len(positive), sum((v+1)//2 for v in pool))
    kept = {"uniform": pool, "TF997": deep}
    for screen in (modular, dyadic, shifted):
        with timed(costs, screen.__name__):
            kept[screen.__name__] = [v for v in pool if screen(v)]
        assert kept[screen.__name__] == positive
    with timed(costs, "folded"):
        kept["folded"] = [v for v in pool if folded(*candidates[v])]
    assert kept["folded"] == positive
    for name, selected in kept.items():
        with timed(costs, name):
            hits = [v for v in selected if prove(*candidates[v])]
            assert all(replay(*candidates[v]) for v in hits)
        assert hits == positive
        print(name, "tests, hits, lift, seconds", len(selected), len(hits),
              len(pool)/len(selected), costs[name]+costs["common"])
    print("phase seconds", dict(costs))
    joint_checks(candidates, pool)


if __name__ == "__main__":
    census()
    minors()
    compare()
