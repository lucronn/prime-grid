"""Two-endpoint order tests, lifted relations and verification controls."""

from collections import Counter
from math import gcd, isqrt, lcm, prod
from subprocess import run
from sys import argv

from binary_rank import timed
from dyadic import N_BITS, prove
from dyadic_check import replay
from eta import BOUND
from orbit_binomial import batch
from overlap_check import factor
from structure import primes_through


def literal(n, a, length):
    value = pow(2, a, n)
    result = 1
    for _ in range(length):
        result = result*(value+1) % n
        value = value*value % n
    return gcd(n, result)


def endpoint(n, a, length):
    return gcd(n, pow(2, a << length, n)-1)


def quotient(n, a, length):
    return endpoint(n, a, length)//endpoint(n, a, 0)


def exact_order(n):
    value, order = 2, 1
    while value != 1:
        value = value*2 % n
        order += 1
    return order


def small_orders():
    primes = primes_through(65536)
    counts = Counter()
    for n in range(3, 512, 2):
        powers = [(p, exact_order(p**j)) for p, e in factor(n, primes) for j in range(1, e+1)]
        for a in range(1, 32, 2):
            for length in range(7):
                terms = [2**(a << j)+1 for j in range(length)]
                by_order = prod(p for p, d in powers if d % 2 == 0 and (a << length) % d == 0)
                answer = literal(n, a, length)
                assert answer == gcd(n, prod(terms)) == prod(gcd(n, t) for t in terms)
                assert answer == by_order == quotient(n, a, length)
                assert gcd(answer, endpoint(n, a, 0)) == 1
                counts["windows"] += 1
                counts["proper"] += 1 < answer < n
                counts["full"] += answer == n
                counts["repeated"] += any(answer % (p*p) == 0 for p, _ in powers)
    assert quotient(9, 3, 1) == 9
    for p in primes[1:]:
        d = p-1
        for q, _ in factor(d, primes):
            while d % q == 0 and pow(2, d//q, p) == 1:
                d //= q
        t = (p-1)//d
        assert pow(2, d, p) == 1
        if d % 2:
            assert t % 8 in (0, (-2*pow(d, -1, 8)) % 8)
        elif d % 4:
            assert t % 4 in (0, (d//2) % 4)
        elif d % 8 == 0:
            assert t % 2 == 0
        counts["residue checks"] += 1
    print("exact orders", dict(counts))


def compare():
    costs = Counter()
    with timed(costs, "common"):
        candidates = {}
        for n in (7, 9, 11):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        base = primes_through(64)
        pool = [v for v in candidates if all(v % p for p in base)]
    with timed(costs, "labels"):
        primes = primes_through(isqrt(max(pool)))
        expected = [v for v in pool if factor(v, primes) == [(v, 1)]]
    survivors = {"uniform": pool}
    with timed(costs, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        survivors["TF997"] = [v for v in pool if all(v == p or v % p for p in extra)]
    for source in ("lcm", "n"):
        for test in (literal, quotient, endpoint):
            name = source+" "+test.__name__
            with timed(costs, name):
                odd = lcm(*range(1, 10, 2))
                values = [test(v, odd if source == "lcm" else candidates[v][0], 5) for v in pool]
                survivors[name] = [v for v, g in zip(pool, values) if g == 1 or g == v]
        assert survivors[source+" literal"] == survivors[source+" quotient"]
    for name, selected in survivors.items():
        with timed(costs, name):
            hits = [v for v in selected if prove(*candidates[v])]
            assert all(replay(*candidates[v]) for v in hits)
        assert hits == expected
        print(name, "tests, primes, lift, ms", len(selected), len(hits),
              len(pool)/len(selected), (costs["common"]+costs[name])*1000)
    print("grid, pool, labels ms", len(candidates), len(pool), costs["labels"]*1000)


def lifted(odd, v, q, r, sign):
    difference = (odd**q << max(0, -r))+sign*(1 << max(0, r))
    if difference == 0:
        return (odd << v)-1
    return gcd(difference, odd*pow(2, v, abs(difference))-1)


def relations():
    counts = Counter()
    counterexample = None
    for v in range(5, 18):
        for odd in range(3, 32, 2):
            n = (odd << v)-1
            for q in range(1, 8):
                for r in range(-4, 5):
                    for sign in (-1, 1):
                        assert lifted(odd, v, q, r, sign) == gcd(n, 2**(q*v+r)+sign)
                        counts["relations"] += 1
            for a in range(1, v+1, 2):
                if v % a:
                    continue
                for length in range(1, 6):
                    direct = quotient(n, a, length)
                    upper = gcd(n, pow(odd, 2**length, n)-1)//gcd(n, odd-1)
                    if v % 2:
                        assert upper % direct == 0
                        assert a != v or upper == direct
                        if upper != direct:
                            counts["strict"] += 1
                            if counterexample is None:
                                counterexample = v, odd, a, length, direct, upper
                        counts["odd v"] += 1
                    else:
                        counts["even v mismatch"] += upper != direct
    assert counterexample is not None
    print("lift checks", dict(counts), "first strict", counterexample)


def screen(executable, rows):
    data = "".join(" ".join(map(str, row))+"\n" for row in rows)
    result = run([executable], input=data, text=True, capture_output=True, check=True)
    answers = [tuple(map(int, line.split())) for line in result.stdout.splitlines()]
    assert len(rows) == len(answers)
    return answers


def screen_controls(executable):
    rows = [(odd, v, width, 1) for v in range(5, 18)
            for odd in range(3, 32, 2) for width in (3, 5, v)]
    counts = Counter()
    for (odd, v, width, _), result in zip(rows, screen(executable, rows)):
        n = (odd << v)-1
        pairs = checks = hits = 0
        all_hits = set()
        retained = set()
        primes = [p for p, _ in factor(n, primes_through(isqrt(n)))]
        for q in range(width+1):
            for r in range(1-width, width):
                e = q*v+r
                if e <= 0 or (odd**q << max(0, -r)) >= 2**width:
                    continue
                pairs += 1
                for sign in (-1, 1):
                    g = gcd(2**e+sign, n)
                    factors = {p for p in primes if g % p == 0}
                    all_hits.update(factors)
                    if sign < 0 and q % 2 == r % 2 == 0:
                        continue
                    retained.update(factors)
                    checks += abs((odd**q << max(0, -r))+sign*(1 << max(0, r))) > 1
                    hits += g > 1
        assert result == (pairs, checks, 0, hits)
        assert retained == all_hits
        counts.update({"rows": 1, "pairs": pairs, "checks": checks, "hits": hits})
    print("GMP vs uncompressed powers", dict(counts))


def large(executable):
    # Both a=v and the lcm demonstration have odd a on these raw examples.
    costs = Counter()
    for source in ("lcm", "v"):
        with timed(costs, source):
            queries = []
            for k in (13, BOUND-3):
                a = N_BITS if source == "v" else lcm(*range(1, 10, 2))
                queries.extend((N_BITS, k, a << j, 1, -1) for j in (0, 5))
            answers = batch(executable, queries)
        for i, (n, k, a, _, _) in enumerate(queries[::2]):
            low, high = answers[2*i:2*i+2]
            assert low[1] == low[3] == high[1] == high[3] == 0
            with timed(costs, source+" reduced"):
                if source == "v":
                    bottom = lifted(k, n, 1, 0, -1)
                    top = lifted(k, n, 32, 0, -1)
                else:
                    bottom = lifted(k, n, 0, a, -1)
                    top = lifted(k, n, 0, a << 5, -1)
            assert (bottom, top) == (low[2], high[2])
            print(source, k, "lower, upper, ratio, maximum terminal bits",
                  bottom, top, top//bottom, max(low[-1], high[-1]))
    print("seconds, two windows each, GMP includes startup", dict(costs))


if __name__ == "__main__":
    if len(argv) != 3:
        raise SystemExit("Supply the orbit_window and orbit_binomial binary paths")
    small_orders()
    compare()
    relations()
    screen_controls(argv[1])
    large(argv[2])

