"""Check compressed symbols, depressed cubics and all small cross-isomorphisms."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt

from binary_rank import timed
from cubic_resolvent import compressed, global_code, local
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


Y = (0, 1, 0)


def multiply(a, b, h, n):
    """Multiply polynomials modulo Y^3-3Y-h."""
    v, w, x = a
    r, s, t = b
    high = w*t+x*s
    top = x*t
    return ((v*r+h*high) % n, (v*s+w*r+3*high+h*top) % n,
            (v*t+w*s+x*r+3*top) % n)


def power_y(h, n):
    value = (1, 0, 0)
    for bit in bin(n)[2:]:
        value = multiply(value, value, h, n)
        if bit == "1":
            value = multiply(value, Y, h, n)
    return value


def compose(coeffs, z, h, n):
    a, b, c = coeffs
    square = multiply(z, z, h, n)
    return tuple(((a if i == 0 else 0)+b*z[i]+c*square[i]) % n for i in range(3))


def parameter(x, t, n):
    divisor = (x*x+3*t*t) % n
    h = 2*(x*x-3*t*t)*pow(divisor, -1, n) % n
    return h, divisor


def action(x, t, h, divisor, code, n):
    if code == 0:
        return Y
    sign = 1 if code == 1 else -1
    scale = -sign*6*t*x*pow(divisor*(4-h*h), -1, n) % n
    return (-4*scale % n, (-pow(2, -1, n)-h*scale) % n, 2*scale % n)


def image_parameter(z, h, n):
    cube = multiply(multiply(z, z, h, n), z, h, n)
    return tuple((v-3*u) % n for v, u in zip(cube, z))


def cross():
    checks = Counter()
    for p in primes_through(43)[2:]:
        parameters = {}
        for t in range(1, p):
            if (1+3*t*t) % p == 0:
                continue
            h, divisor = parameter(1, t, p)
            code = local((1+t, 2*t), p)
            sigma = action(1, t, h, divisor, code, p)
            assert sigma == power_y(h, p)
            parameters[h] = sigma
        for s, sigma in parameters.items():
            hits = Counter()
            for b, c in product(range(p), repeat=2):
                # An isomorphism preserves trace, so the constant term is forced.
                z = (-2*c % p, b, c)
                t, v, w = image_parameter(z, s, p)
                checks["trace candidates"] += 1
                if v or w or t not in parameters:
                    continue
                square = multiply(z, z, s, p)
                if (b*square[2]-c*square[1]) % p == 0:
                    continue
                assert compose(z, sigma, s, p) == compose(parameters[t], z, s, p)
                hits[t] += 1
            for t, tau in parameters.items():
                expected = 6 if sigma == tau == Y else 3 if sigma != Y and tau != Y else 0
                assert hits[t] == expected
                checks["ordered pairs"] += 1
                checks[f"maps={expected}"] += 1
                checks["isomorphisms"] += expected
    print("cross-algebra", dict(checks))


def verify(values, labels, pool):
    counts = Counter()
    tables = {}
    for number, (n, k) in values.items():
        x = 1 << ((n-1)//2)
        parts = labels[number]
        prime = parts == [(number, 1)]
        for t in range(33):
            z = (x+t, 2*t)
            code, common = compressed(n, k, t)
            assert common == gcd(x*x+3*t*t, number)
            assert code == global_code(z, parts)
            counts["compressions"] += 1
            if number in pool:
                counts["screened"] += 1
            if t == 0:
                assert code == 0
                counts["constant"] += 1
                continue
            if common != 1:
                counts["singular gcd"] += 1
            for p, exponent in parts:
                if not t % p or (x*x+3*t*t) % p == 0:
                    continue
                h, divisor = parameter(x, t, p)
                if p not in tables:
                    roots = bytearray(p)
                    for a in range(p):
                        roots[(a*a*a-3*a) % p] += 1
                    tables[p] = roots
                label = local(z, p)
                assert tables[p][h] == (0 if label else 3)
                assert power_y(h, p) == action(x, t, h, divisor, label, p)
                counts["split" if p % 3 == 1 else "inert"] += 1
                counts["repeated prime"] += exponent > 1
            if common != 1 or gcd(t, number) != 1:
                continue
            h, divisor = parameter(x, t, number)
            for j in range(3):
                sigma = action(x, t, h, divisor, j, number)
                assert image_parameter(sigma, h, number) == (h, 0, 0)
                square = compose(sigma, sigma, h, number)
                assert compose(square, sigma, h, number) == Y
                counts["automorphisms"] += 1
            prediction = action(x, t, h, divisor, code, number)
            matches = prediction == power_y(h, number)
            assert matches or not prime
            counts["prime predictions" if prime else "composite predictions"] += 1
            counts["matches on composites"] += not prime and matches
    print("direct checks", dict(counts), "root sites", sum(tables))


def compare():
    cost = Counter()
    with timed(cost, "common"):
        values = {}
        for n in (7, 9, 11):
            for k in range(1, 65, 3):
                values.setdefault((k << n)-1, (n, k))
        trial = primes_through(64)
        pool = [value for value in values if all(value % p for p in trial)]
    with timed(cost, "labels"):
        primes = primes_through(isqrt(max(values)))
        labels = {v: factor(v, primes) for v in values}
        truth = [v for v in pool if labels[v] == [(v, 1)]]
    with timed(cost, "checks"):
        verify(values, labels, pool)
    kept = {"uniform": pool}
    with timed(cost, "TF997"):
        more = [p for p in primes_through(997) if p > 64]
        kept["TF997"] = [v for v in pool if all(v == p or v % p for p in more)]
    with timed(cost, "global"):
        kept["global"] = [v for v in pool if compressed(*values[v], 1)[0]]
    with timed(cost, "local"):
        primes = primes_through(isqrt(max(pool)))
        kept["local"] = []
        for v in pool:
            n, _ = values[v]
            x = 1 << ((n-1)//2)
            if all(local((x+1, 2), p) for p, _ in factor(v, primes)):
                kept["local"].append(v)
    for name, selected in kept.items():
        with timed(cost, name):
            hits = [v for v in selected if prove(*values[v])]
            assert all(replay(*values[v]) for v in hits)
        assert hits == [v for v in selected if v in truth]
        recall = len(hits)/len(truth)
        print(name, "tests primes recall lift ms", len(selected), len(hits), recall,
              recall*len(pool)/len(selected), 1000*(cost["common"]+cost[name]),
              "misses", sorted(set(truth)-set(hits)))
    diagnostics = defaultdict(Counter)
    with timed(cost, "checks"):
        for v in pool:
            n, k = values[v]
            x = 1 << ((n-1)//2)
            counts = diagnostics["prime" if v in truth else "composite"]
            for t in range(1, 22):
                label, _ = compressed(n, k, t)
                exact = all(local((x+t, 2*t), p) for p, _ in labels[v])
                counts["singular"] += label is None
                counts["all local nonzero"] += exact
                counts["global nonzero"] += bool(label)
                counts["disagree"] += bool(label) != exact
    print("raw, screened, label and check ms", len(values), len(pool),
          1000*cost["labels"], 1000*cost["checks"])
    print("21 parameters", {k: dict(v) for k, v in diagnostics.items()})


if __name__ == "__main__":
    cross()
    compare()
