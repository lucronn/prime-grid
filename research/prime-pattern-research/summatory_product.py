"""Exact weighted prefixes, adjacent hyperbola quotients and their small controls."""

from collections import Counter
from math import isqrt, prod

from binary_rank import timed
from divisor_product import combine, decode, fields, power_product, project, stream
from inverse_block import certify, fibonacci_replay
from primitive import divisors
from quotient_rank import polynomial_degree
from word_sigma import blocks


def primary_table(q):
    """Prefix of (d/q) log(d^(q-1)) modulo q², and the two first-order corrections."""
    square = q*q
    half = pow(2, -1, square)
    log_prefix = [0]
    wilson = [0]
    harmonic = [0]
    for i in range(1, q):
        f = (pow(i, q-1, q**3)-1)//q
        term = i*(f-q*f*f*half)
        log_prefix.append((log_prefix[-1]+term) % square)
        wilson.append((wilson[-1]+f) % q)
        harmonic.append((harmonic[-1]+pow(i, -1, q)) % q)
    assert 2*log_prefix[-1] % square == ((q-1)**2+q*wilson[-1]) % square
    assert harmonic[-1] == 0
    for r in range(q):
        reflected = (log_prefix[-1]+log_prefix[r]-q*wilson[r]-(q-1)*r
                     +q*(q-1)*half*harmonic[r])
        assert log_prefix[q-1-r] == reflected % square
        assert wilson[q-1-r] == (wilson[-1]-wilson[r]-harmonic[r]) % q
        assert harmonic[q-1-r] == harmonic[r]
    return log_prefix, wilson, harmonic


def primary(x, q, table):
    a, w, h = table
    u, r = divmod(x, q)
    half = pow(2, -1, q**3)
    value = (a[r]+u*u*a[-1]+q*u*w[r]+(q-1)*u*r+q*(q-1)*u*u*half*h[r]) % (q*q)
    return (1+q*value+q*q*value*value*half) % (q**3)


def auxiliary_table(p, m):
    values, bases = [1], [1]
    for i in range(1, p):
        term = pow(i, m, p)
        values.append(values[-1]*pow(term, i, p) % p)
        bases.append(bases[-1]*term % p)
    assert values[-1] == bases[-1] == 1
    return values, bases


def auxiliary(x, p, table):
    values, bases = table
    u, r = divmod(x, p)
    return values[r]*pow(bases[r], u, p) % p


def prefixes():
    checks = Counter()
    for q in (5, 7, 11, 23, 47):
        table = primary_table(q)
        prefix = [v % q for v in table[0]]
        digit = [(pow(i, q, q*q)-i)//q % q for i in range(q)]
        assert polynomial_degree(prefix, q) == polynomial_degree(digit, q) == q-1
        assert sum(prefix) % q == pow(12, -1, q)
        for i in range(1, q):
            assert digit[i] == (prefix[i]-prefix[-i]+i-pow(2, -1, q)) % q
        # Sum over nonzero x extracts the coefficient at each odd power.
        support = sum(sum(prefix[x]*pow(x, q-1-j, q) for x in range(1, q)) % q != 0
                      for j in range(1, q, 2))
        if q in (11, 23, 47):
            assert 4*(support+1) > q-1
        print("q, odd prefix monomials", q, support)
        value = 1
        for n in range(q**3+1):
            if n % q:
                value = value*pow(n, n*(q-1), q**3) % (q**3)
            if n//q in (0, 1, 2, 2*q+3, q*q-1, q*q):
                assert primary(n, q, table) == value
                checks["principal"] += 1
        assert value == 1
        checks["reflections"] += q
        if q in (11, 23, 47):
            for p in fields(q):
                m = (p-1)//(q*q)
                table = auxiliary_table(p, m)
                value = 1
                for x in range(2*p+1):
                    if x % p:
                        value = value*pow(x, x*m, p) % p
                    assert auxiliary(x, p, table) == value
                    checks["auxiliary"] += 1
                k = len(set(table[1]))
                assert k*(k-1)+1 >= q*q
                print("q, p, distinct bases, recurrence lower", q, p, k, k*(p+1)-p)
    print("prefix checks", dict(checks))


def hyperbola(n, limit, other, modulus, weights, table):
    # limit and other are common to n=X,X-1, with other=floor(X/(limit+1)).
    result = 1
    for d in range(1, limit+1):
        result = result*pow(weights[d], n//d, modulus) % modulus
    for k in range(1, other+1):
        result = result*table[n//k] % modulus
    return result*pow(table[limit], -other, modulus) % modulus


def differences(n, bound=None):
    """The two first differences coincide with testing opposite sides of a divisor pair."""
    limit = isqrt(n) if bound is None else min(isqrt(n), bound)
    for d in range(1, limit+1):
        high, remainder = divmod(n, d)
        if remainder == 0:
            yield d
            if high != d:
                yield high


def cumulative():
    q = 11
    size = 1024
    stats = Counter()
    for prime, modulus, power in [(q, q**3, q-1)]+[(p, p, (p-1)//q**2) for p in fields(q)]:
        weights = [1 if n % prime == 0 else pow(n, power*n, modulus)
                   for n in range(size+1)]
        table = [1]
        for w in weights[1:]:
            table.append(table[-1]*w % modulus)
        previous = 1
        for n in range(1, size+1):
            total = 1
            for d in range(1, n+1):
                total = total*pow(weights[d], n//d, modulus) % modulus
            for cut in {1, isqrt(n), min(7, n), n}:
                other = n//(cut+1)
                assert hyperbola(n, cut, other, modulus, weights, table) == total
                assert hyperbola(n-1, cut, other, modulus, weights, table) == previous
                stats["cut pairs"] += 1
            ratio = total*pow(previous, -1, modulus) % modulus
            ds = divisors(n)
            assert sorted(differences(n)) == ds
            assert ratio == prod(weights[d] for d in ds) % modulus
            ordinary = pow(power_product(ds, modulus), power, modulus)
            if n % prime:
                assert ratio == ordinary
                stats["units"] += 1
            else:
                assert ratio and ordinary == 0
                stats["guard required"] += 1
            previous = total
    print("adjacent endpoints", dict(stats))


def trial_checks():
    stats = Counter()
    for n in range(3, 2048, 2):
        ds = divisors(n)
        for y in (2, 3, 7, 13, 31):
            if y*y >= n:
                continue
            partial = sorted(differences(n, y))
            assert (partial == [1, n]) == (ds[1] > y)
            assert partial == [d for d in ds if min(d, n//d) <= y]
            stats["tests"] += 1
            stats["indistinguishable composites"] += len(partial) == 2 and len(ds) > 2
    print("symmetric truncation", dict(stats))


def compare():
    times = Counter()
    with timed(times, "setup"):
        rows, _ = blocks()
    with timed(times, "fields"):
        pairs = {q: fields(q) for q in (11, 23, 47)}
    for method in ("first", "direct", "difference", "truncated"):
        tested = hits = 0
        for q, row in rows:
            with timed(times, method):
                primes = pairs[q]
                if method == "first":
                    selected = row
                else:
                    if method == "direct":
                        projected = stream(row, q, primes)
                    else:
                        modulus = q**3*prod(primes)
                        parts = []
                        for n in row:
                            ds = list(differences(n, 7 if method == "truncated" else None))
                            parts.append((sum(ds), power_product(ds, modulus)))
                        _, u = combine(parts, modulus)
                        projected = project(u, q, primes)
                    proposed = decode(row, projected, q, primes)
                    selected = [row[i] for i in proposed[:1]]
                for n in selected:
                    tested += 1
                    if certify(n):
                        assert fibonacci_replay(n)
                        hits += 1
                        break
            if method == "difference":
                assert (None if 0 in projected else projected) == stream(row, q, primes)
            if method == "truncated":
                assert all(sorted(differences(n, 7)) == [1, n] for n in row)
        seconds = times["setup"]+times[method]+(times["fields"] if method != "first" else 0)
        print(method, "tested, hits, missed blocks, ms", tested, hits, 60-hits, 1000*seconds)


if __name__ == "__main__":
    prefixes()
    cumulative()
    trial_checks()
    compare()
