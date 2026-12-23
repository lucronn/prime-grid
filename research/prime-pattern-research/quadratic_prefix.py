"""Compressed scalar prefixes, exact quotient sharing, and small finite controls."""

from collections import Counter
from functools import cache
from math import comb, isqrt
from time import process_time

from flint import ctx

from quadratic_log import FIRST, M, P, SIZE, SMALL, is_prime, scalar_log, scalar_weight

MOD = P**3
PERIOD = P**4
HALF = pow(2, -1, MOD)
THIRD = pow(3, -1, MOD)
SIXTH = pow(6, -1, MOD)


def build_table():
    """Partial blocks of the logarithm and its three Taylor coefficients."""
    table = [(0, 0, 0, 0)]
    for i in range(1, P):
        a, h1, h2, h3 = table[-1]
        v = pow(i, -1, MOD)
        table.append(((a+scalar_log(i)) % MOD, (h1+v) % MOD,
                      (h2+v*v) % P**2, (h3+v**3) % P))
    a, h1, h2, h3 = table[-1]
    assert h3 == h2 % P == (2*h1+P*h2) % MOD == 0
    print("Complete block", a, h1, h2, h3)
    return table


def prefix(x, table):
    u, r = divmod(x % PERIOD, P)
    a, h1, h2, h3 = table[r]
    complete, _, h2_full, _ = table[-1]
    tail = u*h1 - P*u*u*h2*HALF + P**2*u**3*h3*THIRD
    blocks = -P*h2_full*(u**3-u)*SIXTH
    return (a + u*complete + (P-1)*(tail+blocks)) % MOD


def progression(start, step, n, table):
    """Sum log(start + step*j) on units for 0 <= j < n."""
    if step % P:
        x = start*pow(step, -1, PERIOD) % PERIOD
        if x == 0:
            x = PERIOD
        last = x+n-1
        count = n-last//P+(x-1)//P
        return (prefix(last, table) - prefix(x-1, table) + count*scalar_log(step)) % MOD
    if start % P == 0:
        return 0
    v = (step//P)*pow(start, -1, MOD) % MOD
    first = n*(n-1)//2
    second = first*(2*n-1)//3
    delta = v*first - P*v*v*HALF*second + P**2*v**3*THIRD*first**2
    return (n*scalar_log(start) + (P-1)*delta) % MOD


def log_reference(x):
    if x % P == 0:
        return 0
    return (pow(x, (P-1)*P**2, P**6)-1)//MOD


def prefix_checks(table):
    total = 0
    for n in range(3*P+1):
        total = (total+log_reference(n)) % MOD
        assert prefix(n, table) == total
    remote = aps = 0
    for i in range(1, 18):
        for n in (PERIOD*i, PERIOD*i+1, MOD*i+7, P**2*i-1, (1 << (12*i))+3):
            assert (prefix(n, table)-prefix(n-1, table)) % MOD == log_reference(n)
            remote += 1
    for start in (1, P, 7*P+2, PERIOD-4, PERIOD+19):
        for step in (0, 1, 29, P, P**2, 3*P+4, PERIOD+7):
            for count in (0, 1, 5, 32):
                exact = sum(log_reference(start+step*i) for i in range(count)) % MOD
                assert progression(start, step, count, table) == exact
                aps += 1
    assert prefix(PERIOD, table) == 0
    assert log_reference(1+P**3) != log_reference(1)
    print("Prefix endpoints, remote jumps, arithmetic progressions", 3*P+1, remote, aps)


def cubic_sum(values, n):
    """Sum a cubic from its first four equally spaced values."""
    a, b, c, d = values
    return (n*a + comb(n, 2)*(b-a) + comb(n, 3)*(c-2*b+a)
            + comb(n, 4)*(d-3*c+3*b-a))


def raw_prefix(table, k, offset, size, exponent):
    """Full arithmetic progression of slopes, including previously excluded labels."""
    stride = k*P
    scale = 29*pow(2, exponent, k*PERIOD) % (k*PERIOD)
    total = 0
    for r in range(min(stride, size)):
        length = (size-1-r)//stride+1
        values = [prefix((scale*(FIRST+6*(r+stride*t))**2+offset)//k, table)
                  for t in range(4)]
        total += cubic_sum(values, length)
    return total % MOD


def progression_checks(table):
    for k in (1, 2, 5):
        for offset in (0, 1):
            size = 7*k*P+13
            reduced = raw_prefix(table, k, offset, size, 11)
            exact = sum(prefix(((29 << 11)*(FIRST+6*i)**2+offset)//k, table)
                        for i in range(size))
            assert reduced == exact % MOD
            stride = k*P
            scale = 29*pow(2, M, k*PERIOD)
            for r in (0, 1, stride//2, stride-1):
                values = [prefix((scale*(FIRST+6*(r+stride*t))**2+offset)//k, table)
                          for t in range(17)]
                for n in range(1, 18):
                    assert (sum(values[:n])-cubic_sum(values[:4], n)) % MOD == 0
            start = process_time()
            total = raw_prefix(table, k, offset, SIZE, M)
            print("Raw k, offset, sum, CPU", k, offset, total, process_time()-start)


def grouped(n):
    """Multiplicity of each quotient after removing the k=1 and p|k terms."""
    left = 2
    while left <= n:
        q = n//left
        right = n//q
        count = right-left+1 - right//P + (left-1)//P
        if count:
            yield q, count
        left = right+1


def recursor(table):
    @cache
    def gsum(n):
        return (prefix(n, table) - sum(count*gsum(q) for q, count in grouped(n))) % MOD
    return gsum


def oracle(limit):
    jumps = [0]*(limit+1)
    for r in range(2, limit+1):
        if r == P or not is_prime(r):
            continue
        n = r
        while n <= limit:
            jumps[n] = scalar_log(r)
            n *= r
    return jumps


def check_sums(table):
    jumps = oracle(4096)
    gsum = recursor(table)
    total = 0
    for n, jump in enumerate(jumps):
        total = (total+jump) % MOD
        assert gsum(n) == total
    for n in (P-1, P, P+1, 2*P, 3*P, P+23):
        expected = Counter(n//k for k in range(2, n+1) if k % P)
        assert dict(grouped(n)) == expected
    print("Checked summatory values, grouped nonunit cases", len(jumps), 6)


def pair_row(n):
    """The exact difference supported on the cofactors of n."""
    answer = Counter()
    for d in range(1, isqrt(n)+1):
        if n % d:
            continue
        for y in {d, n//d}:
            if y == n:
                continue
            answer[y] += 1
            if y > 1:
                answer[y-1] -= 1
    return answer


def compare(table):
    rows = []
    for j in range(1, 25):
        n = 1 + 58*(3*j-1)**2
        weight = pow(7, (j-1) % 16, SMALL)
        rows.append((n, weight, weight*scalar_weight(n, P) % MOD))
    start = process_time()
    labels = [is_prime(n) for n, _, _ in rows]
    reference = P*sum(w for (_, w, _), label in zip(rows, labels) if label)
    print("Direct trial CPU", process_time()-start)
    independent = 0
    start = process_time()
    for (n, weight, w), label in zip(rows, labels):
        gsum = recursor(table)
        assert (gsum(n)-gsum(n-1))*w % MOD == P*weight*label
        independent += gsum.cache_info().currsize
        gsum.cache_clear()
    print("Separate per-label memo states and CPU", independent, process_time()-start)
    start = process_time()
    shared = recursor(table)
    total = sum(w*(shared(n)-shared(n-1)) for n, _, w in rows)
    assert total % MOD == reference % MOD
    print("Joint memo states and CPU", shared.cache_info().currsize, process_time()-start)
    start = process_time()
    signed = Counter()
    individual = endpoints = 0
    base = 0
    for n, _, w in rows:
        left, right = dict(grouped(n)), dict(grouped(n-1))
        endpoints += len(left)+len(right)
        difference = Counter(left)
        difference.subtract(right)
        delta = {q: c for q, c in difference.items() if c}
        assert delta == pair_row(n)
        individual += len(delta)
        for q, c in delta.items():
            signed[q] += c*w
        base += w*(prefix(n, table)-prefix(n-1, table))
    active = [(q, v % MOD) for q, v in signed.items() if v % MOD]
    paired = recursor(table)
    answer = base - sum(weight*paired(q) for q, weight in active)
    assert answer % MOD == reference % MOD
    print("Top entries, differenced, weighted distinct, memo states, CPU",
          endpoints, individual, len(active), paired.cache_info().currsize, process_time()-start)
    start = process_time()
    incidences = [pair_row(n) for n, _, _ in rows]
    assert sum(map(len, incidences)) == individual
    print("Divisor scan probes and CPU", sum(isqrt(n) for n, _, _ in rows), process_time()-start)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    table = build_table()
    print("Setup CPU", process_time()-start)
    prefix_checks(table)
    check_sums(table)
    compare(table)
    progression_checks(table)
