"""Local Zech relations and the global multiplication-by-three identity."""

from itertools import chain
from random import Random
from time import process_time

from flint import ctx, fmpz


M = 13
N = 1 + (29 << M)
ORDER = N - 1
HALF = ORDER // 2
WORDS = sorted(sign * (a << e) for sign in (-1, 1)
               for a in (1, 3) for e in range(M))


def local_labels():
    """Construct and check labels for words, sums and the required ratios."""
    sums = {a + b for a in WORDS for b in WORDS if a + b}
    magnitudes = {abs(x) for x in sums.union(WORDS)}
    factors = {a: fmpz(a).factor() for a in magnitudes}
    primes = sorted({int(p) for row in factors.values() for p, _ in row})
    rng = Random(3)
    logs = {p: 2 * rng.randrange(HALF) + (fmpz(p).jacobi(N) < 0) for p in primes}
    logs[3] = 1
    # 29 * 2^13 = -1 and 61 * 2^12 = 11 * 1117 modulo N.
    logs[29] = (HALF - 13 * logs[2]) % ORDER
    logs[61] = (logs[11] + logs[1117] - 12 * logs[2]) % ORDER

    def log(x):
        value = sum(logs[int(p)] * power for p, power in factors[abs(x)])
        return (value + (x < 0) * HALF) % ORDER

    labels = {x % N: log(x) for x in sums.union(WORDS)}
    ratios = set()
    for a in WORDS:
        for b in WORDS:
            inverse = pow(b, -1, N)
            ratios.add(a * inverse % N)
            for c in (a, a + b):
                if not c:
                    continue
                x = c * inverse % N
                label = (log(c) - log(b)) % ORDER
                for y, u in ((x, label), (pow(x, -1, N), -label)):
                    for sign in (1, -1):
                        residue = sign * y % N
                        value = (u + (sign < 0) * HALF) % ORDER
                        assert labels.setdefault(residue, value) == value
    assert len(set(labels.values())) == len(labels)
    for x, label in labels.items():
        assert fmpz(x).jacobi(N) == (-1)**(label % 2)
        assert labels[-x % N] == (label + HALF) % ORDER
    print("Words, nonzero sums, ratios, fixed labels",
          len(WORDS), len(sums), len(ratios), len(labels))
    return labels


def complete(labels):
    """Pair unused labels and residues up to sign, units before nonunits."""
    table = [None] * N
    table[0] = ORDER  # The infinity symbol.
    for x, label in labels.items():
        table[x] = label
    occupied = {u % HALF for u in labels.values()}
    free = [iter(u for u in range(parity, HALF, 2) if u not in occupied)
            for parity in (0, 1)]
    nonunits = []
    counts = [0, 0]
    for x in range(1, HALF + 1):
        symbol = fmpz(x).jacobi(N)
        if not symbol:
            nonunits.append(x)
            continue
        parity = int(symbol < 0)
        counts[parity] += 1
        if table[x] is None:
            u = next(free[parity])
            table[x], table[N - x] = u, u + HALF
        assert table[x] % 2 == parity
    for x, u in zip(nonunits, chain(*free), strict=True):
        table[x], table[N - x] = u, u + HALF
    print("Unit pairs by parity, nonunit pairs", counts, len(nonunits))
    return table


def translate(label, offset, order):
    return order if label == order else (label + offset) % order


def zech(table):
    n = len(table)
    order = n - 1
    half = order // 2
    z = [None] * n
    for x, u in enumerate(table):
        assert z[u] is None and table[-x] == translate(u, half, order)
        z[u] = table[(x + 1) % n]
    u = order
    for x in range(n):
        assert u == table[x]
        assert z[translate(z[u], half, order)] == translate(u, half, order)
        u = z[u]
    assert u == order and z[order] == 0
    return z


def covariance(z, u, v):
    order = len(z) - 1
    return translate(z[u], v, order) == z[z[z[translate(u, v, order)]]]


def check_local(table, z):
    count = 0
    for a in WORDS:
        for b in WORDS:
            u = (table[a] - table[b]) % ORDER
            assert table[a * pow(b, -1, N) % N] == u
            assert z[u] == translate(table[a + b], -table[b], ORDER)
            assert z[-u % ORDER] == translate(z[u], -u, ORDER)
            if a + b:
                sign = fmpz(a + b).jacobi(N) * fmpz(b).jacobi(N)
                assert (-1)**(z[u] % 2) == sign
            if 3 * a in WORDS and (a + b == 0 or 3 * (a + b) in WORDS):
                assert covariance(z, u, table[3])
                count += 1
    print("Ordered pairs, covered covariance checks", len(WORDS)**2, count)


def check_global(table, z):
    v = table[3]
    assert v % 2
    failures = sum(not covariance(z, u, v) for u in table)
    print("Modulus, log(3), global covariance failures", len(table), v, failures)
    return failures


def prime_control():
    p = 1 + (29 << 5)
    assert fmpz(p).is_prime()
    table = [None] * p
    table[0] = p - 1
    x = 1
    for i in range(p - 1):
        assert table[x] is None
        table[x] = i
        x = 3 * x % p
    assert x == 1 and check_global(table, zech(table)) == 0


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert N == 353 * 673
    f = complete(local_labels())
    permutation = zech(f)
    check_local(f, permutation)
    assert check_global(f, permutation) > 0
    u = f[12]
    left = translate(permutation[u], f[3], ORDER)
    right = permutation[permutation[permutation[translate(u, f[3], ORDER)]]]
    assert left != right
    print("Counterexample input, label, left, right", 12, u, left, right)
    # A repeated power gives a contradiction for every odd log of 3.
    assert pow(3, 7392, N) == 1 and 7392 % (1 << M)
    prime_control()
    print("CPU seconds", round(process_time() - start, 4))
