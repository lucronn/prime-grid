"""Shared factor screening and a heat-kernel prediction test for differences of cubes."""
from dataclasses import dataclass
from hashlib import sha256
from math import gcd, prod, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz


M = 3**13
R = 76
SIGNS = (-1, 1)


def primes(lo, hi, step=1):
    return [p for p in range(lo, hi, step) if fmpz(p).is_prime()]


def factor_primes(m, low, high):
    step = 6*m
    return primes(1 + step*((low + step - 1)//step), high, step)


def constant(m, r, q):
    return pow(3, (m-1)//2, q)*pow(2, r*m, q) % q


def targets(m, r, q):
    """Roots for (pv)^m, ordered by sign of the linear term."""
    root = int(fmpz(-3).sqrtmod(q))
    scale = pow(6*constant(m, r, q), -1, q)
    values = tuple((sign * -3 + offset)*scale % q
                   for sign in SIGNS for offset in (-root, root))
    assert len(set(values)) == 4
    assert all(pow(value, (q-1)//m, q) == 1 for value in values)
    return values


class Screen:
    """Two rows of bitsets per p, one bit per v. A set bit means composite."""
    def __init__(self, m, r, ps, vs):
        self.m, self.r = m, r
        self.ps, self.vs = ps, vs
        self.marked = [[0]*len(ps) for _ in SIGNS]
        self.incidences = 0

    def add(self, qs):
        for q in qs:
            a, b, c, d = targets(self.m, self.r, q)
            buckets = {}
            for j, v in enumerate(self.vs):
                code = pow(v, self.m, q)
                buckets[code] = buckets.get(code, 0) | (1 << j)
            minus, plus = self.marked
            for i, p in enumerate(self.ps):
                if p % q == 0:
                    continue  # Both signs give 1 modulo q.
                code = pow(p, -self.m, q)
                left = buckets.get(a*code % q, 0) | buckets.get(b*code % q, 0)
                right = buckets.get(c*code % q, 0) | buckets.get(d*code % q, 0)
                self.incidences += left.bit_count() + right.bit_count()
                minus[i] |= left
                plus[i] |= right

    def survivors(self, index):
        width = (len(self.vs)+7)//8
        raw = b"".join(value.to_bytes(width, "little") for value in self.marked[index])
        rows = np.frombuffer(raw, dtype=np.uint8).reshape(len(self.ps), width)
        return np.unpackbits(rows, axis=1, bitorder="little", count=len(self.vs)) == 0

    def report(self):
        marked = [sum(row.bit_count() for row in data) for data in self.marked]
        total = 2*len(self.ps)*len(self.vs)
        print("incidences", self.incidences, "eliminated (-,+)", marked,
              "survivors", total-sum(marked))


def select(live, count):
    """Rank the heat flow of the survival mask. Break ties in row-major order."""
    nrow, ncol = live.shape
    rows = live.sum(axis=1, dtype=np.int32) * nrow
    cols = live.sum(axis=0, dtype=np.int32) * ncol
    scores = (rows[:, None] + cols).ravel()
    scores[~live.ravel()] = -1
    cutoff = np.partition(scores, -count)[-count]
    assert cutoff >= 0
    better = np.flatnonzero(scores > cutoff)
    equal = np.flatnonzero(scores == cutoff)
    return np.concatenate((better, equal[:count-len(better)]))


@dataclass
class Comparison:
    draws: int = 0
    hits: int = 0
    expected: float = 0.0
    variance: float = 0.0

    def add(self, pool, good, draws, hits):
        rate = good/pool
        self.draws += draws
        self.hits += hits
        self.expected += draws*rate
        self.variance += draws*rate*(1-rate)*(pool-draws)/(pool-1)

    def report(self):
        print("draws", self.draws, "hits", self.hits, "random mean", self.expected,
              "sd", sqrt(self.variance), "ratio", self.hits/self.expected)


def diffusion_limits(mask, already_tried=12):
    """Worst per-label mass relative to a uniform draw, both signs together."""
    total = sum(int(mask.survivors(i).sum()) for i in range(2))
    for i, sign in enumerate(SIGNS):
        live = mask.survivors(i)
        rows = live.sum(axis=1)
        cols = live.sum(axis=0)
        min_row, min_col = int(rows.min()), int(cols.min())
        print("degrees", sign, "row", min_row, int(rows.max()),
              "column", min_col, int(cols.max()))
        # Max of a ratio of two nonnegative mixtures is at most
        # the largest single component ratio.
        weight_cap = max(total*int(d.max())/int(d @ d) for d in (rows, cols))
        print("direct weights, sign selectable", max(weight_cap, total/int(rows.sum())))
        # A live intermediate edge has distinct deleted neighbors in its
        # row and column. The worst case deletes from the smaller degree.
        small, large = sorted((min_row, min_col))
        assert live[rows.argmin(), cols.argmin()]
        choices = (small-already_tried)*large
        print("one redraw", (total-already_tried)/(small-already_tried),
              "two redraws", (total-already_tried)/choices,
              "sign fixed", (int(rows.sum())-already_tried)/choices)


def digits(m, r, p, v, sign):
    x = arb(p*v) * 2**r
    a = arb(3)**((m-1)//2) * x**m
    n = 3*a*(a+sign)+1
    return int((n.log()/arb(10).log()).floor().unique_fmpz()) + 1


def full():
    t0 = process_time()
    ps = primes(32769, 65536, 2)
    vs = [v for v in range(8193, 16384, 2) if v % 3]
    print("sides", len(ps), len(vs), "total", 2*len(ps)*len(vs))
    print("endpoint digits", digits(M, R, ps[0], vs[0], -1),
          digits(M, R, ps[-1], vs[-1], 1))
    mask = Screen(M, R, ps, vs)
    early = factor_primes(M, 0, 2**31)
    mask.add(early)
    mask.report()
    t1 = process_time()
    count = [int(mask.survivors(i).sum()) for i in range(2)]
    draws = [n//1000 for n in count]
    picks = [select(mask.survivors(i), k) for i, k in enumerate(draws)]
    key = sha256(b"".join(ids.astype("<u4").tobytes() for ids in picks))
    print("frozen indices", key.hexdigest(), flush=True)
    t2 = process_time()
    later = factor_primes(M, 2**31, 2**34)
    mask.add(later)
    t3 = process_time()
    mask.report()
    test = Comparison()
    for i, ids in enumerate(picks):
        live = mask.survivors(i)
        test.add(count[i], int(live.sum()), len(ids), int(live.ravel()[ids].sum()))
    test.report()
    print("CPU to 31, ranking, extension", t1-t0, t2-t1, t3-t2)

    diffusion_limits(mask)
    # An independent comparison to one modular power per (unsigned label, q).
    rng = np.random.default_rng(82671)
    samples = [(int(rng.choice(len(ps))), int(rng.choice(len(vs)))) for _ in range(256)]
    ks = [(q, constant(M, R, q)) for q in early+later]
    start = process_time()
    for i, j in samples:
        found = [False, False]
        for q, coeff in ks:
            a = coeff*pow(ps[i]*vs[j], M, q) % q
            for s, sign in enumerate(SIGNS):
                found[s] |= (3*a*(a+sign)+1) % q == 0
            if all(found):
                break
        for s in range(2):
            assert found[s] == bool(mask.marked[s][i] & (1 << j))
    print("direct check of 512 signs CPU", process_time()-start)


def euler(n):
    # For these inputs B > 3C^2 + 3C + 1, so a -1 witness suffices.
    if n.is_square():
        return False
    base = fmpz(3)
    while True:
        symbol = base.jacobi(n)
        if symbol == -1:
            return pow(base, (n-1)//2, n) == n-1
        if symbol == 0:
            return False
        base += 2


def reduced():
    ps = primes(129, 512, 2)
    vs = [v for v in range(1, 128, 2) if v % 3]
    m = 3
    qs = factor_primes(m, 0, 1118)
    assert len(qs) == 30
    modulus = prod(qs)
    comparison = Comparison()
    verified = 0
    pool = 0
    setup_time = rank_time = witness_time = check_time = 0.0
    key = sha256()
    for r in range(37, 61):
        begin = process_time()
        mask = Screen(m, r, ps, vs)
        mask.add(qs)
        setup_time += process_time()-begin
        for s, sign in enumerate(SIGNS):
            begin = process_time()
            live = mask.survivors(s)
            size = int(live.sum())
            picks = select(live, size//10)
            key.update(picks.astype("<u4").tobytes())
            rank_time += process_time()-begin
            begin = process_time()
            numbers = []
            for p in ps:
                for v in vs:
                    c = 3*(p*v)**m
                    assert (1 << (r*m)) > 3*c*c+3*c+1
                    a = c << (r*m)
                    numbers.append(3*a*(a+sign)+1)
            expected = [gcd(n, modulus) == 1 for n in numbers]
            assert np.array_equal(live.ravel(), expected)
            ns = {int(i): fmpz(numbers[i]) for i in np.flatnonzero(live)}
            check_time += process_time()-begin
            begin = process_time()
            labels = {i: euler(n) for i, n in ns.items()}
            witness_time += process_time()-begin
            begin = process_time()
            assert all(bool(ns[i].is_probable_prime()) == hit for i, hit in labels.items())
            assert all(bool(ns[i].is_prime()) == labels[i] for i in picks)
            check_time += process_time()-begin
            good = sum(labels.values())
            verified += good
            pool += size
            comparison.add(size, good, len(picks), sum(labels[i] for i in picks))
    print("reduced mask survivors", pool, "primes", verified, "digest", key.hexdigest())
    comparison.report()
    print("CPU sieve, ranking, witnesses, checks", setup_time, rank_time, witness_time, check_time)


if __name__ == "__main__":
    ctx.prec = 128
    full()
    reduced()
