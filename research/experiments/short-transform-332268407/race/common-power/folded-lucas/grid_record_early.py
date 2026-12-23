"""Early trace relations, odd index changes and uniform-seed bounds."""
from collections import Counter
from math import gcd
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_record_minus import trace
from grid_record_neighbor import SHIFTED_P, SHIFTED_S


def seed_support(p, s, a):
    """Enumerate every valid parameter d before projecting out a²."""
    m = (1 << p)-1
    n = (a*a*m*m << s)-1
    assert fmpz(n).is_prime()
    multiplicities = Counter()
    for d in range(1, n):
        if fmpz(d*d+4).jacobi(n) == -1:
            multiplicities[trace(d*d+2, a*a, n)] += 1
    degree = m*m << (s-2)
    assert len(multiplicities) == degree and set(multiplicities.values()) == {2*a*a}
    assert all(trace(x, degree, n) == 0 for x in multiplicities)
    projected = Counter(-trace(x, 1 << (s-1), n) % n for x in multiplicities)
    assert len(projected) == (m*m+1)//2
    assert projected.pop(2) == 1 << (s-2)
    assert set(projected.values()) == {1 << (s-1)}
    print("Prime, d count, X support, projected support",
          n, sum(multiplicities.values()), degree, len(projected)+1)


def projected_generator(p, s, a, n):
    """Find a trace of an element of exact order P² at a small prime."""
    m = (1 << p)-1
    primes = [int(q) for q, _ in fmpz(m).factor()]
    for d in range(1, 500):
        if fmpz(d*d+4).jacobi(n) != -1:
            continue
        w = -trace(d*d+2, a*a << (s-1), n) % n
        assert trace(w, m*m, n) == 2
        if all(trace(w, m*m//q, n) != 2 for q in primes):
            return w
    raise ArithmeticError("Missing generator for scaled replay")


def indices(j, k):
    for middle in (-(1 << j), 1 << j):
        for sign in (-1, 1):
            yield (1 << k)+middle+sign


def all_triples(p, s, a):
    """Compare literal trace arithmetic with the order formula for every triple."""
    m = (1 << p)-1
    n = (a*a*m*m << s)-1
    assert 32*a*a*(m+1) <= 1 << s <= (m+1)**2 and fmpz(n).is_prime()
    assert 4*n*n < 1 << 63
    order = m*m
    generator = projected_generator(p, s, a, n)
    values = [2, generator]
    for _ in range(2, order):
        values.append((generator*values[-1]-values[-2]) % n)
    first = np.array(values, dtype=np.int64)
    orbit = [first]
    for _ in range(2*p):
        orbit.append((orbit[-1]*orbit[-1]-2) % n)
    earliest = np.full(order, 2*p, dtype=np.int64)
    for k in range(2, 2*p+1):
        last = orbit[k]
        for j in range(1, k):
            middle = orbit[j]
            actual = ((first*first+middle*middle+last*last
                       -(first*middle % n)*last-4) % n == 0)
            predicted = np.zeros(order, dtype=bool)
            for exponent in indices(j, k):
                step = order//gcd(order, exponent)
                predicted[::step] = True
            assert np.array_equal(actual, predicted)
            if k == 2*p and j == p+1:
                assert actual.all()
            earliest[actual] = np.minimum(earliest[actual], k)

    # An odd multiple b amounts to reindexing the already enumerated powers.
    logs = np.arange(order, dtype=np.int64)
    best = earliest.copy()
    for b in range(3, 128, 2):
        depth = (b-1).bit_length()
        best = np.minimum(best, earliest[(logs*b) % order]+depth)
    loss = np.gcd(logs, order)
    assert (best[loss == 1] == 2*p).all()
    assert ((2*loss) > (1 << (2*p-best))).all()
    print("p, projected elements, early hits, with odd controls, full order",
          p, order, int(sum(earliest < 2*p)), int(sum(best < 2*p)),
          int(sum(loss == 1)))


def by_order(p, s, a):
    """At larger scaled primes, enumerate one trace for each possible order."""
    m = (1 << p)-1
    n = (a*a*m*m << s)-1
    assert 32*a*a*(m+1) <= 1 << s <= (m+1)**2 and fmpz(n).is_prime()
    generator = projected_generator(p, s, a, n)
    orders = [1]
    for q, e in fmpz(m*m).factor():
        orders = [old*int(q)**i for old in orders for i in range(e+1)]
    earliest = {}
    for order in orders:
        first = trace(generator, m*m//order, n)
        orbit = [first]
        for _ in range(2*p):
            orbit.append((orbit[-1]*orbit[-1]-2) % n)
        hits = []
        for k in range(2, 2*p+1):
            last = orbit[k]
            for j in range(1, k):
                middle = orbit[j]
                hit = (first*first+middle*middle+last*last-first*middle*last-4) % n == 0
                assert hit == any(power % order == 0 for power in indices(j, k))
                if hit:
                    hits.append(k)
        earliest[order] = min(hits)
    count = projected = 0
    for order in orders:
        best = min((b-1).bit_length()+earliest[order//gcd(order, b)] for b in range(1, 128, 2))
        assert 2*m*m//order > 1 << (2*p-best)
        weight = int(fmpz(order).euler_phi())
        if earliest[order] < 2*p:
            projected += weight
        if best < 2*p:
            count += weight
    print("p, a, projected elements, early hits, with odd controls", p, a, m*m, projected, count)


def sparse_checks():
    checked = 0
    for p in range(5, 100, 2):
        if not fmpz(p).is_prime():
            continue
        m = (1 << p)-1
        minimum = m*m
        for k in range(2, 2*p):
            for j in range(1, k):
                for exponent in indices(j, k):
                    minimum = min(minimum, m*m//gcd(m*m, exponent))
                    checked += 1
        assert minimum*1024 > 1 << p
        assert minimum == m  # Measured on this range only.
    print("Signed exponents tested", checked)


def record():
    p, s = SHIFTED_P, SHIFTED_S
    assert fmpz(p).is_prime() and 2*p > 2**27
    depth = s+2*p-1
    assert depth == 332_192_810
    # Each q | P has q >= 2p+1. Bound the harmonic sum and the half moment.
    assert 1+arb(p//27).log() < 17
    assert arb(17)/(2*p) < arb(8)/10**8
    exponent = (arb(2)/27).sqrt()/(1-1/arb(2*p).sqrt())
    assert exponent.exp() < arb(4)/3
    assert 8*p*p < 1 << 57 and 6_755_802 < 1 << 23
    print("Record chain, minimum universal degree depth", depth, depth-1)
    print("All early triples: negative log2 probability exceeds", p-10-57)
    print("Savings >=512 across 2^64 seeds per label: negative log2 exceeds", 255-64-23)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for replay")
    ctx.threads = 1
    started = process_time()
    for sample in ((3, 3, 3), (3, 3, 7), (3, 5, 5), (5, 3, 1)):
        seed_support(*sample)
    all_triples(6, 11, 1)
    all_triples(8, 13, 1)
    for sample in ((11, 21, 1), (13, 25, 7), (17, 29, 9), (23, 35, 5), (29, 49, 5)):
        by_order(*sample)
    sparse_checks()
    record()
    print("CPU seconds", round(process_time()-started, 3))
