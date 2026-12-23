"""Exact small theta counts, shared cutoffs and conditional single-proof prices."""

from collections import Counter
from decimal import Decimal as D, localcontext
from math import ceil, isqrt, prod
from random import Random

from flint import fmpz
import numpy as np

import prime_norm_window_wheel_quarticemitcost as emit
from prime_norm_window_wheel_quarticgaussian import LOW, rows, value


HIGH = LOW+26*4096-1
BITS = 4*HIGH+1
PANEL = {17: 9_306_635, 18: 8_790_679}
SIGNS = {1: (1, 1, 1), 3: (-1, 1, -1), 5: (1, -1, -1), 7: (-1, -1, 1)}
CONTROLS = {(-132, -1): (1, 3, 1), (-133, 1): (3, 1, 1), (179, 1): (1, 1, 3)}


def divisors(n, small):
    result = [0, 0, 0]
    for d in small:
        for i, sign in enumerate(SIGNS[d % 8]):
            result[i] += sign
        assert d*d < n and n % d == 0
    assert sum(result) == sum(4*(d % 8 == 1)-1 for d in small)
    assert all(x % 2 == len(small) % 2 for x in result)
    return tuple(result)


def record(stats, n, direct, triangle, half, unrestricted):
    assert direct == triangle == half, (n, direct, triangle, half)
    prime = bool(fmpz(n).is_prime())
    assert (sum(direct) == 3) == prime
    stats["checked"] += 1
    stats["prime"] += prime
    stats["parity false"] += direct[0] % 2 != prime
    stats["extended errors"] += (sum(direct[:2])+unrestricted == 3) != prime
    for i, c in enumerate(direct):
        stats[f"single {i} false"] += (c == 1) != prime
        pair = direct[:i]+direct[i+1:]
        stats[f"omit {i} false"] += (pair == (1, 1)) != prime


def dense():
    limit = 65536
    counts = np.zeros((limit+1, 4), dtype=np.int32)
    for x in range(1, isqrt(5*limit)+1, 2):
        for y in range(1, isqrt(2*limit)+1):
            for i, n in enumerate((x*x+y*y, x*x+2*y*y, x*x-2*y*y)):
                if 0 < n <= limit and n % 8 == 1:
                    if i != 2 or 2*y < x:
                        counts[n, i] += 1
                    if i == 2 and 2*y*y < 4*n:
                        counts[n, 3] += 1
    triangular = {i*(i+1)//2 for i in range(isqrt(limit//2)+1)}
    stats = Counter()
    for n in range(9, limit+1, 8):
        if isqrt(n)**2 == n:
            continue
        m = (n-1)//8
        tri = tuple(sum(m-k*w*w in triangular for w in range(1, isqrt(m)+1))
                    for k in (2, 1, -1))
        half = divisors(n, [d for d in range(1, isqrt(n)+1, 2) if n % d == 0])
        record(stats, n, tuple(map(int, counts[n, :3])), tri, half, int(counts[n, 3]))
        if n == 8185:
            print("Through 8192", dict(stats))
    assert all(count > 0 for count in stats.values())
    print("Through 65536", dict(stats))


def square_count(values):
    roots = np.sqrt(values).astype(np.int64)
    assert np.all(roots**2 <= values) and np.all(values < (roots+1)**2)
    return int(np.count_nonzero(roots**2 == values))


def quartics():
    selected = {-239, -137, -13, -11, -7, -5, 1, 3, 5, 7, 11, 13, 137, 239}
    assert CONTROLS.keys() <= set(rows())
    stats = Counter()
    for a in (8, 9):
        cut = 1 << (2*a)
        ds = np.arange(1, cut, 2, dtype=np.int64)
        for v, s in rows():
            if v not in selected and not (a == 8 and (v, s) in CONTROLS):
                continue
            n = value(a, v, (-1)**a*s)
            assert isqrt(n)**2 < n
            small = ds[n % ds == 0].tolist()
            assert all(d < cut < n//d for d in small)
            half = divisors(n, small)
            # Enumerate x first, including the extended real wedge x² < 5N.
            odd = np.arange(1, isqrt(5*n)+1, 2, dtype=np.int64)
            squares = odd*odd
            pos = n-squares[squares < n]
            neg = squares[squares > n]-n
            direct = (square_count(pos), square_count(pos//2), square_count(neg[neg < n]//2))
            m = (n-1)//8
            u = np.arange(isqrt(4*m)+2, dtype=np.int64)
            tri = u*(u+1)//2
            w2 = np.arange(1, isqrt(m)+1, dtype=np.int64)**2
            triangle = []
            for k in (2, 1, -1):
                needed = m-k*w2
                triangle.append(int(np.count_nonzero(tri[np.searchsorted(tri, needed)] == needed)))
            record(stats, n, direct, tuple(triangle), half, square_count(neg//2))
            if a == 8 and (v, s) in CONTROLS:
                assert direct == CONTROLS[v, s]
    print("Quartics", dict(stats))


def fringe():
    found = []
    trials = checked = 0
    for a in range(8, 101):
        x = 1 << a
        for t in (-1, 1):
            center = isqrt(1 << (4*a-1))+t*isqrt(1 << (2*a-3))
            wmax = center//2+44
            assert 8*wmax**2 >= value(a, 239, t)-1
            inferred = []
            for h in range(center-88, center+89):
                j2 = (2*h*h-1) % (x*x)
                j = isqrt(j2)
                if not (j <= 177 and j % 2 and j*j == j2):
                    continue
                v = (2*h*h-j2-1)//(x*x)-x*x-t*x
                w = (h+j)//2
                if -239 <= v <= 239 and (h+j) % 2 == 0 and w <= wmax:
                    n = value(a, v, t)
                    assert 8*w*w > n and (2*h+j)**2 == n+8*w*w
                    inferred.append((a, t, v, w, j))
            if a <= 13:
                seen = []
                for v in range(-239, 240):
                    n = value(a, v, t)
                    for w in range(isqrt(n//8)+1, wmax+1):
                        trials += 1
                        z = isqrt(n+8*w*w)
                        if z*z == n+8*w*w:
                            seen.append((a, t, v, w, 4*w-z))
                assert sorted(inferred) == seen
            found.extend(inferred)
            checked += 2*88+1
    assert found == [(8, 1, -154, 23197, 17), (8, 1, 101, 23245, 23)]
    print("Fringe terms, possible h, corrections", trials, checked, found)


def prime_list(limit):
    bits = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if bits[p]:
            bits[p*p::p] = bytes((limit-p*p)//p+1)
    return [p for p in range(2, limit+1) if bits[p]]


def deterministic():
    primes = prime_list(160000)
    for depth, end in ((17, 13721), (18, 13313)):
        omega = BITS//depth
        index = primes.index(end)+1
        nxt = primes[index]
        modulus = prod(primes[:index])
        power = ceil(D(omega)/(nxt-1))
        bound = nxt**power
        assert bound < modulus
        print("Depth, multiplicity, prime count, next, power, bound bits, modulus bits",
              depth, omega, index, nxt, power, bound.bit_length(), modulus.bit_length())
    index = primes.index(13691)+1
    modulus = prod(primes[:index])
    lightest = prod([p for p in primes if p > 1 << 17][:1422])
    assert lightest.bit_length() == 24301 and 24300*13692 > BITS
    base, remainder = divmod(BITS//17, 1421)
    bound = (base+1)**(1421-remainder)*(base+2)**remainder
    assert bound < modulus
    print("Sharper TF17 primes, low factor, high count, bound and modulus bits",
          index, base+1, remainder, bound.bit_length(), modulus.bit_length())


def prices():
    q = emit.queue.q
    assert HIGH == q.last(25) and sum(emit.opening.totals()) == PANEL[17]
    sample, prior, _ = emit.opening.price_inputs()
    slot = dict(emit.prices())["fused"][2]
    fixed = prior[1]+emit.limb.PREP
    primary = sample[0]["control"]*(BITS-2)
    # Allow three extra seconds for the common cut and one for the modulus.
    left = q.YEAR-fixed-primary-slot-4
    assert left > 0
    print("Fixed, primary, slot, available seconds", fixed, primary, slot, left)
    print("Fixed, primary, remaining days", *(round(x/86400, 8) for x in (fixed, primary, left)))
    lo, hi = D(2)**62, D(2)**63
    choices = int(hi/hi.ln()-D("1.25506")*lo/lo.ln())
    rejection = (1-choices/(lo/2))**2048
    print("Prime choices lower, draw failure upper, other debit", choices, rejection, emit.queue.cost.fifo.LOSS)
    rng = Random(414)
    tested = [bool(fmpz(rng.randrange(1 << 62, 1 << 63, 2)+1).is_prime()) for _ in range(2048)]
    print("Control prime draws, first success", sum(tested), tested.index(True)+1)
    for depth, size in PANEL.items():
        bad = (BITS//depth+1)//62
        union = D(size)*bad/choices
        p = depth*q.EULER/BITS
        for mode, penalty in (("exact", D(0)), ("random", union+rejection)):
            room = D(".5")-emit.queue.cost.fifo.LOSS-penalty
            count = ceil(room.ln()/(1-p).ln())
            assert count <= size and (1-p)**count <= room < (1-p)**(count-1)
            score = room+D(".5")-(1-p)**size
            print("Depth, mode, bad primes, debit, p, full score, count, seconds per read at count and supply",
                  depth, mode, bad, *(round(x, 15) for x in (penalty, p, score)), count,
                  round(left/count, 9), round(left/size, 9))


if __name__ == "__main__":
    dense()
    quartics()
    fringe()
    with localcontext() as ctx:
        ctx.prec = 60
        deterministic()
        prices()
