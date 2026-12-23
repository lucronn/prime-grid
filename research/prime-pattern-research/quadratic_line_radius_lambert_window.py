"""Strong endpoint filters on one-term rows and exact rank after projection."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

from flint import ctx, fmpz

from character import jacobi
from quadratic_line_middle import divisors
from quadratic_line_radius import H, X_BITS
from quadratic_line_radius_orientation import selected
from smooth import row_rank


def window(x, bits, wheel, slope, stats, all_units=False):
    cap = 1 << bits
    top = isqrt(4*x//(9*(wheel*slope)**2))
    u = (top+1) | 1
    m = (wheel*u)**2
    target = m*slope*slope
    a = x-1
    if not 43*x < 100*target < 46*x or gcd(a, target) != 1:
        return
    assert x < cap*m and slope*slope < cap
    h = a*a
    label = h-x*target
    width = x//cap
    side = width//16
    center = 11*x//16
    offset = -side if target % width < width//2 else 0
    start = center+offset
    e_start = (label+center-1)//center+offset
    assert 5*x//8 < start and start+side < 3*x//4
    assert 3*x//4 < e_start and e_start+side < 7*x//8
    stats["windows"] += 1
    stats["decreasing j"] += not offset
    residue = wheel**2
    step = 32 if all_units else 32*residue
    base = 9 if all_units else 9+32*((-8*pow(32, -1, residue)) % residue)
    first = start+(base-start) % step
    seen = {}
    for d in range(first, start+side, step):
        assert d % 32 == 9 and (all_units or d % residue == 1 % residue)
        if gcd(d, wheel) != 1:
            continue
        e = pow(d, -1, x)
        high = (h-d*e)//x
        stats["dyadic inputs"] += 1
        if not e_start <= e < e_start+side:
            continue
        assert d < e and d*e < h < d*(e+x)
        assert e % 32 == 25 and high//width == target//width
        assert d*e//(width*x) == label//(width*x)
        stats["same prefix"] += 1
        lifted = label*pow(d, -1, x*cap) % (x*cap)
        assert (lifted == e) == (high % cap == target % cap)
        if e != lifted:
            continue
        assert (high % residue == 0) == (e % residue == h*pow(d, -1, residue) % residue)
        if high % residue:
            continue
        stats["suffix and wheel"] += 1
        stats["nontrivial wheel"] += wheel > 1
        if gcd(d*e, a*u*3*5*7) != 1 or jacobi(d, a) != -1 or jacobi(e, a) != 1:
            continue
        assert selected(d) and not selected(e)
        assert (high % m == 0) == (d*e == label)
        assert seen.setdefault(high % m, high) == high
        stats["full restrictions"] += 1
        stats["misses odd trace"] += high % m != 0
        stats["nontrivial wheel retained"] += wheel > 1
    stats["distinct residues"] += len(seen)


def projected_rank():
    stats = Counter()
    for k, wheel, u in product(range(4, 10), (1, 7), range(1, 12, 2)):
        x = 2*4**k
        slopes = range(1, isqrt(x-2)//(wheel*u)+1, 2)
        n = len(slopes)
        if not n:
            continue
        rows = defaultdict(int)
        labels_seen = 1
        coprime = True
        primes = ordinary = 0
        for c, t in enumerate(slopes):
            label = (x-1)**2-x*(wheel*u*t)**2
            coprime &= gcd(labels_seen, label) == 1
            labels_seen *= label
            prime = bool(fmpz(label).is_prime())
            ds = divisors(label)
            selected_count = 0
            for d in ds:
                if selected(d):
                    rows[label//d] |= 1 << c
                    selected_count += 1
            assert selected_count*2 == len(ds)
            assert (selected_count == 1) == prime
            primes += prime
            ordinary += selected_count % 2
            stats["false composite bits"] += not prime and selected_count % 2
        assert rows.pop(1) == 2**n-1
        multi = sum(row.bit_count() > 1 for row in rows.values())
        rank = row_rank([2**n-1, *rows.values()])
        predicted = n-primes+int(primes > 0)
        stats["batches"] += 1
        stats["multi-column rows"] += multi
        stats["singleton rows"] += len(rows)-multi
        stats["wrong prime count from XOR"] += ordinary != primes
        stats["rank differs after summation"] += rank != int(ordinary > 0)
        if coprime:
            assert not multi and rank == predicted
            stats["coprime batches"] += 1
            stats["coprime rank"] += rank
        else:
            stats["other rank errors"] += predicted != rank
    assert stats["batches"] == 65 and stats["coprime batches"]
    assert stats["multi-column rows"] and stats["rank differs after summation"]
    print("Actual coefficient ranks", dict(stats))


def bounds():
    bits = 22_000_000
    cap = 2**28
    t = 10_923
    lower = Fraction(t*t, cap)
    upper = lower*(1+Fraction(139, cap))
    assert Fraction(44, 100) < lower < upper < Fraction(45, 100)
    assert Fraction(3, 4) < Fraction(16, 11)*Fraction(54, 100)-Fraction(1, 64)
    assert Fraction(16, 11)*Fraction(56, 100)+Fraction(1, 64) < Fraction(7, 8)
    graph_bits = X_BITS+bits-5
    assert graph_bits < 2**28
    error_bits = 134+29*256+68+(graph_bits+1)//2
    main_bits = X_BITS-3*bits-13-4*H-4-30
    rows = main_bits-1
    rank = 2*rows-X_BITS-79
    assert error_bits < rows and rank == 28_052_642
    print("Error ceiling and lower exponents for rows, residues, primitive rank",
          error_bits, rows, rank, rank-14)


if __name__ == "__main__":
    ctx.threads = 1
    counts = Counter()
    for k, length, wheel in product(range(8, 15), (2, 3, 5, 6), (1, 3, 7)):
        window(2*4**k, length, wheel, 1 if length < 5 else 3, counts)
    print("Endpoint windows", dict(counts))
    assert 0 < counts["decreasing j"] < counts["windows"]
    assert counts["misses odd trace"] and counts["nontrivial wheel"]
    broader = Counter()
    for k, length, wheel in product((13, 14), (2, 3), (3, 7)):
        window(2*4**k, length, wheel, 1, broader, all_units=True)
    print("All unit classes in two toy wheels", dict(broader))
    assert broader["misses odd trace"] and broader["nontrivial wheel retained"]
    projected_rank()
    bounds()
