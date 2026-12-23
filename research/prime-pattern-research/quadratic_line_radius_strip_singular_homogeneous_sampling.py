"""Rational debit bounds and finite controls for binary norm sampling."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd, isqrt, prod

from quadratic_line_radius_strip_ternary_line import trial


SLOTS = 7_460_379
ARM = 4_973_600
LOW = F(".999983458842")/SLOTS
HIGH = F("1.000016474535")/SLOTS
DEBIT = F("4.775e-9")
Y = 1 << 25
R2 = 4_500_000_000_000


def exp_bounds(x):
    first = sum(x**j/factorial(j) for j in range(81))
    return first, first+x**81/factorial(81)/(1-x/82)


def constants():
    # The elementary partial summation and split / inert product bounds.
    assert F(4*18+4, 10*isqrt(Y)) < F(".00132")
    assert 2*F(".00132")+F(1, Y-1) < F(".003")
    assert F(1, 1-F(".003")) < F("1.004")
    weight = F(166_096_416, 25)
    assert weight < exp_bounds(F("15.9"))[0]
    assert weight**2/(1-F(".006")) < 45*10**12
    assert 4*F(".00132")+F(32, Y-1) < F(".006")
    assert 2*F("15.9")+F(".006") < 32
    assert exp_bounds(F("8.543"))[1] < F(131072, 25) < exp_bounds(F("8.59"))[0]
    assert 1/exp_bounds(F("4.27"))[0]+F("4.3")**33/factorial(33)+F(1, Y-1) < F(".014")
    assert 166_096_416+32*131072+100 < 171_000_000
    assert 7*45*10**12*F(".014")+1 < R2
    assert F("1.004")**2*F("1.0001") < F("1.02")
    assert exp_bounds(F("9.53"))[1] < F(350000, 25)
    assert 350000*12+166_096_416+100 < 171_000_000
    assert F(332_192_831, 332_192_807-350000*12)*HIGH/LOW < F("1.014")
    assert F(2*332_192_831, 166_097_000-350000*12)*HIGH/LOW < F("4.12")
    assert F("1.014")*F("4.12") < F("4.21")


def certificate(size, arms, keep=F(1)):
    lo, hi = size*LOW*keep, size*HIGH*keep
    loss = max(abs(1-lo), abs(1-hi))
    first = F(1, 2)+lo*lo/(2*size)-loss*loss/2
    if arms == 2:
        first *= 2-hi-F(1, 2**90)
    return first-arms*DEBIT


def slots():
    for total, arms, cuts in ((SLOTS, 1, (".00033", ".00034")),
                              (ARM, 2, (".426", ".428"))):
        baseline = certificate(total, arms)
        print("arms, full floor", arms, float(baseline))
        for cut in cuts:
            floor = certificate(total, arms, 1-F(cut))
            assert (floor > F(1, 2)) == (cut == cuts[0])
            print("slot omission, floor", cut, float(floor))
        lo, hi = 0, total
        while hi-lo > 1:
            mid = (lo+hi)//2
            if certificate(mid, arms) > F(1, 2):
                hi = mid
            else:
                lo = mid
        print("retained per arm, dropped, crossing", hi, total-hi,
              float(certificate(hi-1, arms)), float(certificate(hi, arms)))
        per_proof = 553_654_713*F(".0066899224")
        for primaries in range(1, arms+1):
            available = (365-75)*86400-(primaries+1)*per_proof-F(arms*hi, 1000)
            print("primaries, fused seconds total, per retained slot",
                  primaries, int(available), float(available/(arms*hi)))


def points():
    for size, arms, delta in ((SLOTS, 1, F("8.2e-15")), (ARM, 2, F("9e-9"))):
        floor = certificate(size, arms)-arms*size*F("1.004")*delta
        assert floor > F(1, 2)
        print("arms, omission, mass floor", arms, float(delta), float(floor))
    delta = F("1.1e-14")
    phantom = (delta*SLOTS*(F(".996")-HIGH)
               -delta**2*SLOTS*(R2+SLOTS*F("1.02"))-DEBIT)
    assert phantom > F("6.71e-8") > SLOTS*HIGH**2/2
    print("one row, even-composite phantom lower", float(phantom))
    delta = F("3e-5")
    # Distinct unordered split primes. Keep the first omitted-point event.
    weight = sum(F("4.76")**t/factorial(t)*(2**t*delta)*(1-2**t*delta)
                 for t in range(1, 13))
    mean = LOW*ARM*weight-F(1, 2**80)
    lower = mean/(1+F("4.21")*mean)
    assert lower > F(".093")
    print("one arm, split phantom mean and probability lower", float(mean), float(lower))


def partitions(n, smallest=1):
    if not n:
        yield ()
    for e in range(smallest, n+1):
        for suffix in partitions(n-e, e):
            yield (e,)+suffix


def ranks():
    count = 0
    for k in range(1, 17):
        for exponents in partitions(k):
            ranks = [1]
            for e in exponents:
                new = [0]*(len(ranks)+e)
                for j, value in enumerate(ranks):
                    for x in range(e+1):
                        new[j+x] += value
                ranks = new
            center = ranks[k//2]
            total = prod(e+1 for e in exponents)
            assert max(ranks) == center and sum(ranks) == total
            assert total**4 <= 4**k*(1+3*k)*center**2
            count += 1
    print("central partitions", count)


def local():
    checks = 0
    for p, power in ((2, 6), (2, 7), (3, 1), (3, 2), (3, 3),
                     (5, 1), (5, 2), (7, 1), (7, 2)):
        q = p**power
        counts = Counter((4*x*x+3*y*y) % q for x, y in product(range(q), repeat=2))
        for c in range(q):
            if gcd(c, q) > 1 or (p == 2 and c % 8 != 7) or (p == 3 and c % 3 != 1):
                continue
            expected = 2*q if p < 5 else q-(1 if p % 3 == 1 else -1)*(q//p)
            assert counts[c] == expected
            checks += 1
    print("local counts", checks)


def representations(label):
    points = []
    for y in range(1, isqrt(label//3)+1, 2):
        square = label-3*y*y
        twice_x = isqrt(square)
        if twice_x % 4 == 2 and twice_x**2 == square:
            points.append((twice_x//2, y))
    expected = sum(1 if d % 3 == 1 else -1
                   for d in range(1, isqrt(label)+1) if label % d == 0)
    assert expected == len(points)
    return points


def toy(heights):
    stats = Counter()
    for a in heights:
        d = 1 << a
        m = 15*d
        start = 8*m+d*(2*pow(d, -1, 15) % 15)-1
        for u, b in product(range(8), range(4)):
            prime_mask = 0
            for i in range(5):
                label = start+m*(u+(17+b)*i)
                assert gcd(label, 30) == 1
                count = len(representations(label))
                prime = trial(label)
                assert not prime or count == 1
                prime_mask |= int(prime) << i
                stats["points"] += count
                stats["labels"] += 1
                stats["primes"] += prime
                stats["full false"] += count % 2 and not prime
                if count and count % 2 == 0:
                    assert not prime
                    stats["even slots"] += 1
                    stats["single deletions making phantom"] += count
                if count:
                    odd = sum(mask.bit_count() % 2 for mask in range(1 << count))
                    assert 2*odd == 1 << count
            k = prime_mask.bit_count()
            if 1 <= k <= 2:
                stats["eligible rows"] += 1
                for removed in range(6):
                    misses = sum((mask & prime_mask) == prime_mask for mask in range(32)
                                 if mask.bit_count() == removed)
                    expected = comb(5-k, removed-k) if removed >= k else 0
                    assert misses == expected
                    stats["subset masks"] += comb(5, removed)
    print("heights", heights, dict(stats))


if __name__ == "__main__":
    constants()
    slots()
    points()
    ranks()
    local()
    toy((7, 8))
    toy((9, 10))
