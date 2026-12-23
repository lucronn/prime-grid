"""Distinguishable low inputs with the same complete live bitmap."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, factorial, gcd, isqrt, prod

from prime_norm_window_guarded_rows import prime
from prime_norm_window_wheel_maskrank import crt
from prime_norm_window_wheel_buchstab import V_BITS, SLOPE_BITS

INTERCEPT = 6_960_000
LOG2_LOW = F(69314, 100000)
LOG2_HIGH = F(69315, 100000)
E_UP = F(271829, 100000)


def exp_lower(x, n=9):
    return sum(x**j/factorial(j) for j in range(n+1))


def physical():
    # All constants in the certificate use rational bounds.
    assert exp_lower(F(1), 10)+F(12, 11*factorial(11)) < E_UP
    base = 1/(2*(25*LOG2_LOW)**2)
    end = 1/(2*(36*LOG2_LOW)**2)
    theta = F(25, 36)*(1-base)/(1+end)
    assert theta*exp_lower(F(3679, 10000)) > 1
    mass = F(736, 1000)
    assert 2*(F(3679, 10000)+F(1, 2**36)) < mass
    assert mass/(1-F(1, 64)) < F(3, 4)
    degree = F(27, 10)
    # exp(x) <= 1 / (1 - x/n)**n for 0 <= x < n.
    tail = E_UP*mass/degree
    assert tail < (1-F(4, 5)/(degree*100))**100
    assert exp_lower(F(1, 10)) > F(16, 15)
    assert F(3, 4)/LOG2_LOW < F(1083, 1000)
    events = F(125506, 100000)*2**36/(36*LOG2_LOW)+2**19
    assert events < F(82, 100)*2**32
    assert 2*E_UP*events/degree < 2**33
    assert F(2)*E_UP*mass/2 > 1
    assert V_BITS-INTERCEPT-74-72-3-166096404 > 200
    assert 2**19*2**-25 == 1/64
    assert (140_850_000+20)//36 + 2**19 < 658_091_358
    for b in (34, 36):
        choices = 2**b/(b*LOG2_HIGH)-F(125506, 100000)*2**(b-1)/((b-1)*LOG2_LOW)
        assert choices > 4*2**18
        both_fail = (F(2**18, 2**(b-1)-1))**2+F(1, 2**118)
        debit = F(3679, 10000)*(1+F(1, 2**25))+F(2**b, 2**118)+2**19*both_fail
        assert debit < F(37, 100)
        print("deletion alternatives", b, int(choices), "excluded", f"{float(debit):.8f}")
    for length, cap in ((262144, 115728), (262144, 116072), (239674, 115372)):
        # Use a linear upper envelope for rounding h. Both slopes in
        # s are positive after including the CRT and endpoint debits.
        assert 33*degree-72 > 0
        crt_bits = 74*(cap-1)
        support = ceil(crt_bits+33*(degree*length+2))
        required = ceil(F(1083, 1000)*length)+5
        for slope in (90_000_000, 140_040_000, 140_850_000, 141_000_000):
            slack = SLOPE_BITS-slope-support-required
            if slope <= 140_040_000 or slope == 140_850_000 and cap == 115728:
                assert slack > 0
            if slope == 141_000_000 and length == 262144:
                assert slack < 0
            print("width", length, cap, "low", INTERCEPT+slope,
                  "support", support, "margin", slack)
    print("prefix bytes", (INTERCEPT+140_850_000)//8)


def finite_sieve():
    primes = (5, 7, 11, 13, 17)
    counter = Counter()
    for size in (1, 2):
        for index in range(5):
            bad = {q: {(index+i*2) % q for i in range(size)} for q in primes}
            product_mass = prod(1-F(len(bad[q]), q) for q in primes)
            for width in (13, 51, 211, 512):
                survivors = sum(all(x % q not in bad[q] for q in primes) for x in range(width))
                for degree in (2, 4):
                    ref = F(0)
                    error = 0
                    direct = 0
                    for order in range(degree):
                        for subset in combinations(primes, order):
                            m = prod(subset)
                            for values in product(*(bad[q] for q in subset)):
                                start, step = crt(zip(subset, values))
                                assert step == m
                                direct += (-1)**order*len(range(start, width, step))
                                ref += F((-1)**order, m)
                                error += 1
                    term = sum(prod(F(len(bad[q]), q) for q in subset)
                               for subset in combinations(primes, degree))
                    assert product_mass-term <= ref <= product_mass
                    assert width*ref-error <= direct <= survivors
                    counter["comparisons"] += 1
                    counter["endpoints needed"] += width*ref > survivors
                    counter["lower too small"] += direct < 0
    assert min(counter.values()) > 0
    print("finite sieve", counter)


A = 17
H = 72*5*7*11
EARLY = tuple(p for p in range(13, 54) if prime(p))
INERT = tuple(p for p in range(54, 220) if p % 8 == 7 and prime(p))
V = 2**65
R = 2**56


def panel(start, slope, length, offset):
    return [A+H*(start+offset+i*(1+2*slope)) for i in range(length)]


def prescribed(rows, length, live, kept, k, m, offset, stats):
    (va, ta), (vb, tb) = rows
    delta = [va-vb+2*j*(ta-tb) for j in range(length)]
    pivot = next(i for i in kept if delta[i])
    stats["fixed pivot fails"] += pivot != kept[0]
    stats["nonzero pivot"] += pivot > 0
    qp = next(p for p in INERT if delta[pivot] % p)
    low = vb+offset+pivot*(1+2*tb)
    target = (qp-A)*pow(H, -1, qp**2)-delta[pivot]
    first, step = crt(((2**k, low), (qp**2, target)))
    first += (V//4-first+step-1)//step*step
    removed = sorted(set(range(length))-set(live))
    for y in range(first, first+step*1024, step):
        assert y < V//2
        anchor = A+H*y
        if not prime(anchor):
            continue
        if any((anchor+H*delta[pivot]) % q == 0 for q in EARLY):
            stats["lost opposite pivot"] += 1
            continue

        def line(row, j, t):
            signed = delta[j] if row == 0 else 0
            return anchor+H*(signed+(j-pivot)*(1+2*(tb+(t << m))))

        def root(row, j, q):
            return -line(row, j, 0)*pow(H*(j-pivot)*2**(m+1), -1, q) % q

        choices = iter(EARLY[::-1])
        conditions = []
        for j, row in product(removed, range(2)):
            pair = next(choices), next(choices)
            for q in pair:
                u = root(row, j, q)
                if all(line(1-row, i, u) % q for i in live):
                    conditions.append((q, u))
                    break
                stats["opposite spoiled"] += 1
            else:
                break
        else:
            break
    else:
        raise AssertionError("no simultaneous prime anchor")
    upper = iter(p for p in INERT if p != qp)
    kills = {}
    for j in kept:
        if j != pivot:
            for row in range(2):
                q = next(upper)
                kills[row, j] = q
                conditions.append((q, root(row, j, q)))
    base, stride = crt(conditions)
    for t in range(base, R >> m, stride):
        if any(line(row, j, t) % (q*q) == 0 for (row, j), q in kills.items()):
            stats["second power"] += 1
            continue
        slopes = [ta+(t << m), tb+(t << m)]
        v = y-offset-pivot*(1+2*slopes[1])
        starts = [v+va-vb, v]
        assert all(0 <= x < V for x in starts)
        assert starts[0] >> k == starts[1] >> k
        assert [v % (2**k) for v in starts] == [va, vb]
        labels = [panel(v, t, length, offset) for v, t in zip(starts, slopes)]
        bitmaps = [tuple(j for j, n in enumerate(group) if all(n % q for q in EARLY))
                   for group in labels]
        if bitmaps != [live, live]:
            stats["incidental strike"] += 1
            continue
        break
    else:
        raise AssertionError("no slope")
    for row, group in enumerate(labels):
        for j, n in enumerate(group):
            assert n == line(row, j, t)
        for j in kept:
            if row == 1 and j == pivot:
                assert group[j] == anchor
                continue
            q = qp if j == pivot else kills[row, j]
            assert group[j] % q == 0 and group[j] % (q*q)
            assert q % 8 == 7
    assert [[i for i in kept if prime(group[i])] for group in labels] == [[], [pivot]]
    stats["witnesses"] += 1
    stats["gapped"] += kept[-1]-kept[0] >= len(kept)
    stats["dropped"] += len(kept) < len(live)
    stats["entire"] += len(live) == length


def constructions():
    for length, k, m, offset in ((3, 2, 1, 0), (4, 1, 2, 31)):
        stats = Counter()
        indices = range(length)
        prefixes = tuple(product(range(2**k), range(2**m)))
        for size in range(2, length+1):
            for live in combinations(indices, size):
                for r in range(2, size+1):
                    for kept in combinations(live, r):
                        for rows in combinations(prefixes, 2):
                            prescribed(rows, length, live, kept, k, m, offset, stats)
        assert all(stats[key] for key in ("opposite spoiled", "second power", "dropped",
                                          "fixed pivot fails", "entire", "gapped"))
        print("CRT panels", length, stats)


def direct_norms():
    # A separate dense search, without choosing any auxiliary primes.
    # Both rows receive the *same* high bits and the same live set.
    stats = Counter()
    for first in (0, 1024):
        prefixes = list(product(range(2), repeat=2))
        open_pairs = {(rows, mask) for rows in combinations(range(4), 2)
                      for size in (2, 3) for mask in combinations(range(3), size)}
        for v, t in product(range(first, first+1024, 2), range(0, 32, 2)):
            table = []
            for av, at in prefixes:
                labels = [17+72*(v+av+j*(1+2*(t+at))) for j in range(3)]
                live = tuple(i for i, n in enumerate(labels) if gcd(n, 35) == 1)
                nonzero = [i for i in live if prime(labels[i])]
                table.append((labels, live, nonzero))
            for left, right in combinations(range(4), 2):
                a, mask, x = table[left]
                b, other, y = table[right]
                item = ((left, right), mask)
                if mask != other or item not in open_pairs or sorted([len(x), len(y)]) != [0, 1]:
                    continue
                words = []
                for group in (a, b):
                    word = 0
                    for index, j in enumerate(mask):
                        n = group[j]
                        count = sum(isqrt(n-2*w*w)**2 == n-2*w*w
                                    for w in range(1, isqrt(n//2)+1))
                        weight = 948819*prod(count-r for r in (0, 2, 4, 8, 16, 32))
                        word += (2*index+1)*weight
                    words.append(word % 2**20)
                if sorted(w % 2 for w in words) == [0, 1] and 0 in words:
                    open_pairs.remove(item)
                    stats["independent witnesses"] += 1
            if not open_pairs:
                break
        print("dense controls", first, "missing", len(open_pairs))
        assert not open_pairs
    print(stats)


if __name__ == "__main__":
    physical()
    finite_sieve()
    constructions()
    direct_norms()
