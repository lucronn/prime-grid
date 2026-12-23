"""Direct root, CRT loss, conditional probability and price checks."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, gcd, prod


CAP = {1: Q("9e-7"), 2: Q("1.5e-12"), 3: Q("3.897e-18")}
EXCESS = {2: Q(".00000287"), 3: Q(".00001002")}
PRIMES = (17, 23, 31, 41, 47)
N = 65_536
W = 2**23
ORDER = 65_537


def tuples(k):
    return combinations((-2, -1, 0, 1), k)


def gap_label_product(x, wheel, indices, period):
    gaps = {j-i for i, j in combinations(indices, 2)}
    return prod((x-1)**2-x*(wheel*period*d)**2 for d in gaps)


def root_check():
    stats = Counter()
    for a in (7, 9, 13):
        x = 2**a
        for wheel in (1, 7):
            for q in PRIMES:
                if gcd((x-1)*wheel, q) > 1:
                    continue
                for period in range(q):
                    roots = {}
                    for i in range(-2, 2):
                        roots[i] = {
                            h for h in range(q)
                            if ((x-1)**2-x*wheel**2*((2*i+1)*period+2*h)**2) % q == 0
                        }
                        assert len(roots[i]) == 2
                    for k in (2, 3):
                        for indices in tuples(k):
                            union = set().union(*(roots[i] for i in indices))
                            gap = gap_label_product(x, wheel, indices, period)
                            assert (len(union) < 2*k) == (period*gap % q == 0)
                            stats["tests"] += 1
                            stats["period only"] += period == 0 and gap % q != 0
                            stats["gap only"] += period != 0 and gap % q == 0
    assert stats["period only"] and stats["gap only"]
    print("Forbidden roots", dict(stats))


def crt_check():
    stats = Counter()
    primes = PRIMES[:3]
    for k in (2, 3):
        w = {p: Q(p, p-1)**(2*k)-1 for p in primes}
        for indices in tuples(k):
            def bad_product(j):
                period = 31+6*j
                return period*gap_label_product(128, 1, indices, period)

            count = {p: sum(bad_product(j) % p == 0 for j in range(p)) for p in primes}
            assert max(count.values()) <= 1+2*comb(k, 2)
            for size in (1, 19, 113):
                values = [bad_product(j) for j in range(size)]
                direct = sum(prod(1+w[p] for p in primes if m % p == 0) for m in values)
                exact, main, endpoint = Q(1), Q(1), Q()
                for r in range(1, 4):
                    for subset in combinations(primes, r):
                        d = prod(subset)
                        hit = sum(m % d == 0 for m in values)
                        rho = prod(count[p] for p in subset)
                        weight = prod(w[p] for p in subset)
                        assert abs(hit-Q(size*rho, d)) <= rho
                        exact += weight*hit/size
                        main += weight*rho/d
                        endpoint += weight*rho/size
                assert exact == direct/size and abs(exact-main) <= endpoint
                assert main == prod(1+w[p]*count[p]/p for p in primes)
                stats["averages"] += 1
                stats["main too small"] += main < exact
    assert stats["main too small"]
    print("CRT expansion", dict(stats))


def check_limits():
    base, top = 2**20, 2**64
    log_two = Q(".69314718055")
    assert 82_292_744+3*332_192_834 < 1_100_000_000
    assert 7*44*Q(".694") < 220 and 1540 < 2224*log_two
    assert 82_292_400-2224 > 100
    for k in (1, 2, 3):
        main = Q(".31161166")*(41_146_000-20*k)*log_two/Q("7.696031554")
        assert factorial(k)/main**k+Q(1, 2**480) < CAP[k]
        length_bits = 82_292_729 if k == 1 else 82_292_742
        assert 2*41_146_000+25*(4*k-2) <= length_bits-480
        if k == 1:
            continue
        roots = 1+2*comb(k, 2)
        coefficient = Q(2*k*base, base-2*k)
        assert coefficient < 7
        small = roots*coefficient*(Q(1, 4*base)+Q(2, base**2))
        large = Q(2*k*1_100_000_000, 64*(top-1))
        bound = (1/(1-small)+Q(1, 2**100))/(1-large)-1
        assert bound < EXCESS[k]
        print("Order, upper excess", k, float(bound))
    assert CAP[1]*(Q(1, 2**27)+Q(1, 2**100)) < Q(1, 2**47)
    bits = 2*(82_292_400+2*82_292_872+128*17)
    assert bits == 8*61_720_080
    assert 6*Q(1, 2**128)+255*Q(1, 2**500) < Q(1, 2**120)


def prices(total):
    square = Q(".0066899224")
    k = 83_048_208
    available = []
    for doubling in (0, Q(".001"), square):
        path = (4*k-1)*square+2*k*doubling
        remaining = 290*86400-2*path-Q(total*N, 1000)
        available.append(remaining)
    print("Slots, per answer and per planned row", total*N,
          [v//8 for v in available], [v//total for v in available])


def probability():
    mean = Q(".87")*N/W*(1-Q(1, 2**27))*(1-Q(1, 2**139))
    pair = comb(N, 2)*CAP[2]
    p = mean-pair
    delta = pair*EXCESS[2]
    gamma = comb(N, 3)*CAP[3]*(1+EXCESS[3])
    charge = N*(Q(".0004")/W+Q(1, 2**47))
    tiny = Q(1, 2**120)
    threshold = p+Q(".00001")
    print("Good reference, shortfall, triple debit", float(p), float(delta), float(gamma))
    complete, priority, refined = {}, {}, {}
    for m in range(1, 129):
        def generic(x):
            return (1-Q(m-1, ORDER))*(m*x-comb(m, 2)*x*x)

        def two_term(x):
            return m*x-comb(m, 2)*(1+Q(1, ORDER))*x*x

        assert 1-(m-1)*(1+Q(1, ORDER))*threshold > 0
        assert generic(threshold) >= two_term(p)
        complete[m] = generic(p)-m*delta
        priority[m] = complete[m]-m*(m-1)*p*gamma
        refined[m] = two_term(p)-m*delta-m*(m-1)*threshold*gamma
        assert 0 < priority[m] <= complete[m] < 1-m*gamma
        assert 0 < refined[m] < 1-m*gamma

    def floor(left, right, table):
        first, second = table[left], table[right]
        loss = (left+right)*charge+tiny
        if table is complete:
            return first+(1-first)*second-(left+right)*gamma-loss
        return first+(1-first-left*gamma)*second-loss

    for left, right in ((128, 127), (103, 106)):
        results = [floor(left, right, table) for table in (complete, priority, refined)]
        assert results[0] > Q(".53") if left == 128 else results[-1] > Q(".50")
        print("Lengths, full debit, priority, two-term", left, right, *map(float, results))
        prices(left+right)
    for m in range(2, 129):
        increment = refined[m]-refined[m-1]
        assert increment*(1-max(refined.values())) > gamma+charge
        assert 128*increment < 1
    for total in (208, 209):
        best, left = max((floor(l, total-l, refined), l) for l in range(total-127, 129))
        assert (best >= Q(1, 2)) == (total == 209)
        print("Best at total", total, left, total-left, float(best))


if __name__ == "__main__":
    root_check()
    crt_check()
    check_limits()
    probability()
