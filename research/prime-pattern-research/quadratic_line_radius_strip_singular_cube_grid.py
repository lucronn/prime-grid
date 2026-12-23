"""Twenty-three prefix queries on one decimated progression."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod

from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_riesel import half_ladder, trace_ladder
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_homogeneous_margin import (
    A, EPS, FALSE, GRID, HIGH, L, LOG_HI, SQUARE, START, STRIDE, V_HI, Y, down, trial,
)
from quadratic_line_radius_strip_singular_riesel_window import gap


T = 23
WIDTHS = tuple(2**(T-j) for j in range(1, T+1))
STAGES = (4, 5, 6, 7, 8, 12)


def upper_root(x):
    assert x >= 0
    return F(isqrt(GRID**2*x.numerator//x.denominator)+1, GRID)


def rates(k):
    assert 0 <= k <= 24
    top = L+23+k
    cap = A+2+48_574_161
    assert 2**(22+k) < Y*Y
    assert cap+START+300+3 < L
    assert STRIDE+22+k+300 < START
    assert (top+1)//2+30+300 < STRIDE
    assert top*LOG_HI < 2**28 and top <= 3*A-2
    low = F(int(GRID/(V_HI*top*LOG_HI)), GRID)-EPS
    return top, low


def floors(k, stages):
    _, low = rates(k)
    R = 2**k
    previous_sd = F(0)
    empty = F(1)
    common = crude = sharp = F(0)
    for j, n in enumerate(WIDTHS[:stages]):
        mu = n*HIGH
        odd = n*low-n*(n-1)*(HIGH**2+EPS)
        assert 0 < odd < mu < 1
        variance = mu/R+n*n*(HIGH**2/Y+2*HIGH*(HIGH-low)+EPS)
        sigma = upper_root(variance)
        sd = min(F(1, 2), (1-empty)/2+previous_sd)
        common = common*(1-mu)+odd
        crude = crude*(1-mu)+odd-(sigma if j else 0)
        sharp = sharp*(1-mu)+odd-sigma*sd
        empty *= 1-mu
        previous_sd += sigma
    debit = sum(WIDTHS[:stages])*FALSE
    return common-debit, crude-debit, sharp-debit


def costs(k, stages):
    top, _ = rates(k)
    widths = WIDTHS[:stages]
    starts = sum(widths)
    worst = max(sum(widths[:j])+(n.bit_length()-1)*n+1 for j, n in enumerate(widths))
    assert worst == max(worst, starts) == 22*2**22+1
    prefix, tail = top-A-1, A-2
    proof = 2*(2*prefix+tail)*SQUARE
    separate = proof+F(8*prefix+3*tail, 1000)
    free = [int(290*86400-F(worst, 1000)-x) for x in (separate, proof)]
    print("k, stages, random bytes, scheduled visits, worst visits", k, stages,
          (START+STRIDE+k*stages+7)//8, starts, worst)
    print("Proof days, free seconds total and per query",
          float(proof/86400), float(separate/86400), *free, *(x//T for x in free))


def schedules():
    for r in STAGES:
        first = None
        for k in range(25):
            _, crude, sharp = floors(k, r)
            if k in (8, 12, 16, 20, 24):
                print("Stages, k, crude, sharp", r, k, down(max(0, crude)), down(max(0, sharp)))
            if sharp > F(1, 2) and first is None:
                first = k
        print("Shared stride with fresh starts, first grid k", r, down(floors(0, r)[0]), first)
    assert floors(20, 8)[2] > F(1, 2)
    costs(20, 8)
    costs(24, 12)


def descend(n, prefix):
    """Known odd parent. Every prefix to the left of the retained interval is even."""
    lo, hi = 0, n
    while hi-lo > 1:
        mid = (lo+hi)//2
        if prefix(mid):
            hi = mid
        else:
            lo = mid
    return lo


def all_supports():
    for n in (1, 2, 4, 8, 16):
        worst = odd = 0
        for marks in range(1 << n):
            visits = []
            def prefix(stop):
                visits.append(stop)
                return (marks & ((1 << stop)-1)).bit_count() % 2
            if prefix(n):
                pick = descend(n, prefix)
                assert marks >> pick & 1 and len(visits) == n.bit_length()
                odd += 1
            worst = max(worst, sum(visits))
        assert worst == (n.bit_length()-1)*n+1
        print("Length, odd supports, worst visits", n, odd, worst)


def grid_controls():
    # Use integer numerators throughout with denominator four per stage.
    profiles = []
    for column in range(16):
        profiles.append(tuple((column & ((1 << n)-1)).bit_count() for n in (4, 2, 1)))
    cases = naive_failures = 0
    for indices in product(range(16), repeat=4):
        columns = [profiles[i] for i in indices]
        totals = tuple(sum(row) for row in zip(*columns))
        odds = tuple(sum(x % 2 for x in row) for row in zip(*columns))
        success = 64-prod(4-x for x in odds)
        value = lower = 0
        for j, (p, x, cap) in enumerate(zip(odds, totals, (3, 2, 1))):
            old = value
            value = old*(4-cap)+p*4**j+old*(cap-p)
            lower = lower*(4-cap)+p*4**j+old*(cap-x)
            assert lower <= value
        assert success == value
        # Mix this grid equally with the empty grid. Independent stage marginals
        # falsely count cross-grid wins whenever multiple stages can succeed.
        naive = 512-prod(8-x for x in odds)
        naive_failures += naive > 4*success
        cases += 1
    assert naive_failures
    print("Grid supports, overestimates on mixing with empty", cases, naive_failures)


def divide_once(series, step, degree):
    mask = (1 << (degree+1))-1
    while step <= degree:
        series ^= (series << step) & mask
        step *= 2
    return series


def literal():
    checks = changed = 0
    for top in (32, 65, 129):
        mask = (1 << (top+1))-1
        series = euler_product(top, (1, 2, 4))
        for step in range(1, top+1):
            result = 1
            for copy in range(7):
                for i in range(1, top+1):
                    if (copy, i) != (0, step):
                        result ^= (result << i) & mask
            assert result == divide_once(series, step, top)
            changed += result != divide_once(series, step+1, top)
            checks += 1
    assert checks == changed
    print("Literal deletions and wrong-factor discrepancies", checks, changed)


def miniature(heights):
    stats = Counter()
    for a in heights:
        D = 2**a
        m = 15*D
        C = 8*m+D*(2*pow(D, -1, 15) % 15)-1
        degree = (C+(2+15*19)*m-7)//24
        series = euler_product(degree, (1, 2, 4))
        for s in (17, 18, 19):
            S = s*m
            deleted = divide_once(series, 4*S//24, degree)
            for u in range(3):
                base = C+u*m
                assert base < S
                marked = set()
                primes = set()
                for i in range(16):
                    label = base+i*S
                    assert label % 24 == 7 and label % 5 == 1 and label < D**3//4
                    k = (label+1)//D
                    prime = trial(label)
                    assert (not half_ladder(a, k, label) and gap(a, k)) == prime
                    assert (not trace_ladder(a, k, label) and gap(a, k)) == prime
                    if divisor_mark(label):
                        marked.add(i)
                    if prime:
                        primes.add(i)
                assert primes <= marked
                stats["grids"] += 1
                stats["labels"] += 16
                stats["primes"] += len(primes)
                stats["extras"] += len(marked-primes)
                odds = [sum(sum(c+4*i in marked for i in range(n)) % 2
                            for c in range(4)) for n in (4, 2, 1)]
                wins = 0
                for residues in product(range(4), repeat=3):
                    stats["draws"] += 1
                    stats["repeated"] += len(set(residues)) < 3
                    visits = []
                    for c, n in zip(residues, (4, 2, 1)):
                        def prefix(stop):
                            address = (base+(c+4*(stop-1))*S-7)//24
                            answer = deleted >> address & 1
                            assert answer == sum(c+4*i in marked for i in range(stop)) % 2
                            visits.append(stop)
                            return answer
                        if prefix(n):
                            i = c+4*descend(n, prefix)
                            assert i in marked
                            stats["prime picks"] += i in primes
                            wins += 1
                            break
                    assert len(visits) <= 3 and sum(visits) <= 9
                    stats["answers"] += len(visits)
                assert wins == 64-prod(4-x for x in odds)
                stats["mark picks"] += wins
    print("Heights", heights, dict(stats))


if __name__ == "__main__":
    schedules()
    all_supports()
    grid_controls()
    literal()
    miniature((8, 9))
    miniature((11, 13))
