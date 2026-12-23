"""Small controls and finite error budget for one ordinary divisor-pair bit."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, exp, gcd, isqrt, log, log1p, prod
from time import process_time

from flint import arb, ctx, fmpz

from cycle_bit import SQUARE_SECONDS
from quadratic_fold_sieve import inverse_square_checks
from quadratic_line_cubes import BAND, B, EXCEPTION_MASS, INDEX_BITS, RATE, U, W, first_term
from quadratic_line_start import K_BITS
from quadratic_single import order_proof
from structure import primes_through


NEW_U = 55_365_475
LOW_L, HIGH_L = 24_100_000, 24_228_000
SPLIT_COUNT = 1_031_727
X_BITS = 2*K_BITS+1
MAX_G_BITS = 256
PRIME_CAP = Q(".00000124")
ALLOWANCE = Q(".000387")


def split_logs(limit):
    """Upgrade the two-sign floor-quotient sieve to interval logarithms."""
    small = range(1, isqrt(limit)+1)
    keys = sorted(set(small).union(limit//i for i in small), reverse=True)
    log8 = arb(8).log()
    tables = [{}, {}]
    for group, residues in enumerate(((1, 7), (3, 5))):
        shifts = [(r, arb(r)/8, (arb(r)/8).lgamma()) for r in residues]
        for x in keys:
            count = -int(group == 0)  # exclude 1
            total = arb(0)
            for r, shift, initial in shifts:
                length = (x+8-r)//8
                count += length
                total += length*log8+(length+shift).lgamma()-initial
            tables[group][x] = count, total
    for p in range(3, isqrt(limit)+1, 2):
        sign = int(p % 8 in (3, 5))
        if tables[sign][p][0] == tables[sign][p-1][0]:
            continue
        logp = arb(p).log()
        for x in keys:
            if x < p*p:
                break
            for group in (0, 1):
                source = tables[group ^ sign]
                count, total = tables[group][x]
                a, b = source[x//p]
                c, d = source[p-1]
                tables[group][x] = count-(a-c), total-(b-d)-(a-c)*logp
    return tables


def wheel_bits():
    with ctx.workprec(100):
        primes = primes_through(2**12)[1:]
        checks = 0
        for group, table in enumerate(split_logs(2**12)):
            for x, (count, total) in table.items():
                chosen = [p for p in primes if p <= x and int(p % 8 in (3, 5)) == group]
                assert count == len(chosen) and total.overlaps(arb(prod(chosen)).log())
                checks += 1
        count, total = split_logs(B)[0][B]
        assert count == SPLIT_COUNT
        bits = total/arb(2).log()
        h = int(bits.floor().unique_fmpz())+1
        assert LOW_L < h <= HIGH_L
        print("Small wheel checks, log2 L, h", checks, bits, h)
        return h


def pair_check(a, z, t, factors, stats):
    n = a*a-2*(z*t)**2
    assert n == prod(p**e for p, e in factors)
    divisors = [1]
    for p, e in factors:
        divisors = [d*p**b for d in divisors for b in range(e+1)]
    count = sum(d*d < n for d in divisors)
    assert 2*count == prod(e+1 for _, e in factors)
    odd = [(p, e) for p, e in factors if e % 2]
    assert bool(count % 2) == (len(odd) == 1 and odd[0][1] % 4 == 1)
    g = gcd(a, t)
    assert a//g > 0 and gcd(a//g, z) == gcd(a//g, t//g) == 1
    if len(odd) == 1:
        p = odd[0][0]
        w = prod(q**(e//2) for q, e in factors)
        assert n == p*w*w and w % g == 0
        m = w//g
        assert (a//g)**2-2*(z*(t//g))**2 == p*m*m
        assert gcd(a//g, m) == gcd(z, m) == 1
        stats["prime divides gcd"] += g % p == 0
        stats["false bit with reduced square one"] += count % 2 and m == 1 and w > 1
    stats["labels"] += 1
    stats["imprimitive"] += g > 1
    stats["marked composites"] += count % 2 and len(divisors) > 2
    return len(divisors) == 2


def miniatures():
    stats = Counter()
    for k in (12, 18, 24):
        a = 2*4**k-1
        for u in sorted({3*k//4, 2*k//3+1}):
            z = 7*2**u
            t0 = first_term(z)
            count = 1+((4**k//2-1)//z-t0)//18
            period = 1 << (count.bit_length()-1)
            assert period >= 64
            for i in (*range(32), *range(period-32, period)):
                t = t0+18*i
                n = a*a-2*(z*t)**2
                assert n % 9 == 2 and n < 2**(6*u)
                factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
                prime = pair_check(a, z, t, factors, stats)
                assert prime == order_proof(n, 2**(2*u))
                stats["primes"] += prime
    print("Distinct miniature endpoints", dict(stats))
    stats = Counter()
    for g in (7, 17, 7*17, 7*17**2):
        factors = [(int(p), int(e)) for p, e in fmpz(17*g*g).factor()]
        pair_check(5*g, 2, g, factors, stats)
    assert stats["false bit with reduced square one"] == 2
    assert stats["prime divides gcd"] == 3
    print("Synthetic gcd cases", dict(stats))


def root_controls():
    cases = wrong = progressions = 0
    for p, e in product((7, 17, 23), (1, 2)):
        w = p**e
        for valuation in range(e+1):
            a = p**valuation
            count = sum((a*a-2*t*t) % (w*w) == 0 for t in range(w*w))
            assert count == (w if valuation == e else 2*p**valuation)
            assert count <= 2*gcd(w, a)
            wrong += count > 2
            cases += 1
    assert wrong
    a, z = 7**2*17*1_000_003, 2
    for g, m in product((1, 7, 17, 49), (1, 7, 17, 23, 7*23)):
        if gcd(a//g, m) != 1:
            continue
        start = -pow(18, -1, g) % g
        reduced = (1+18*start)//g
        roots = [j for j in range(m*m)
                 if ((a//g)**2-2*(z*(reduced+18*j))**2) % (m*m) == 0]
        assert len(roots) == 2**len(fmpz(m).factor())
        hits = [i for i in range(1024) if (1+18*i) % g == 0
                and (a*a-2*(z*(1+18*i))**2) % (g*m)**2 == 0]
        joined = sorted(i for r in roots for i in range(start+g*r, 1024, g*m*m))
        assert hits == joined
        progressions += 1
    print("Singular cases, failed simple bounds, reduced progressions", cases, wrong, progressions)


def graph_controls():
    inverse_square_checks()
    checks = spurious = 0
    for z in (4, 8, 12, 20, 28):
        d = z*z
        phi = sum(gcd(x, z) == 1 for x in range(d))
        for x in range(d):
            y = pow(x, phi-2, d)
            if gcd(x, z) == 1:
                assert x*x*y % d == 1
            else:
                spurious += x*x*y % d != 1
            checks += 1
    assert spurious
    for q in (11, 13, 19, 29, 37, 43):
        squares = {j*j % q for j in range(q)}
        count = sum((1-w*w*r)*pow(2, -1, q) % q in squares
                    for w, r in product(range(q), repeat=2))
        assert count <= (q*q-1)//2+q and 5*count < 3*q*q
    print("Inverse graph residues, spurious without units", checks, spurious)


def graph_budget(h):
    r_min = 2*K_BITS-NEW_U-HIGH_L-6
    r_max = 2*K_BITS-NEW_U-(LOW_L+1)-6
    v_min = r_min-MAX_G_BITS-1
    z_min, z_max = NEW_U+LOW_L, NEW_U+HIGH_L
    assert r_max+1 < 2*z_min
    assert 6*NEW_U > 4*K_BITS+3 and NEW_U < K_BITS
    assert 18 < 2**(2*K_BITS-NEW_U-HIGH_L-r_min-1)
    r = 2*K_BITS-NEW_U-h-6
    assert r_min <= r <= r_max and r-MAX_G_BITS > 1
    assert 2*K_BITS-1 > MAX_G_BITS and X_BITS-MAX_G_BITS > 2*z_max
    assert pow(2, X_BITS, 3) == 2
    assert X_BITS-NEW_U-h-r == 7
    print("Exact log2 R", r)
    print("Retuned log2 R range and lower log2 reduced length", r_min, r_max, v_min)
    # For W0=ceil(V/2^300) and Xg/(ZV)<2^9, T/D<2^618, WT/D<2^318 V.
    ratio = 9
    t_bound = 2*(ratio+300)
    area = 2*ratio+300
    assert t_bound == 618 and area == 318
    auxiliary = [p for p in primes_through(25_000) if p >= 11 and p % 8 in (3, 5)][:1024]
    assert len(auxiliary) == 1024
    q_bits = len(auxiliary)*15
    assert prod(auxiliary).bit_length() <= q_bits
    assert Q(3, 5)**len(auxiliary) < Q(1, 2**754)
    assert max(2*q_bits, t_bound+q_bits)+2 < v_min
    assert area+1-754+28 <= -407
    assert 1+2*z_max*Q(7, 10) < 2**27
    assert NEW_U+1 < 2**26 and 2*z_max < 2**28
    assert t_bound+30 <= 648
    error = 1+z_max+3*SPLIT_COUNT+26+648+2*q_bits+28
    assert error < v_min-3_000_000
    large = 3*(X_BITS-2*z_min)+SPLIT_COUNT+3
    assert large < v_min-400
    print("Graph Q bits, error log2 cap, m>=D log2 cap",
          prod(auxiliary).bit_length(), error, large)
    old_ratio = X_BITS-U-HIGH_L-INDEX_BITS
    old_charge = 1+U+LOW_L+3*SPLIT_COUNT+26
    assert old_ratio > 400_000 and old_charge > INDEX_BITS
    print("Original minimum log2 size ratio and crude frequency exponent", old_ratio, old_charge)
    return v_min


def false_budget(v_min):
    # Sum over all g|A by two Euler bounds, using exp(x) <= 1/(1-x) for small x.
    assert 3_560_040*EXCEPTION_MASS < 12**2
    assert 12*Q(5000, 4999) < 18*Q(69, 100)
    assert X_BITS//25 < INDEX_BITS-256
    large_g = Q(1, 2**(MAX_G_BITS//2-18))+Q(1, 2**256)
    assert v_min-201 >= 73_000_000
    assert Q(".000001239318653")/(1-Q(8, B-1)) < PRIME_CAP
    assert INDEX_BITS-2*100-MAX_G_BITS > 100
    total = EXCEPTION_MASS*B/(B-1)+Q(1, B-1)
    # Both g=1,m>1 and g>1,m>=1, excluding the successful g=m=1 case.
    small = PRIME_CAP*(1+Q(1, 2**100))*total/(1-total)
    assert 1+(X_BITS+1)*Q(7, 10) < 2**27
    middle = Q(25, 24*2**96)+Q(1, 2**272)+Q(1, 2**400)
    large_m = 2*middle
    risk = W*(large_g+small+large_m)
    assert risk < ALLOWANCE
    print("W risks from large gcd, small reduced squares, large reduced squares, combined",
          *map(float, (W*large_g, W*small, W*large_m, risk)))
    print("Plain square union debit before clipping", float(W*(EXCEPTION_MASS+Q(1, B))))


def schedules():
    def miss(x):
        assert 0 < x < 1 and 1+2*x-2*x*x > 0
        return 1-x+x*x

    for calls in (23, 24, 25):
        widths = (22,)*(calls-22)+(21, 20, 20)
        assert max(level+1+width-int(level == len(widths)-1)
                   for level, width in enumerate(widths)) == calls
        slots = sum(2**width for width in widths)
        endpoints = [[miss(mu*2**width/W) for width in widths] for mu in BAND]
        debit = ALLOWANCE*slots/W
        separate = 1-prod(map(max, zip(*endpoints)))-debit
        joint = 1-max(map(prod, endpoints))-debit
        assert joint >= separate > Q(1, 2)
        print("Calls, slots, separate and joint discovery floors",
              calls, slots, float(separate), float(joint))
        for extra in (Q(), Q(1, 1000), SQUARE_SECONDS):
            seconds = (4*K_BITS-1)*SQUARE_SECONDS+(4*K_BITS-2*NEW_U+1)*extra
            charged = 75*86400+Q(slots, 1000)
            spare = 365*86400-charged-2*seconds
            print("Proof days, days unallocated, days/call",
                  float(seconds/86400), float(spare/86400), float(spare/(86400*calls)))
            if calls == 23:
                rates = (RATE*(1-2/B), RATE*exp(float(EXCEPTION_MASS)))
                years = [(charged+seconds*(1+ceil(log(.5)/log1p(-p))))/(365*86400)
                         for p in rates]
                print("Equal-rate direct T4 years", *map(float, years))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    miniatures()
    root_controls()
    graph_controls()
    false_budget(graph_budget(wheel_bits()))
    schedules()
    print("CPU excluding imports", process_time()-start)
