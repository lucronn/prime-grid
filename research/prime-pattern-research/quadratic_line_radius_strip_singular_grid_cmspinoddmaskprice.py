"""Small wheel and lattice checks for mask-free ordinary parity."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, isqrt, log, prod

from quadratic_line_radius_strip_singular_grid_cmspinmaskseven import HEIGHT, K
from quadratic_line_radius_strip_singular_grid_cmspintail import factors


W = 55000000
D_BITS = K-W
R = K-D_BITS//2
B = 1 << 20
M = W-75
U = R-75-2*B
LEVEL = 74000000
LIMIT = 1 << 16
SIZES = {20: 7117969, 21: 14235939, 22: 28471879}
LOSS = {20: 2151178, 21: 4302362, 22: 8604727}
RATES = {False: F(506, 10**11), True: F(138, 10**11)}


def wheel():
    prime = bytearray([1])*(LIMIT+1)
    for p in range(2, isqrt(LIMIT)+1):
        if prime[p]:
            prime[p*p::p] = bytes((LIMIT-p*p)//p+1)
    # Round individual factors of the three products upwards after each step.
    scale = 10**18
    constant = all_primes = without_seven = scale
    for p in range(3, LIMIT+1, 2):
        if not prime[p]:
            continue
        if p % 8 in (1, 7):
            constant -= constant//(p-1)**2
            denom = (p-2)*(p+1)
            all_primes += (2*all_primes+denom-1)//denom
            if p != 7:
                without_seven += (2*without_seven+denom-1)//denom
        else:
            constant += (constant+p*p-2)//(p*p-1)
    inert_upper = F(constant, scale)*F(LIMIT+1, LIMIT)
    assert inert_upper < F(1154, 1000)
    tail = F(4, (LIMIT-1)**2)+F(1, 2*(LIMIT-1))+F(4, B)
    z = F(1, B**2)
    assert (3-z)/(1-z)**2/(1-F(1, B))**2 < 4
    ideal = F(6232, 10000)*F(6931, 10000)*(LEVEL-20)/2
    print("Frozen and inert multiplier, ideal lower", float(inert_upper), float(ideal))
    for strike, prefix in ((False, all_primes), (True, without_seven)):
        mass = F(prefix, scale)/(1-tail)-1
        sieve = (1+F(1, 1 << 256))*F(1154, 1000)*mass/ideal
        total = sieve+F(3, 1 << 64)+F(28, 1 << 96)+F(1, 1 << 120)
        assert total < RATES[strike]
        print("Seven struck, mass, total per slot", strike, float(mass), float(total))


def exponents():
    assert D_BITS > 2*W+7 and 3*(D_BITS-1) > HEIGHT
    h = U-D_BITS//2
    assert max(-h, 2*W+7-D_BITS, U+1-D_BITS)+2 < -2*745300
    assert 2*(R-75)-(U-128)-M-U < -512
    assert R-75-M-U < -512
    assert HEIGHT-2*(M+U-128)-M+2*B+76 < -512
    area = M+U-2*(2*B+384)-2
    divisors = (2*R+14)//20
    assert (2*LEVEL+1)*F(694, 1000) < 1 << 27
    assert M+2 < 1 << 26
    mixed = 6+F(2*LEVEL+80*27+26+divisors-area, 2)
    ordinary = 5+2*LEVEL+8*27-area
    axis = 5+9*27+U+1-area
    assert max(mixed, ordinary, axis)+192+2 < -180000
    print("Area, divisor bits, mixed, constant, axis", area, divisors, mixed, ordinary, axis)
    for delta in (1024, 13400):
        assert (2/(36*log(2))+log(delta/36))/(40*log(2)) < 1
        endpoint = 75-W+4096*delta+2*(20*2.77+log(2048*delta/36)+.002)/log(2)
        assert endpoint < -740 and 2048*delta < HEIGHT-25
        print("Terminal parameter, rounding log upper", delta, endpoint)


def step(value, lag, recovery, err, bits, delta):
    size = SIZES[lag]
    first = F(95*36999*size, 100*10000*HEIGHT)/F(693147181, 10**9)
    upper = F(37003, 10000*99999999)/F(2302585092, 10**9)
    second = F(105, 100)*upper**2*(size**2+3*size/F(665848, 10**7)**2)*(1+F(3, 10**12))
    assert first > second and 4*value <= 3*recovery
    assert 1-(first-second)-err*size > 0
    loss = F(LOSS[lag], 10**9)*F(39, bits)**16*F(288, delta)*F(10023, 10000)
    if recovery != 1:
        loss *= F(22, 21)
    loss += F(1, 1 << 490)
    return value+(recovery-value)*(first-second)-max(value, recovery-value)*err*size-loss


def schedule(strike, bits, delta, questions):
    err = RATES[strike]
    best = F(0)
    plan = []
    for q in range(20, questions+1):
        options = [(best, plan)]
        for lag in (20, 21, 22):
            for recovery, extra in ((F(1), 1), (F(40, 49), 0)):
                needed = lag+extra
                if needed > q:
                    continue
                value, suffix = (best, plan) if needed < q else (F(0), [])
                score = step(value, lag, recovery, err, bits, delta)
                options.append((score, [(lag, recovery)]+suffix))
        previous = best
        best, plan = max(options, key=lambda pair: pair[0])
    debit = F(2, 1000)+F(1, 1 << 256)
    assert previous-debit < F(1, 2) < best-debit
    expected = [22, 22, 21, 21, 20, 20] if strike else [21]*7+[20, 20]
    assert [lag for lag, _ in plan] == expected
    assert sum(SIZES[lag] for lag in expected) == (99651574 if strike else 113887511)
    assert [f for _, f in plan] == [1]*(len(plan)-3)+[F(40, 49)]*3
    assert all(min(i+1, len(plan)-1)+lag+int(f == 1) <= questions
               for i, (lag, f) in enumerate(plan))
    return float(previous-debit), float(best-debit)


def prices():
    prefix = HEIGHT-D_BITS-1
    squares = 2*prefix+D_BITS-2
    linear = 9*prefix+2*(D_BITS-2)+16
    proof = [(2*squares*.0066899224+linear*rate)*HEIGHT/332192847/86400
             for rate in (.001, 0.)]
    for bits, delta in ((36, 13400), (38, 1024), (39, 1024), (40, 1024)):
        active = ceil(2**(bits-7)+(2**(bits-1)+4.144*2**(bits/2))/((bits-5)*log(2)))
        sieve = (active*52e-6+1e-8*2**(bits-1)+5e-8*(2*active+363*2.77)+1)/86400
        for strike, q in ((False, 28), (True, 25)):
            floors = schedule(strike, bits, delta, q)
            days = [(365-75-1/24-sieve-cost)/q for cost in proof]
            print("TF, delta, answers, floors, sieve, allowances", bits, delta, q, floors, sieve, days)


def controls():
    checks = failures = 0
    for rate_value in (F(1), F(40, 49)):
        for fraction, z, false in product((F(0), F(1, 2), F(3, 4)), range(7), range(5)):
            v = rate_value*fraction
            actual = rate_value*(z == 1 and not false)+v*((z+false) % 2 == 0)
            baseline = v+(rate_value-v)*z*(2-z)
            assert actual >= baseline-max(v, rate_value-v)*false
            failures += actual < baseline-(rate_value-v)*false
            checks += 1
    assert failures
    print("Continuation cases and wrong asymmetric charges", checks, failures)


def tiny(primes, boxes):
    stats = Counter()
    for p in primes:
        split = p % 8 in (1, 7)
        assert sum((2*y*y-x*x) % p == 0 for x, y in product(range(p), repeat=2)) == (
            2*p-1 if split else 1)
        roots = set()
        for y, x in product(range(p*p), repeat=2):
            if (2*y*y-x*x) % (p*p) == 0:
                roots.add((x, y))
        assert len(roots) == (3*p*p-2*p if split else p*p)
        stats["square residues"] += len(roots)
        # A frozen second coordinate is a unit, even when shifted by this prime.
        for y in (1, 1+p, 1+2*p):
            exact = sum((2*y*y-x*x) % (p*p) == 0 and (2*y*y-x*x) % (p**3) != 0
                        for x in range(p**3))
            assert exact == (2*(p-1) if split else 0)
            stats["frozen"] += 1
    for a, b in boxes:
        for m in range(1, 64, 2):
            if gcd(m, 105) > 1 or any(e != 1 for _, e in factors(m)):
                continue
            roots = [r for r in range(m) if (r*r-2) % m == 0]
            if not roots:
                continue
            least = min([a*b]+[max(abs(j)*b, abs(k)*a) for j in range(-a, a+1)
                                for k in range(-b, b+1) if (j or k) and
                                (2*(105*j)**2-(360*k)**2) % m == 0])
            for r in roots:
                counts = Counter((105*r*j-360*k) % m for j in range(a) for k in range(b))
                for offset in range(m):
                    assert abs(counts[offset]*m-a*b)*least <= 6*m*(least+a*b)
                    stats["lattice translates"] += 1
    print("Tiny boxes", dict(stats))


if __name__ == "__main__":
    tiny((3, 5, 7, 11), ((9, 5), (17, 7)))
    tiny((13, 17, 23, 31), ((19, 11), (39, 13)))
    controls()
    exponents()
    wheel()
    prices()
