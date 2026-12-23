"""Compute the TF17 wheel, verify its support, and bound the marginal product."""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction
from math import exp, factorial, fsum, isqrt, log, pi, prod, sqrt

from prime_norm_window_wheel_quarticfiniteindex import SCALE, lower_log, series
from prime_norm_window_wheel_quarticindex import primes_to


LIMIT = 1 << 17


def census():
    # Sieve the first prime divisor of every number, including even periods.
    first = list(range(LIMIT))
    for d in range(2, isqrt(LIMIT)+1):
        if first[d] != d:
            continue
        for n in range(d*d, LIMIT, d):
            if first[n] == n:
                first[n] = d
    primes = [p for p in range(3, LIMIT) if first[p] == p]
    exponents = Counter()
    order_powers = Counter()
    for p in primes:
        period = p-1
        residual = Counter()
        n = period
        while n > 1:
            ell = first[n]
            residual[ell] += 1
            n //= ell
        for ell, k in residual.items():
            exponents[ell] = max(exponents[ell], k)
            while period%ell == 0 and pow(-2, period//ell, p) == 1:
                period //= ell
                residual[ell] -= 1
            order_powers[ell] = max(order_powers[ell], residual[ell])
        assert pow(-2, period, p) == 1
        assert all(pow(-2, period//ell, p) != 1 for ell in residual if period%ell == 0)

    full = prod(p**e for p, e in exponents.items())
    actual = prod(p**e for p, e in order_powers.items())
    assert full%actual == 0

    # Independent sieve. Recover each maximal prime power by the existence
    # of a prime in its 1 progression, without factoring individual periods.
    prime = bytearray([1])*LIMIT
    prime[0] = prime[1] = 0
    for p in range(2, isqrt(LIMIT)+1):
        if prime[p]:
            prime[p*p::p] = bytes(len(range(p*p, LIMIT, p)))
    check = {}
    for ell in range(2, LIMIT):
        if not prime[ell]:
            continue
        k = 0
        power = ell
        while power < LIMIT and any(prime[1+power::power]):
            k += 1
            power *= ell
        if k:
            check[ell] = k
    assert check == exponents and len(primes)+1 == sum(prime)
    print("odd primes, support, max, 2, 3", len(primes), len(exponents), max(exponents),
          exponents[2], exponents[3])
    print("full bits, log, order bits, log, ratio", full.bit_length(), log(full),
          actual.bit_length(), log(actual), full//actual)
    print("missing powers", sorted((p, e-order_powers[p]) for p, e in exponents.items()
                                   if e > order_powers[p])[:20])
    return exponents


LOW, HIGH, K = 180_000, 115_000_000, 3000
BOUND = HIGH//K
LOG_TWO = series(2, 1)


def check_constants(base):
    assert len(base) == 2334 and max(base) == 65393
    assert base[2] == 16 and 2**16 > BOUND
    assert set(primes_to(3832)) <= set(base) and 3833 not in base
    assert 3833**6 > 2**64 and 2**64 < prod(primes_to(53))
    assert prod(p**e for p, e in base.items()).bit_length() == 30726
    assert 30790*log(2) < 21343 and 21343+log(10**15) < 21378
    assert (2*83048202-1)*log(2) > HIGH and (2*84096777+1)*log(2) < 117_000_000

    # All constants here are deliberately rounded outwards.
    lost = sum(Fraction(1, p**(base[p]+1)*(p-1)) for p in primes_to(8192) if p != 2)
    lost += Fraction(1, 8192)
    assert lost < Fraction(174, 10**6)
    step = exp(.1)-1
    assert .105 < step < .10518
    assert .5-2.25*log(LOW)/LOW > .499
    assert .5-(.75*log(LOW)+21343-log(.105))/LOW > .38
    assert 2*.10518/.38 < .554
    assert 1.01/.499*(3+1/log(LOW)) < 6.25
    assert 4*.554*6.25*10*(1+.1/LOW)**2 < 140
    assert 140*log(HIGH) < K
    assert 1.001/.499 < 2.1
    assert sqrt(1.106)*((1.00001/(2*pi)+2/LOW)*1.00001
                        +1.00001**2/(8*pi)+2/LOW**2) < .22
    assert .22*2.1 < .47 and log(2)*1.106**2/2 < .43
    medium = (HIGH-LOW)*10*1.106e-15
    for coeff, power in ((.47, 1.25), (.43, 1.5)):
        medium += coeff*(LOW**(-power)+10*LOW**(1-power)/(power-1))
    medium *= 4/K
    assert medium < .0014
    total = float(lost)*log(HIGH/LOW)+medium+1e-6
    assert total < .0026
    print("small density, medium and short, total debit", float(lost), medium, total)


def benefit(d, logarithm):
    start = max(LOW, K*d)
    if start >= HIGH:
        return 0
    top = logarithm(HIGH)
    a = logarithm(start)
    return top-a-140*d*((1+a)/start-(1+top)/HIGH)


def exp_lower(power):
    return sum(power**j/factorial(j) for j in range(65))


def directed(d):
    # Rearranging G makes the log ratio's coefficient positive. The other
    # log is bounded above by 18.57 via the exponential Taylor polynomial.
    a = max(LOW, K*d)
    if a >= HIGH:
        return 0
    credit = lower_log(HIGH, a, LOG_TWO)*(a+140*d)*HIGH
    debit = 140*d*1957*(SCALE//100)*(HIGH-a)
    return max(0, (credit-debit)//(a*HIGH))


def lower_sum(base):
    # Infinite tails on the TF17 support, keeping only the event on which
    # additional prime bases in the auxiliary period contribute nothing.
    constant = Fraction(1)
    for p in base:
        if p != 2:
            constant *= Fraction(p-2, p-1)
    constant *= Fraction(3832-5, 3832)
    bins = Counter()
    assert exp_lower(Fraction(1857, 100)) > HIGH
    unbinned = 0
    for d in range(2, BOUND+1, 2):
        m = d
        unit = SCALE
        while m%2 == 0:
            m //= 2
        for p in ODD_TRIAL:
            if p*p > m:
                break
            if m%p == 0:
                assert p in base
                unit = unit*(p-1)//(p-2)
                while m%p == 0:
                    m //= p
        if m > 1:
            if m not in base:
                continue
            unit = unit*(m-1)//(m-2)
        weight = unit*constant.numerator//(d*constant.denominator)
        bins[(d+63)//64] += weight
        unbinned += weight*directed(d)

    with localcontext() as ctx:
        ctx.prec = 50
        total = 0
        for idx, units in bins.items():
            value = benefit(64*idx, lambda n: D(n).ln())
            # The two natural logs are correctly rounded to 50 significant digits.
            lower = max(0, int(value*SCALE)-1)
            total += units*lower
        floor = D(total)/SCALE**2
    print("rounded-down binned integral, rounded mass", floor, sum(bins.values())/SCALE)
    print("integer point bound at scale 10^48", unbinned)
    return floor, unbinned


def direct(base):
    # Independent divisor sieve for the exact point weights before binning.
    weight = [1.]*(BOUND+1)
    c = 1-5/3832
    for p in base:
        if p > 2:
            c *= 1-1/(p-1)
    for p in primes_to(BOUND)[1:]:
        ratio = (p-1)/(p-2) if p in base else 0
        for d in range(2*p, BOUND+1, 2*p):
            weight[d] *= ratio
    terms = [(d, c*weight[d]/d) for d in range(2, BOUND+1, 2)]
    point = fsum(w*benefit(d, log) for d, w in terms)
    binned = fsum(w*benefit(64*((d+63)//64), log) for d, w in terms)
    print("independent point and binned integrals", point, binned)
    return point, binned


def conclusion(base):
    check_constants(base)
    floor, unbinned = lower_sum(base)
    point, binned = direct(base)
    assert abs(binned-float(floor)) < 1e-11 and binned <= point
    assert floor > D("2")
    # Residual denominator error from the rational ideal bound.
    def remainder(x):
        u = log(x)
        h = 1/(8*pi)+2/u**2
        return (1+h*u+2*(1+1/u)*(1+h*(u+2)))/sqrt(x)

    error = remainder(LIMIT)+1e-8+1/(2*(LIMIT-1))
    assert error < .023
    loss = float(floor)-.0026
    ratio = 117_000_000/log(LIMIT)*exp(.023-loss)
    print("Mertens error, charged loss, multiplier, three-slot union", error, loss, ratio,
          3*9.115e-8*ratio)
    assert ratio < 2_275_020 and 3*9.115e-8*ratio < .5
    assert 224*SCALE**2 < 100*unbinned and unbinned/SCALE**2 <= point
    # A rational upper bound on the product and on the five-slot union.
    cap = 1_085_000
    assert cap*17*LOG_TWO*exp_lower(Fraction(22144, 10000)) > 117_000_000*SCALE
    union = 5*cap*Fraction(9115, 10**11)
    assert union < Fraction(1, 2)
    print("integer multiplier limit and five-slot union", cap, float(union))


ODD_TRIAL = primes_to(isqrt(BOUND))[1:]


if __name__ == "__main__":
    conclusion(census())
