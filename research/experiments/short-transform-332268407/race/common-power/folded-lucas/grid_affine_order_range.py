"""Uniform survivor limits for shifts of x^d+1 throughout a range of orders."""
from math import factorial

from flint import arb, ctx, fmpz, fmpz_poly


N = 332_192_810
TWO = arb(2)
BINS = 512
SCALE = 1 << 50
TERMS = 16


def reciprocal_upper(bits, order_bits):
    """Bound the sum of d/p through 2^bits for p = 1 modulo 2d."""
    gap = arb(bits-order_bits)
    assert gap > 1
    return arb(1)/2 + 2*gap.log() + 2/(gap*TWO.log())


def convolution(cumulative):
    """Exponential of masses moved rightward to the endpoints of the bins."""
    counts = [0] + [b-a for a, b in zip(cumulative, cumulative[1:])]
    assert min(counts) == 0
    mass = fmpz_poly(counts)
    power = fmpz_poly([1])
    total = arb(1)
    for k in range(1, TERMS+1):
        power = (power*mass).truncate(len(counts))
        total += arb(sum(power.coeffs()))/(factorial(k)*SCALE**k)
    return total


def large_mass(degree, screen, available):
    """Lower envelope for the cumulative split prime reciprocal measure."""
    error = arb(degree)/(840 if 2*degree <= 10_000 else 160)
    start = max(max(33, screen)*TWO.log(), error)
    end = available*TWO.log()
    assert start < end and 2*degree <= 100_000 and 2**33 > 8_000_000_000
    cumulative = [0]
    for i in range(1, BINS+1):
        t = i*end/BINS
        if t <= start:
            cumulative.append(0)
            continue
        discrepancy = 1/start - 1/t + 3/(2*start**2) + 1/(2*t**2)
        lower = (t/start).log()-error*discrepancy
        count = (SCALE*lower).floor().unique_fmpz()
        assert count is not None
        cumulative.append(max(0, int(count)))
    return convolution(cumulative)


def survivor_bound(exponent, screen, reserve):
    """Upper bound for each uniform guess, allowing previous unsuccessful guesses."""
    degree = 1 << exponent
    order_bits = exponent+1
    width = N//(2*degree)-exponent-10
    assert TWO.log()*TWO**(width+8)/6 - 1 > TWO**width
    level = width//2 - 140
    assert 1 <= exponent <= 15 and 0 < screen*reserve < level < N
    # Selberg rounding and the lower Bonferroni truncation at order 65.
    rounding = TWO**(2*level-width)*(2*reciprocal_upper(level, order_bits)).exp()
    mass = reciprocal_upper(screen, order_bits)
    lower_product = (-2*mass).exp()
    error = mass**66/factorial(66) + 66*TWO**(66*(screen+exponent)-width)
    assert error < lower_product*TWO**-32
    assert rounding < TWO**-165 and lower_product > TWO**-36
    assert TWO**width*(lower_product-error) > TWO**200
    # Chernoff bound for the logarithm of a product of screen primes.
    gap = arb(screen-order_bits)
    mean = (arb(order_bits+1)/2 + 2*screen/(gap*TWO.log())
            + 2*gap + 2*order_bits*gap.log())/screen
    assert mean < reserve
    retained = 1-(reserve-mean-reserve*(reserve/mean).log()).exp()
    large = large_mass(degree, screen, level-reserve*screen)
    upper = (1/(retained*large)+rounding/lower_product)/(1-error/lower_product)
    return upper*(1+TWO**-100)


def finite_check():
    """Exhaust a small product and check the repeated-prime comparison independently."""
    degree = 4
    primes = [p for p in range(17, 258, 8) if fmpz(p).is_prime()]
    scale = 1 << 20
    histogram = [0]*(scale.bit_length())
    exact = arb(0)
    for p in primes:
        assert sum(pow(x, degree, p) == p-1 for x in range(p)) == degree
        histogram[p.bit_length()] += (SCALE*degree)//p
    cumulative = [sum(histogram[:i+1]) for i in range(len(histogram))]
    for mask in range(1 << len(primes)):
        divisor = 1
        weight = arb(1)
        for i, p in enumerate(primes):
            if mask >> i & 1:
                divisor *= p
                weight *= arb(degree)/(p-degree)
        if divisor <= scale:
            exact += weight
    assert 1 < convolution(cumulative) < exact
    print("Exhaustive control, split primes and squarefree subsets", len(primes), 1 << len(primes))


def bounds():
    assert N*TWO.log() > 100_000_000*arb(10).log()
    assert (N+2)*TWO.log() < 100_000_001*arb(10).log()
    for screen, reserve, largest in ((28, 14, 15), (76, 11, 14), (144, 9, 13)):
        print("Trial bits, degree, reciprocal lower, 14 and 731 guesses upper, necessary")
        for exponent in range(1, largest+1):
            upper = survivor_bound(exponent, screen, reserve)
            miss = 1-upper
            minimum = int((-(TWO.log())/miss.log()).ceil().unique_fmpz())
            assert minimum < 2**32 and 1-miss**(minimum-1) < arb("0.5")
            if exponent <= 13:
                assert 1-miss**14 < arb("0.4950566")
            if exponent <= 12:
                assert 1-miss**14 < arb("0.18389")
            if screen == 28 and exponent <= 10:
                assert minimum >= 892 and 1-miss**731 < arb("0.43366")
            if screen == 76 and exponent <= 9:
                assert minimum >= 809 and 1-miss**731 < arb("0.46546")
            if screen == 144 and exponent <= 8:
                assert minimum >= 858 and 1-miss**731 < arb("0.44605")
            if exponent >= 7 or exponent == 1:
                print(screen, 1 << exponent, (1/upper).str(11), (1-miss**14).str(11),
                      (1-miss**731).str(11), minimum)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the interval replay")
    ctx.prec = 192
    ctx.threads = 1
    finite_check()
    bounds()
