"""Deterministic integer pair counts and a fixed polynomial for row admission."""

from fractions import Fraction as F
from math import comb, gcd, lcm
from random import Random

from flint import arb, ctx, fmpz

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_admission import DEPTH, admission_tail, signs
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS, WHEEL_BITS
from prime_norm_window_sampler_cubic import supply
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import BLOCKS, V_MAX, V_MIN, WIDTH
from prime_norm_window_sampler_order import certificate
from prime_norm_window_sampler_spacing import calendar
from prime_norm_window_sampler_stages import ball
from prime_norm_window_sampler_votes import FIRST_COST, TAPE

SHORT = 96_817_627
PREFIX = 3_797_524_430
MANTISSA = 26
PRECISION = 30
DEGREE = 13


def nearest(value):
    return int((value+arb('.5')).floor().unique_fmpz())


def coefficients(logz):
    base = nearest((logz+arb.const_euler()-arb('1.5').log())*2**PRECISION)
    slope = nearest(arb(2).log()*2**56)
    series = [nearest(arb((-1)**(k+1))*2**PRECISION/(k*3**k))
              for k in range(1, DEGREE+1)]
    return base, slope, series


def logarithm(exponent, mantissa, table):
    """Approximate log(z/d)+gamma in units of 2^-30 by integer arithmetic."""
    base, slope, series = table
    v = mantissa-2**(MANTISSA-1)
    value = 0
    for coefficient in reversed(series):
        value = ((value+coefficient)*v+2**(MANTISSA-2)) >> (MANTISSA-1)
    shift = (exponent*slope+2**(55-PRECISION)) >> (56-PRECISION)
    return base-shift-value


def magnitude(exponent, mantissa, table, bits):
    if exponent == 0:
        return 1 << bits
    numerator = PREFIX*logarithm(exponent, mantissa, table)
    shift = PRECISION+58-bits
    return (numerator+2**(shift-1)) >> shift


def check_table(logz):
    table = coefficients(logz)
    # Taylor remainder, mantissa, constant and slope, Horner operations.
    error = F(3, 2*(DEGREE+1)*3**(DEGREE+1))+F(1, 2**MANTISSA)
    error += F(LEVEL_BITS, 2**57)+F(2*DEGREE+2, 2**(PRECISION+1))
    assert error < F(1, 2**24)
    rng = Random(1193)
    checks = 0
    for exponent in (WHEEL_BITS, 25, 4096, 1_000_000, LEVEL_BITS-2, LEVEL_BITS-1):
        limit = 2**MANTISSA
        if exponent == LEVEL_BITS-1:
            limit = (PREFIX-2**31) >> (31-MANTISSA)
        samples = [0, limit//2, limit-1]+[rng.randrange(limit) for _ in range(125)]
        for h in samples:
            estimate = arb(logarithm(exponent, h, table))/2**PRECISION
            for end in (h, h+1):
                t = 1+arb(end)/2**MANTISSA
                target = logz-exponent*arb(2).log()-t.log()+arb.const_euler()
                assert abs(estimate-target) < ball(error)
                for bits in (44, 46):
                    weight = magnitude(exponent, h, table, bits)
                    assert 0 <= weight <= 2**bits
                    assert abs(arb(weight)/2**bits-PREFIX*target/2**58) < (
                        arb(2)**(-bits-1)+PREFIX*ball(error)/2**58)
                checks += 1
    print('fixed polynomial, log error cap, endpoints', table, float(error), checks)


def moment(level, prefix, bits, polynomial):
    logz = (level-32)*arb(2).log()+arb(prefix).log()
    ratio = arb(prefix)/2**58
    scale = ratio*(logz+1)
    assert ratio*(logz-1) > 1 and scale < arb('1.00000004')
    # Projection onto unit prime response, then perturb only the residual.
    harmonic = 1/(arb(V_MIN)*(logz-1))
    projection = 1/(arb(V_MAX)*(logz+251)*(arb(2)**-WHEEL_BITS).exp())
    residual = scale*(harmonic-projection).sqrt()+(scale-1)
    mass = arb('.041')*(logz+251)
    if polynomial:
        residual += ratio*(2+mass*arb(2)**-24)*mass.sqrt()
    if bits < level+26:
        residual += (mass**3).sqrt()*arb(2)**(-bits-1)
    return (1+arb(2)**-122)*(harmonic+residual**2)


def price(label, level, prefix, bits, polynomial, denominator, cap, a, b):
    u = moment(level, prefix, bits, polynomial)
    error = arb(1)/denominator
    rho = prime_density(arb(V_MAX))
    contrasts = 2*(WIDTH+1)-2-DEPTH
    path_loss = u*((WIDTH-1)/(arb('.5')-error)**2+contrasts/(1-error)**2)
    p = WIDTH*rho*(1-path_loss)
    f = WIDTH*(u-rho)/(1-2*error)**2
    q = WIDTH*u/(arb('.5')-error)**2
    assert 0 < p < p+f < q < 1
    _, divisor, coeff = certificate(4)
    basis = [(i, d-i) for d in range(5) for i in range(d+1)]
    gross = sum(c*comb(BLOCKS, i)*comb(BLOCKS-i, j)*p**i*f**j
                for c, (i, j) in zip(coeff, basis, strict=True))/divisor
    tail = admission_tail(q, cap, a, b)
    net = gross-tail-ball(LOSS+DEBIT+TAPE)
    calls = BLOCKS+cap*(2+DEPTH)
    seconds = (calendar(BLOCKS, 3)-FIRST_COST)//calls
    print(label, 'word bits, error denominator, calls, seconds per bit, moment, gross, tail, net',
          bits+2, denominator, calls, seconds, *map(float, (u, gross, tail, net)))
    return net


def physical():
    assert supply() < ball(TAPE) and WIDTH < 2**WHEEL_BITS
    assert 2**23*WHEEL_BITS > LEVEL_BITS
    # In the upper half of the support the squarefree unit indices alone
    # force this norm when the second unrestricted factor is omitted.
    unit_mass = arb(V_MIN)/2-arb(2)**(2**19+3-SHORT)
    assert unit_mass-arb(2)**(1-WHEEL_BITS) > arb('.0202')
    assert arb('0.57')*PREFIX*2**44/2**58 > 1
    assert WIDTH*2**24*arb(2)**(2*LEVEL_BITS-START_BITS)*(
        1+2*LEVEL_BITS*arb(2).log()) < arb(2)**-122
    print('input bytes', (8*START_BITS+2304+BLOCKS*2*DEPTH+7)//8)
    check_table((LEVEL_BITS-32)*arb(2).log()+arb(PREFIX).log())
    plans = [
        price('dyadic', SHORT, 2**32, SHORT+26, False, 128, 40, 11, 18),
        price('full', LEVEL_BITS, PREFIX, LEVEL_BITS+26, False, 32, 32, 10, 17),
        price('rounded', LEVEL_BITS, PREFIX, 45, False, 32, 32, 10, 17),
        price('polynomial', LEVEL_BITS, PREFIX, 46, True, 32, 32, 10, 17),
        price('polynomial', LEVEL_BITS, PREFIX, 44, True, 128, 40, 11, 18),
    ]
    control = price('control', LEVEL_BITS, PREFIX, 45, True, 32, 32, 10, 17)
    assert min(plans) > arb('.5') > control


def convolution(x, y, modulus=None):
    size = len(x)-1
    result = [0]*(size+1)
    for i in range(1, size+1):
        if x[i]:
            for j in range(1, size//i+1):
                result[i*j] += x[i]*y[j]
    if modulus is not None:
        result = [value % modulus for value in result]
    return result


def inverse(size, step):
    unit = [0, 1]+[0]*(size-1)
    power = [0, 0]+[-int(gcd(d, step) == 1) for d in range(2, size+1)]
    result = unit
    while any(power):
        result = convolution(result, [u+v for u, v in zip(unit, power)])
        power = convolution(power, power)
    return result


def miniature():
    frequencies = norms = folded = prime_checks = 0
    for z in (17, 32, 63, 128):
        mu, phi = small_weights(z)
        counts = [sum(n//r for r in range(1, n+1)) for n in range(z+1)]
        ones = [0]+[1]*z
        pairs = convolution(ones, ones)
        assert counts == [sum(pairs[:n+1]) for n in range(z+1)]
        for step in (6, 30, 42, 210):
            mobius = inverse(z, step)
            active = [d for d in range(1, z+1) if gcd(d, step) == 1]
            assert all(mobius[d] == mu[d] for d in active)
            weights = [0]+[mobius[d]*d*counts[z//d] for d in range(1, z+1)]
            norm = response = 0
            for b in active:
                value = sum(F(weights[d], d) for d in range(b, z+1, b))
                smooth = [h for h in range(1, z//b+1)
                          if pow(step*b, h.bit_length(), h) == 0]
                assert value == mu[b]*sum(z//(b*h) for h in smooth)
                # Omit the constant index in both sums, as in the actual fold.
                difference = arb(0)
                for d in range(b, z+1, b):
                    if d > 1:
                        x = arb(z)/d
                        gap = x.log()+arb.const_euler()-counts[z//d]/x
                        difference += mobius[d]*gap/(d//b)
                assert abs(difference) < 2
                norm += phi[b]*value**2
                response += mu[b]*value
                frequencies += 1
            assert response == counts[z]
            direct = sum(F(weights[d]*weights[e], lcm(d, e)) for d in active for e in active)
            assert direct == norm
            density = F(sum(gcd(step, i) == 1 for i in range(step)), step)
            assert density*norm <= z*counts[z]
            norms += 1
            # The clipped polynomial receives the decorated nonconstant inverse.
            scale = 1 << counts[z].bit_length()
            labels = [1+step*(z+3*i) for i in range(8)]
            direct_scores = [scale+sum(weights[d] for d in active[1:] if n % d == 0)
                             for n in labels]
            for score, n in zip(direct_scores, labels):
                if fmpz(n).is_prime():
                    assert score == scale
                    prime_checks += 1
            for shift in range(8):
                mask = signs(8, 3, shift)
                tagged = [0, 0]+[d*mobius[d]*sum(s for s, n in zip(mask, labels) if n % d == 0)
                                 for d in range(2, z+1)]
                total = scale*sum(mask)+sum(convolution(tagged, pairs))
                reference = sum(s*v for s, v in zip(mask, direct_scores))
                first = convolution(tagged, ones, 4*scale)
                second = convolution(first, ones, 4*scale)
                reduced = (scale*sum(mask)+sum(second)) % (4*scale)
                assert total == reference and reduced == reference % (4*scale)
                folded += 1
    assert prime_checks
    print('frequency identities, Gram norms, signed sums, primes',
          frequencies, norms, folded, prime_checks)


if __name__ == '__main__':
    with ctx.workprec(180):
        miniature()
        physical()
