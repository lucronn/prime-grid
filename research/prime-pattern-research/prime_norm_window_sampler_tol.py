"""A fixed nearest-power staircase via averaging over primitive denominators."""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod

from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_admission import DEPTH, admission_tail
from prime_norm_window_sampler_cubic import supply
from prime_norm_window_sampler_dither import LEVEL, TERMS, twist, zero_mode
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import BLOCKS, V_MIN, V_MAX, WIDTH
from prime_norm_window_sampler_order import certificate
from prime_norm_window_sampler_spacing import calendar
from prime_norm_window_sampler_stages import ball
from prime_norm_window_sampler_votes import TAPE, FIRST_COST


def miniature():
    """Check dyadic endpoint ties and the frozen-cell identity."""
    threshold_checks = cell_checks = 0
    for stride in (2, 4, 6):
        for unit in (2, 4):
            top = 2**(unit*stride-stride//2)
            for k in range(unit):
                for delta in (-1, 0, 1):
                    d = 2**(k*stride+stride//2)+delta
                    via_bits = unit-((d-1).bit_length()+stride//2-1)//stride
                    via_cuts = sum(d <= 2**(stride*j+stride//2) for j in range(unit))
                    extension = sum(d << (j*stride) <= top for j in range(unit))
                    assert via_bits == via_cuts == extension
                    threshold_checks += 1
    # Positions are synthetic log coordinates measured in stride units.
    for center, position, displacement in product(range(4), range(30), range(-8, 8)):
        v, t = F(position, 8), F(displacement, 16)
        x = center+t
        raw = x-v
        tooth = (raw+F(1, 2))//1-raw
        observed = tooth*(v <= x)
        frozen = tooth*(v <= center)
        delta = max(x-v, 0)-max(center-v, 0)-t*(v <= center)
        assert observed == frozen-delta
        cell_checks += 1
    print('dyadic boundary cases, exact frozen-cell checks', threshold_checks, cell_checks)


def denominator_check():
    """Exact rational check of denominator removal on a finite formal alphabet."""
    letters = (5, 7, 11)
    squarefree = [(prod(p**k for p, k in zip(letters, e)), e)
                  for e in product(range(2), repeat=3)]
    indices = [(prod(p**k for p, k in zip(letters, e)), e)
               for e in product(range(7), repeat=3)]
    checks = 0
    for size in (24, 128, 1024, 4096):
        def response(n):
            return F(n % 13-6, 13) if n <= size else F(0)

        def coefficient(n, excluded):
            return sum((-1)**sum(e)*response(n*r)/r for r, e in squarefree
                       if all(a*b == 0 for a, b in zip(e, excluded)))

        energies = {}
        lower = F(0)
        for b, chosen in squarefree:
            value = coefficient(b, chosen)
            phi = prod(p-1 for p, bit in zip(letters, chosen) if bit)
            lower += phi*value**2/b**2
            convolution = F(0)
            for h, powers in indices:
                if b*h > size or any(i and not j for i, j in zip(powers, chosen)):
                    continue
                raw = coefficient(b*h, (0, 0, 0))
                convolution += raw/h
                assert b*h not in energies
                energies[b*h] = raw**2/(b*h)
            assert value == convolution
            checks += 1
        assert set(energies) == {n for n, _ in indices if n <= size}
        assert lower <= sum(energies.values())
    print('restricted convolution identities', checks)


def budget():
    two = arb(2)
    stride = 26
    unit = LEVEL//stride
    assert stride*unit == LEVEL and 4*unit == 2**24
    low, high = arb(V_MIN), arb(V_MAX)
    lam = stride*two.log()
    length = LEVEL*two.log()
    first, c = twist(stride, 1)
    last, _ = twist(stride, TERMS)
    spectral = sum((twist(stride, k)[0]/k)**2 for k in range(1, TERMS+1))
    spectral += (last**2+8*c*last+32*c**2)/TERMS
    spectral /= 2*arb.pi()**2
    assert first > 4*c
    # Smooth the centered tooth over one forward interval of width 1/N.
    scale = 2**26
    logn = arb(scale).log()
    smoothed = (first*(1+logn)+4*c*(logn**2/2+1))/arb.pi()
    smoothed += (first+4*c*(logn+1))/arb.pi()**2
    incidence = high*(length+251)
    point = smoothed+incidence/(2*scale)+(unit+1)*lam/scale
    point += (lam/scale).exp()/(1-(-lam).exp())
    print('spectral, smoothed, point', *map(float, (spectral, smoothed, point)))
    # Order 20 inclusion-exclusion above 2^480.
    max_mass = high+(-low.log())**21/factorial(21)
    short = c*480*two.log()
    total_variation = 2*point*(2*unit+2)*incidence
    discrepancy = (2*point**2+total_variation)*two**(400-480)
    exceptional = 159
    assert (exceptional-F(1, 2))*stride >= 4096
    # Integrate fractional parts up to the first 64 completed intervals.
    integral_bound = arb(65).log()+1+arb(1)/65-sum(arb(1)/j for j in range(1, 66))
    rough_remainder = max_mass*integral_bound+65*two**(400-4096)
    assert rough_remainder+arb(14).exp()*two**(-arb(4096)/40) < arb('.018')
    ordinary = (spectral.sqrt()+arb('.018')/arb(3).sqrt())**2
    early = (spectral.sqrt()+1/arb(3).sqrt())**2
    integral = length*(ordinary+arb(exceptional)/unit*early)
    normalized = (max_mass*integral+discrepancy+short*point**2)/(low*length)
    g = (1+251/length)*(two**-20).exp()
    bias = (1+1/length)*(1-1/g).sqrt()+1/length
    bias += (1+arb.const_euler())*high*zero_mode(g)
    rms = high*lam*normalized.sqrt()
    moment = (1+two**-122)*(1+(bias+rms)**2)/(low*length)
    print('mass, short, discrepancy, ordinary, normalized, bias, rms, moment',
          *map(float, (max_mass, short, discrepancy, ordinary, normalized, bias, rms, moment)))
    rho = prime_density(high)
    _, div, coeffs = certificate(4)
    basis = [(i, d-i) for d in range(5) for i in range(d+1)]
    assert supply() < ball(TAPE)
    budget_seconds = calendar(BLOCKS, 3)-FIRST_COST
    for denominator, cap in [(512, 48), (256, 48), (512, 40), (512, 36)]:
        err = arb(1)/denominator
        path = (WIDTH-1)/(arb('.5')-err)**2+(2*WIDTH-DEPTH)/(1-err)**2
        win = WIDTH*rho*(1-moment*path)
        false = WIDTH*(moment-rho)/(1-2*err)**2
        possible = WIDTH*moment/(arb('.5')-err)**2
        assert 0 < win < win+false < possible < 1
        gross = sum(c*comb(BLOCKS, i)*comb(BLOCKS-i, j)*win**i*false**j
                    for c, (i, j) in zip(coeffs, basis, strict=True))/div
        overflow = admission_tail(possible, cap, 11, 18)
        net = gross-overflow-ball(LOSS+DEBIT+TAPE)
        calls = BLOCKS+cap*(DEPTH+1)
        assert net > arb('.5')
        print('denominator, cap, signed sums, whole seconds per sum, gross, overflow, net',
              denominator, cap, calls, budget_seconds//calls, *map(float, (gross, overflow, net)))


if __name__ == '__main__':
    miniature()
    denominator_check()
    with ctx.workprec(192):
        budget()
