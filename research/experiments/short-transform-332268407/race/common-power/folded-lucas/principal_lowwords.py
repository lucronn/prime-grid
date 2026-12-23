"""Check the explicit sieve constants and reduced prime/parity matrix witnesses."""

from fractions import Fraction
from math import gcd, isqrt, prod

from flint import arb, ctx, fmpz

from principal_onenorm import ELIGIBLE
from proth_eta import COUNT, EXPONENT
from proth_eta_inverse import small_primes


@ctx.workprec(160)
def bounds():
    log_w = EXPONENT*arb(2).log()
    primes = list(small_primes(500))[2:]
    assert log_w > 230_258_507
    assert COUNT*log_w**3 < prod(primes[:22])
    assert sum(1/arb(p) for p in primes[:22]) < arb("0.96")
    assert sum(arb(p).log()/p for p in primes[:22]) < arb("2.61")
    assert prod(arb(p)/(p-1) for p in primes[:22]) < arb("2.75")

    # Absolute mass and log-weighted mass of the Selberg convolution correction.
    assert (1+arb(5).log())/10 + arb(5).log()/25 < arb(".326")
    mass = 4*(arb("1.1")*arb(".96")+13*arb(".14")).exp()
    moment_ratio = 3+arb("3.3")*arb("2.61")+39*arb(".326")
    assert mass < 72 and moment_ratio < 25
    log_d = arb(".499")*log_w
    assert mass*(1+(2+moment_ratio)*log_d) < 2000*log_d
    assert 2000*18*arb("2.75")/log_d < arb(".001")
    lead = 18/(24*arb(".999")*arb(".499")**2)
    assert lead < arb("3.02")

    # Bounding the sum over square cofactors, then the mean across all other labels.
    tail = arb(1)/100+arb(7)/6*(arb(1)/343+arb(1)/196)
    squares = arb.pi()**2/9*tail.exp()
    assert squares < arb("1.12")
    moment = prod(1+((arb(p)/(p-1))**17-1)/p for p in primes)
    moment *= (17*(arb(17)/500).exp()/499).exp()
    mean_power = 1+COUNT*(moment-1)/(ELIGIBLE-1)
    assert mean_power < (arb(3)/2)**17
    print("pair coefficient, square sum, 17th moment mean root",
          lead.str(10), squares.str(10), (mean_power.log()/17).exp().str(10))

    # The relative cost of all Selberg remainders and the large-square tail,
    # normalized by W/L. Use logs for the powers of W.
    remainders = (ELIGIBLE-1)*log_w**4*(1+log_d)**2*(2*log_d-log_w).exp()
    large = (ELIGIBLE-1)*(log_w/(log_w**3-1)
                         +log_w*arb(3*COUNT).sqrt()*(-log_w/2).exp())
    assert remainders+large < arb("0.000001")
    for multiple, promised in ((1, ".017"), (8, ".002")):
        modulus = 24*multiple
        residue = (1+2*pow(2, EXPONENT, modulus)) % modulus
        assert residue % 24 == 17 and gcd(residue, modulus) == 1
        assert modulus <= 10_000 and EXPONENT > 34
        lower = (arb(1)/8-multiple*(6*COUNT-1)/(840*log_w))
        lower *= log_w/(log_w+arb(3*COUNT).log())
        loss = arb("3.02")*arb("1.12")*arb("1.5")*(ELIGIBLE-1)/log_w
        margin = lower-loss-multiple*(remainders+large)
        assert margin > arb(promised)
        print("modulus, scaled prime lower, other-column upper, margin",
              modulus, lower.str(10), loss.str(10), margin.str(10))
    print("rank, width-zero error floor for a=1 mod 24",
          ELIGIBLE, (24*arb(".017")*ELIGIBLE/log_w).str(10))


def selberg_control(bound, h, ell):
    """Exact finite weights and quadratic sum, independently of asymptotic bounds."""
    def factors(d):
        return [int(p) for p, e in fmpz(d).factor() if e == 1]

    support = {}
    for d in range(1, bound+1):
        primes = factors(d)
        if gcd(d, 6) != 1 or prod(primes) != d:
            continue
        rho = prod(1 if h*ell % p == 0 else 2 for p in primes)
        g = prod(Fraction(1, p-1) if h*ell % p == 0 else Fraction(2, p-2)
                 for p in primes)
        support[d] = (Fraction(rho, d), g, (-1)**len(primes))
    total = sum(g for alpha, g, mu in support.values())
    weights = {}
    for d, (density, g, mu) in support.items():
        available = sum(ge for e, (_, ge, _) in support.items()
                        if d*e <= bound and gcd(d, e) == 1)
        weights[d] = mu*g*available/(density*total)
        assert abs(weights[d]) <= 1
    assert weights[1] == 1
    quadratic = sum(ld*le*support[d][0]*support[e][0]/support[gcd(d, e)][0]
                    for d, ld in weights.items() for e, le in weights.items())
    assert quadratic*total == 1


def small_witnesses(m, size):
    """Search exact low words and check the selected rows via independent factoring."""
    width = 1 << m
    limit = 3*size*width
    prime = bytearray(limit)
    marked = bytearray(limit)
    for p in small_primes(limit-1):
        prime[p] = 1
        for ell in range(1, isqrt((limit-1)//p)+1):
            marked[p*ell*ell] = 1
    offsets = [(2+3*i)*width for i in range(size)]
    counts = [0]*size
    examples = [None]*size
    for low in range(1, width, 24):
        indices = [j for j, high in enumerate(offsets) if marked[low+high]]
        if len(indices) == 1 and prime[low+offsets[indices[0]]]:
            j = indices[0]
            counts[j] += 1
            examples[j] = low
    assert min(counts) > 0
    for i, low in enumerate(examples):
        for j, high in enumerate(offsets):
            value = fmpz(low+high)
            tau = prod(e+1 for p, e in value.factor())
            assert bool(value.is_prime()) == (i == j) == (tau % 4 == 2)
    print("m, columns, witnesses min/max, total", m, size,
          min(counts), max(counts), sum(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the proof checks")
    bounds()
    for h, ell in ((24, 1), (120, 7), (-168, 25), (264, 35)):
        selberg_control(80, h, ell)
    for m, size in ((13, 8), (15, 12), (17, 16)):
        small_witnesses(m, size)
