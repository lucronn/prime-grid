"""Unconditional signed majorants for rank and bounded-degree grid selection."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb

from flint import arb, ctx

from prime_norm_window_sampler_forecast import N, SEGMENTS, START_BITS, WIDTH
from prime_norm_window_sampler_occupancy import interval

SIDE_BITS = 47_776_108+100_000
TWO = arb(2)
RANK_PLANS = (
    # slots in one adaptive score, kernel order, Selberg level
    (4096, 160, 53_000_000),
    (8192, 120, 38_030_000),
    (16384, 71, 29_670_000),
    (24576, 48, 28_740_000),
    (32768, 35, 30_040_000),
    (65536, 17, 30_790_000),
    (131072, 8, 32_280_000),
    (196608, 5, 33_760_000),
    (229376, 5, 25_580_000),
)
CUBE_PLANS = (
    # cutoff, bits per position, degree, log hit limit, Selberg level
    (40, 1, 565_000, 49_813_000, 10_000_000),
    (40, 3, 489_000, 49_740_000, 10_000_000),
    (40, 3, 347_000, 36_561_000, 30_000_000),
    (40, 3, 277_000, 29_970_000, 40_000_000),
    (64, 8, 210_000, 50_008_000, 10_000_000),
    (128, 16, 83_000, 50_195_000, 10_000_000),
    (2048, 64, 3_000, 50_360_000, 10_000_000),
)


def mean_charge(slots, z):
    return slots*(z-25+arb(33)/250)


def transfer(slots, z, limit, level, bits):
    """Check a pointwise volume error plus a cellwise tail under any read tree."""
    mean = mean_charge(slots, z)
    assert slots < 2**25 and mean < limit
    deficit = START_BITS-SIDE_BITS-3*limit-z-2*level
    tail = (limit*(limit/mean).log()-limit+mean)/(z*TWO.log())
    assert deficit > bits+4000 and tail > bits+500
    x = z*TWO.log()
    multiplier = arb.const_euler().exp()*(x+1/(2*x))/TWO.log()
    if z == 40:
        assert multiplier < arb("71.29")
    print("support, level, excess tail/spacing bits",
          slots, level, float(tail-bits), float(deficit-bits))
    return multiplier/level


def survival_cost():
    low, high = interval(40)
    a = arb(1001)/2000
    contraction = arb("3.014e-9")
    variance = (arb(1)/4+WIDTH*TWO**-351)*(1+contraction)/(N*(1-contraction))
    for endpoint in (low, high):
        upper = endpoint+((endpoint-a)**2+variance)/(2*a-1)
        assert upper < arb(".5004")
        print("survival endpoint and normalization cost", float(endpoint), float(upper))
    assert 2/a+1/a**2 < 8


def rank_plans():
    survival_cost()
    for slots, order, level in RANK_PLANS:
        n = (2*order+1)*(slots+1)+2*order
        limit = int(mean_charge(n, 40).ceil().unique_fmpz())+1_800_000
        bits = 2*order*arb(48).log()/TWO.log()
        cap = transfer(n, 40, limit, level, bits)
        response = (1-8*arb(order)*(order+1)/N)**2
        bound = cap*N*arb(".5004")/((order+1)**2*response)+TWO**-110
        assert bound < arb(".5")
        print("slots, order, two-rank ceiling", slots, order, float(bound))

    # For the two physical and permuted 32-column scores, tile by logical columns.
    n = (2048+31)*SEGMENTS
    limit = int(mean_charge(n, 40).ceil().unique_fmpz())+1_800_000
    cap = transfer(n, 40, limit, 46_500_000, 0)
    assert (WIDTH-31+2047)//2048 == 8
    assert 16*cap+TWO**-110 < arb(".000024530")
    print("eight logical panels", float(16*cap+TWO**-110))


def cube_plans():
    for z, outputs, degree, limit, level in CUBE_PLANS:
        bits = degree*(1+(arb(outputs*N)/degree).log())/(2*TWO.log())
        cap = transfer(degree, z, limit, level, bits)
        if degree == 277_000:
            assert 2**18*cap+TWO**-110 < arb(".467202")
            assert 280_547*cap+TWO**-110 < arb(".5")
        if degree == 347_000:
            assert 210_410*cap+TWO**-110 < arb(".5")
        print("z, outputs, degree, two-choice ceiling", z, outputs, degree,
              float(2*cap+TWO**-110))

    for order, degree, level, integer_range in ((5, 347_000, 30_000_000, 17_348),
                                                 (4, 277_000, 40_000_000, 17_311)):
        assert 2*order*(2*integer_range+2)+1 <= degree
        response = (1-8*arb(order)*(order+1)/N)**2
        upper = arb("71.29")*N*arb(".5004")/(level*(order+1)**2*response)
        assert upper+TWO**-110 < arb(".5")
        print("integer range times score degree, ceiling", integer_range, float(upper))

    for degree in (1, 2, 4, 10, 32):
        q, order = 5, 5
        size = 6300//degree
        gap = arb("7.56")/size
        assert (2*order+1)*(q*(size-1)*degree+1)+2*order <= 347_000
        error = q*(arb.pi()/(size*gap))**(2*q-1)/(2*q-1)
        response = 1-4*order*(order+1)*(arb(1001)/N+2*error)
        assert response > 0
        bound = arb("71.29")*N*arb(".5004")/(30_000_000*(order+1)**2*response**2)
        assert bound+TWO**-110 < arb(".469198")
        print("score degree, gap, rounding error, joint ceiling",
              degree, float(gap), float(error), float(bound))


def direct_path(values, primes, use_ranks):
    """Fresh-root ranks and simultaneous residue tests on the same adaptive tree."""
    roots = [[] for _ in primes]
    resolved = {}
    report = []
    for step in range(9):
        j = (step+sum(report)) % len(primes)
        root = (step*step+2*sum(report)) % primes[j]
        if root not in roots[j]:
            roots[j].append(root)
        if j in resolved:
            hit = root == resolved[j]
        elif use_ranks:
            hit = roots[j].index(root) == values[j]
        else:
            hit = root == values[j]
        if hit:
            resolved[j] = root
        report.append(int(hit))
    if use_ranks:
        assert all(values[j] < len(roots[j]) for j in resolved)
    return tuple(report)


def path_controls():
    primes = (3, 5, 7)
    laws = []
    for use_ranks in (False, True):
        laws.append(Counter(direct_path(v, primes, use_ranks)
                            for v in product(*(range(p) for p in primes))))
    assert laws[0] == laws[1]

    # Normalized complete-period square with one late coordinate and a constant term.
    # Its density is (p-1)/p and its value is one outside the excluded symbol.
    late = 11
    exact = Counter()
    bad = Counter()
    for x in range(105*late):
        key = direct_path([x % p for p in primes], primes, False)
        exact[key] += int(x % late != 0)
        bad[key] += int(x % 3 != 0)
    assert all(exact[key] == mass*(late-1) for key, mass in laws[0].items())
    wrong = sum(bad[key]*3 != mass*late*2 for key, mass in laws[0].items())
    assert wrong
    print("adaptive leaves, wrong support discrepancies", len(exact), wrong)


def rank_controls():
    """Integrate a short shifted-Legendre kernel across every possible live rank."""
    size = 13
    count = 0
    for k in range(1, 7):
        kernel = [sum((2*j+1)*(-1)**h*comb(j, h)*comb(j+h, h)
                      for j in range(h, k+1)) for h in range(k+1)]
        assert sum(abs(x) for x in kernel) <= (k+1)**2*6**k
        square = [0]*(2*k+1)
        for i, a in enumerate(kernel):
            for j, b in enumerate(kernel):
                square[i+j] += a*b
        integral = [F(v, (j+1)*(k+1)**4) for j, v in enumerate(square)]
        assert sum(integral) == F(1, (k+1)**2)
        for live in range(1, size+1):
            a = F(1001, 2000)
            scale = (2*a-F(live, size))/(a*a*size)
            assert 0 < live*scale <= 1
            values = [sum(v*(scale*r)**(j+1) for j, v in enumerate(integral))
                      for r in range(live+1)]
            weights = [(y-x)/scale for x, y in zip(values, values[1:])]
            assert all(0 <= x <= 1 for x in weights)
            assert sum(weights) <= 1/(scale*(k+1)**2)
            for r, value in enumerate(weights):
                assert value >= max(0, 1-k*(k+1)*(r+1)*scale)**2
                count += 1
    print("integrated rank checks", count)


def cube_controls():
    """Two phase queries and an exact Walsh transform on eight-bit inputs."""
    size = 8
    outputs = []
    for word in product((1, -1), repeat=size):
        layer = list(word)
        for query in range(2):
            if query:
                layer = [sign*v for sign, v in zip(word, layer)]
            layer = [sum((-1)**((i & j).bit_count())*v for j, v in enumerate(layer))
                     for i in range(size)]
        assert sum(x*x for x in layer) == size**3
        outputs.append(layer[0]**2)
    spectrum = outputs[:]
    step = 1
    while step < len(spectrum):
        for base in range(0, len(spectrum), 2*step):
            for j in range(base, base+step):
                a, b = spectrum[j], spectrum[j+step]
                spectrum[j], spectrum[j+step] = a+b, a-b
        step *= 2
    degree = max(mask.bit_count() for mask, value in enumerate(spectrum) if value)
    assert degree == 4
    assert sum(x*x for x in spectrum) == len(spectrum)*sum(x*x for x in outputs)

    # A symmetric positive trigonometric kernel is a polynomial in cos(theta).
    trials = 0
    for m, q in ((3, 2), (4, 3), (6, 5)):
        terms = [1]
        for _ in range(q):
            expanded = [0]*(len(terms)+m-1)
            for i, x in enumerate(terms):
                for j in range(m):
                    expanded[i+j] += x
            terms = expanded
        norm = sum(x*x for x in terms)
        assert q*m*norm >= m**(2*q)
        coeffs = [sum(x*y for x, y in zip(terms, terms[k:])) for k in range(len(terms))]
        for j in range(1, 21):
            phi, theta = arb.pi()*j/31, arb.pi()*j/23
            x = theta.cos()
            polys = [arb(1), x]
            for _ in range(2, len(coeffs)):
                polys.append(2*x*polys[-1]-polys[-2])
            represented = norm+2*sum(coeffs[k]*(k*phi).cos()*polys[k] for k in range(1, len(coeffs)))
            direct = sum(((m*t/2).sin()/(t/2).sin())**(2*q)
                         for t in (phi-theta, phi+theta))/2
            assert abs(direct-represented) < TWO**-115
            trials += 1
    print("Walsh inputs, degree, kernel checks", len(outputs), degree, trials)


def ties():
    """Validate exact integer-score comparison, including address-based ties."""
    tests = 0
    for bound in range(1, 10):
        # Forward differences interpolate the comparison on the entire integer range.
        for wins_tie in (0, 1):
            values = [int(x > 0) if x else wins_tie for x in range(-bound, bound+1)]
            coefficients = []
            while values:
                coefficients.append(values[0])
                values = [y-x for x, y in zip(values, values[1:])]
            for x, y in product(range(bound+1), repeat=2):
                result = sum(c*comb(x-y+bound, j) for j, c in enumerate(coefficients))
                assert result == int(x > y or (x == y and wins_tie))
                tests += 1
    print("integer polynomial comparisons", tests)


if __name__ == "__main__":
    with ctx.workprec(192):
        assert N == 768*16384 and START_BITS == 219_000_000
        assert 1/(2*TWO.log()**2-1/arb(25)**2) < arb("1.1")
        assert 768*TWO**-128 < TWO**-110
        rank_plans()
        cube_plans()
        path_controls()
        rank_controls()
        cube_controls()
        ties()
