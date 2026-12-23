"""Factor extraction from a grid of shifted chunks by exact repeated norm folding."""

from math import gcd
from random import Random
from statistics import median
from time import process_time

from flint import fmpz, fmpz_poly


def fold(m, k, row):
    """Multiply by the alternating-sign conjugate, clearing denominators by 2k."""
    size = len(row)
    remainder = m % size
    positions = [2*j+remainder*j//size for j in range(size)]
    packed = [0]*(positions[-1]+1)
    for j, value in zip(positions, row):
        packed[j] = value
    positive = fmpz_poly(packed)
    for j in positions[1::2]:
        packed[j] = -packed[j]
    product = (positive*fmpz_poly(packed)).coeffs()
    stride = 2*size+remainder
    # Leave a zero at index -1 for the missing carry into position zero.
    product.extend([0]*(2*stride+1-len(product)))
    # The two slots are floor carries of 0 and 1 respectively.
    return [k*(2*product[j]+product[j-1])-(2*product[j+stride]+product[j+stride-1])
            for j in positions[::2]]


def norm_cover(m, k, row):
    size = len(row)
    assert m >= 1 and k >= 1 and size and size & (size-1) == 0
    while len(row) > 1:
        row = fold(m, k, row)
    return abs(fmpz(row[0]))


def evaluate(m, row, modulus):
    """Only two possible gaps between consecutive powers of two."""
    size = len(row)
    step, rem = divmod(m, size)
    power = pow(fmpz(2), step, modulus)
    value = fmpz(0)
    for j in reversed(range(size)):
        carry = ((j+1)*rem//size)-(j*rem//size)
        value = ((value*power << carry)+row[j]) % modulus
    return value


def compressed(m, k, row):
    cover = norm_cover(m, k, row)
    if not cover:
        return direct(m, k, row), 0, 0
    candidate = cover.gcd(1+k*pow(fmpz(2), m, cover))
    if candidate == 1:
        return candidate, cover.bit_length(), candidate
    answer = candidate.gcd(evaluate(m, row, candidate))
    return answer, cover.bit_length(), candidate


def direct(m, k, row):
    """Combine balanced halves, avoiding a long chain of giant additions."""
    width = len(row)
    words = list(map(fmpz, row))
    step = 1
    while step < width:
        result = []
        for j in range(0, width, step*2):
            shift = (j+step)*m//width-j*m//width
            result.append(words[j//step]+(words[j//step+1] << shift))
        words = result
        step *= 2
    return (1+(fmpz(k) << m)).gcd(words[0])


def controls():
    # The exceptional proper power has a vanishing norm and a proper common divisor.
    assert compressed(4, 4, [1, 2, 2, 0]) == (13, 0, 0)
    rng = Random(314159)
    cases = nonunit = repeated = excess = fallback = independent = 0
    for size in (2, 4, 8, 16, 32, 64):
        for k in range(2, 302, 3):
            for m in (size+3, 3*size+1, 9*size-1, 13*size+rng.randrange(size)):
                row = [rng.randint(-5, 5) for _ in range(size)]
                row[0] = rng.choice((-1, 1))
                expected = gcd(1+(k << m), sum(a << (j*m//size) for j, a in enumerate(row)))
                answer, bits, candidate = compressed(m, k, row)
                assert answer == direct(m, k, row) == expected
                cases += 1
                nonunit += expected > 1
                repeated += any(expected % (p*p) == 0 for p in (3, 5, 7, 11, 13, 17))
                excess += candidate > expected
                fallback += not bits
                if k <= 32:
                    v = m % size
                    leading = k << v
                    F = fmpz_poly([1]+[0]*(size-1)+[leading])
                    G = fmpz_poly([a << (j*v//size) for j, a in enumerate(row)])
                    check = abs(F.resultant(G))*(2*k)**(size-1)
                    assert norm_cover(m, k, row)*leading**G.degree() == check
                    independent += 1
    assert nonunit and repeated and excess
    print("Grid cases, nonunit, repeated, excess, fallback, resultant checks",
          cases, nonunit, repeated, excess, fallback, independent)


def compare():
    for m, size in ((100003, 128), (1000003, 512), (4000009, 1024)):
        rng = Random(1199)
        row = [rng.choice((-1, 1)) for _ in range(size)]
        shorter, longer = [], []
        for _ in range(3):
            start = process_time()
            answer, bits, _ = compressed(m, 29, row)
            middle = process_time()
            actual = direct(m, 29, row)
            end = process_time()
            assert actual == answer and bits
            shorter.append(middle-start)
            longer.append(end-middle)
        print("Grid m, size, bits, compressed and direct ms", m, size, bits,
              round(1000*median(shorter), 4), round(1000*median(longer), 4))


def point_checks():
    from principal_onenorm import EXPONENT, HITS, compact_point, norm_divisors, verify_compact

    # Recover both signed denominators on repeated as well as squarefree inputs.
    count = repeated = 0
    for scale in range(4, 150):
        for exponent in range(1, 7):
            B = 1 << exponent
            n = 1+scale*B*B
            for d in norm_divisors(scale, B):
                (a, t, _), u, v = compact_point(scale, exponent, d)
                if gcd(a, n) != 1:
                    continue
                x = (u[0]+B*u[1])//d
                y = (v[0]+B*v[1])//d
                X = a*x+t*y
                assert X*X+scale*y*y == a*n
                assert gcd(n, X-scale*B*y) == d
                assert gcd(n, X+scale*B*y) == n//d
                count += 1
                repeated += gcd(d, n//d) != 1
    assert repeated
    print("Point denominators, including noncoprime pairs", count, repeated)

    # At prize size multiply through by a common polynomial containing n.
    # Even when its evaluation is a multiple of n the top coefficients give d.
    assert 2*83_048_185+(9*(6*(1 << 26)-2)).bit_length() < (EXPONENT-1)//2
    for label, d in HITS:
        scale = 4+6*label
        exponent = (EXPONENT-1)//2
        point = compact_point(scale, exponent, d)
        verify_compact(scale, exponent, d, point)
        multiplier = fmpz_poly([1, 0, scale])*fmpz_poly([2, -1, 7, -5])**19
        q = (d*multiplier).leading_coefficient()
        for coord in point[1:]:
            f = (fmpz_poly(list(coord))*multiplier).leading_coefficient()
            assert abs(q)//gcd(q, f) == d
    print("Known factors from leading coefficients", len(HITS))


def prize():
    from principal_onenorm import EXPONENT, HITS, ELIGIBLE, STOP, norm_mask
    from principal_trinomial import compressed as trinomial
    from proth_eta import COUNT
    from proth_eta_artin import selected

    m = EXPONENT
    mask = norm_mask()
    assert int.from_bytes(mask, "little").bit_count() == ELIGIBLE
    sample = [t for t in range(4096) if selected(mask, t)][:4]
    sample += [t for t in range(COUNT-4096, COUNT) if selected(mask, t)][-4:]
    assert len(sample) == 8
    print("Eligible sample", sample, "count, complete cutoff", ELIGIBLE, STOP)

    # First a fixed 4096-term integer shared by all eight live inputs.
    rng = Random(1199)
    row = [rng.choice((-1, 1)) for _ in range(4096)]
    start = process_time()
    results = [compressed(m, 2+3*t, row) for t in sample]
    print("Fixed grid CPU ms", round(1000*(process_time()-start), 3),
          "gcds", [g for g, _, _ in results],
          "cover bits", [bits for _, bits, _ in results])
    assert all(bits and g == 1 for g, bits, _ in results)

    # Repeat the same arbitrary trinomials by two independent algorithms.
    size = 256
    i, j = 59, 203
    e, f = i*m//size, j*m//size
    counts = []
    for t, factor in [(t, None) for t in sample]+HITS:
        k = 2+3*t
        A = 1
        if factor is not None:
            assert (1+k*pow(2, m, factor)) % factor == 0
            A = (pow(2, e, factor)-pow(2, f, factor)) % factor or factor
        short = [0]*size
        short[0], short[i], short[j] = A, -1, 1
        grid, grid_bits, _ = compressed(m, k, short)
        tri, tri_bits, _ = trinomial(m, k, e, f, (A, -1, 1))
        assert grid_bits and tri_bits and grid == tri == (factor or 1)
        counts.append((grid_bits, tri_bits))
    print("Cross-checked live and planted", len(sample), len(HITS),
          "max cover bits", max(a for a, _ in counts), max(b for _, b in counts))


def limits():
    from flint import arb, ctx
    from principal_onenorm import EXPONENT, STOP

    with ctx.workprec(128):
        rate = arb.const_euler().exp() * arb(STOP).log() / (EXPONENT*arb(2).log())
        tests = (-arb(2).log()/(1-rate).log()).ceil()
        years = tests*2256001/(365*86400)
        print("Heuristic chance, tests, GPU-years", rate.str(9), tests, years.str(10))
        for description in (3*65+2*29, 4096, 4096*65):
            # Count every prime in every possible nonzero probe, including extras.
            # All probes here have fewer than 2^29 bits.
            depth = description+29+10
            gain = (arb(depth)/34 * (4/(34*arb(2).log())+arb(2)/(2**34-1)
                                     +arb(1)/1023).exp())
            print("Description, cutoff bits, conditional gain bound", description,
                  depth, gain.str(9))
        print("4096 signed 64-bit chunks, universal log2 bound", 29*4095+4096*(64+12))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    controls()
    compare()
    point_checks()
    prize()
    limits()
