"""Certified GFN carry positions and first harmonics from streamed radix digits."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import ceil, factorial, gcd, prod
from time import process_time

from flint import acb, arb, ctx, fmpz
from gmpy2 import mpz, powmod
import numpy as np

from gfn_rational_axis import tame
from gfn_uncarried_windows import digits, folded, value


N = 1 << 23
BASES = (16*55_826_137_939, 2*425_666_959_249)
BITS = 448
LIMB = 12
BLOCK = 1024
SEED = 202612210527


@cache
def root(n):
    return acb(arb(1)/n).exp_pi_i()


def projection(data, z):
    result = acb(0)
    for coefficient in reversed(data):
        result = result*z+int(coefficient)
    return result


def possible(word, base, k):
    """Return the whole grid on abstention. Bound every omitted mode separately."""
    n = len(word)
    z = root(n)
    first = projection(word, z)
    others = [abs(projection(word, z**j)) for j in range(3, n, 2)]
    return locations(first, others, n, base, k)


def locations(first, others, n, base, k):
    z = root(n)
    p = abs(first)
    if not p > 1:
        return set(range(n))
    degree = 1 << k
    limit = (base**n+arb(1)/(base-1))*n*abs(base-z)/(2*p**degree)
    for other in others:
        ratio = other/p
        if not ratio < 1:
            return set(range(n))
        limit += ratio**degree
    if not limit < 1:
        return set(range(n))
    phase = degree*first.arg()-(base-z).arg()
    return {i for i in range(n) if not abs((phase-i*arb.pi()/n).cos()) > limit}


def exact(word, base, k, target):
    """Literal product and numerator of each carry, including incorrect endpoints."""
    n = len(word)
    size = base**n+1
    powered = word
    for _ in range(k):
        powered = folded(powered, powered)
    powered[target % n] -= 1 if target < n else -1
    previous = -value(powered, base)
    top = -previous
    small = set()
    for i, coefficient in enumerate(powered):
        previous, rem = divmod(size*coefficient+previous, base)
        assert rem == 0
        if abs(previous) <= (size-1)*size:
            small.add(i)
    assert previous == top
    return small


def powers(base, n, depths):
    size = mpz(base)**n+1
    oriented = -tame(3, base % 3, n.bit_length())[0] % (2*n)
    for k in depths:
        divisor = 2*n << k
        if (size-1) % divisor:
            continue
        x = powmod(3, (size-1)//divisor, size)
        yield k, int(x), oriented


def small_panel():
    counts = Counter()
    for n in (2, 4, 8):
        for base in range(2, 41, 2):
            if base % 3 == 0:
                continue
            size = base**n+1
            for k, x, target in powers(base, n, range(1, 7)):
                counts["powers"] += 1
                hit = pow(x, 1 << k, size) == pow(base, target, size)
                if fmpz(size).is_prime():
                    counts["prime rows"] += 1
                    assert hit
                counts["target hits"] += hit
                for r in range(2*n):
                    word = digits(x, base, n)
                    shifted = (target+(r << k)) % (2*n)
                    found = possible(word, base, k)
                    true = exact(word, base, k, shifted)
                    assert true <= found
                    counts["rotations"] += 1
                    counts["positions"] += n
                    counts["abstain"] += len(found) == n
                    counts["possible"] += len(found)
                    counts["small"] += len(true)
                    counts["empty"] += not found
                    x = base*x % size
    for n in (2, 4, 8):
        for j in range(n):
            word = [int(i == j) for i in range(n)]
            k = n.bit_length()
            assert exact(word, 10, k, 0) == possible(word, 10, k) == set(range(n))
            counts["all-zero controls"] += 1
    print("Exact small controls", dict(counts))


def reduced_panel(cases):
    counts = Counter()
    for base, n in cases:
        size = mpz(base)**n+1
        roots = [root(n)**j for j in range(1, n, 2)]
        means = [(base-z)/(1-z) for z in roots]
        for k, x, target in powers(base, n, (23, 24, 26, 27, 31, 64, 100, 200)):
            ok = powmod(x, 1 << k, size) == powmod(base, target, size)
            counts["target hits"] += int(ok)
            counts["powers"] += 1
            doubled = [2*d-base+1 for d in digits(x-1, base, n)]
            centers = [projection(doubled, z)/2 for z in roots]
            for r in range(2*n):
                spectrum = [h+c for h, c in zip(means, centers, strict=True)]
                found = locations(spectrum[0], list(map(abs, spectrum[1:])), n, base, k)
                if r in (0, n//3, n, 2*n-1):
                    canonical = digits(int(x*pow(base, r, size) % size)-1, base, n)
                    canonical[0] += 1
                    assert found == possible(canonical, base, k)
                counts["canonical"] += 1
                counts["abstain"] += len(found) == n
                counts["possible"] += len(found)
                counts["empty"] += not found
                centers = [z*c for z, c in zip(roots, centers, strict=True)]
    return counts


def prime_cases():
    """Prove each retained reduced N by the complete factorization of N-1."""
    for n in (32, 64, 128):
        accepted = []
        for base in range(2, 513, 2):
            if base % 3 == 0:
                continue
            m = mpz(base)**n
            if powmod(3, m//2, m+1) != m:
                continue
            for q, _ in fmpz(base).factor():
                for a in range(2, 64):
                    if powmod(a, m, m+1) == 1 and gcd(powmod(a, m//int(q), m+1)-1, m+1) == 1:
                        break
                else:
                    raise ArithmeticError("inconclusive order proof")
            accepted.append(base)
            yield base, n
            if len(accepted) == 4:
                break
        print("Proved reduced bases", n, accepted)


def reduced():
    hardware = reduced_panel((base, n) for base in BASES for n in (32, 64, 128))
    print("Reduced literal powers", dict(hardware))
    successful = reduced_panel(prime_cases())
    assert successful["target hits"] == successful["powers"]
    print("Proved prime controls", dict(successful))


@cache
def weights(n, width):
    """Split scaled angles into signed top limbs and unsigned lower limbs."""
    scale = 1 << BITS
    count = ceil(BITS/LIMB)
    mask = (1 << LIMB)-1
    values = []
    for j in range(width):
        z = root(n)**j
        row = []
        for part in (z.real, z.imag):
            scaled = part*scale
            q = int(scaled.mid().floor().unique_fmpz())
            if not abs(scaled-q) <= 1:
                # Exact zeros or integer endpoints can straddle the rounding boundary.
                q += 1
            assert abs(scaled-q) <= 1
            row.append(q >> (LIMB*(count-1)))
            row.extend((q >> (i*LIMB)) & mask for i in reversed(range(count-1)))
        values.append(row)
    result = np.array(values, dtype=np.int64)
    assert np.max(np.abs(result)) <= mask and width*mask*(1 << 40) < 1 << 63
    return np.ascontiguousarray(result.T)


def merge(row):
    total = 0
    for part in row:
        total = (total << LIMB)+int(part)
    return total


def energy_upper(doubled):
    """Enclose squared centered digits in units of 2^46, with a 55-bit total."""
    rounded = (abs(doubled)+(1 << 24)-1) >> 24
    return int(np.sum(rounded*rounded)) << 46


def stream(n, base, batches, width):
    """A ball for the centered first mode plus an outward integer energy bound."""
    assert n % width == 0 and 0 < base < 1 << 40
    table = weights(n, width)
    stride = root(n)**width
    step = acb(1)
    center = acb(0)
    energy = extreme = seen = 0
    for rows in batches:
        assert rows.dtype == np.int64 and rows.shape[1] == width
        assert rows.min() >= 0 and rows.max() < base
        doubled = 2*rows-(base-1)
        extreme += int(np.count_nonzero((rows == 0) | (rows == base-1)))
        energy += energy_upper(doubled)
        # Two independent coordinates, exact signed integer products.
        projections = doubled @ table.T
        for row in projections:
            half = len(row)//2
            center += acb(merge(row[:half]), merge(row[half:]))*step
            step *= stride
        seen += rows.size
    assert seen == n
    center /= 2 << BITS
    error = arb(0, n*base)/(1 << BITS)
    return center+acb(error, error), energy, extreme


def streamed_checks():
    cases = 0
    rng = np.random.default_rng(SEED)
    for n, width in ((32, 4), (128, 32), (1024, 1024), (2048, 1024), (4096, 1024)):
        base = BASES[0]
        for row in (np.zeros(n, dtype=np.int64), np.full(n, base-1, dtype=np.int64),
                    rng.integers(base, size=n, dtype=np.int64)):
            rows = row.reshape(-1, width)
            center, energy, extreme = stream(n, base, [rows], width)
            doubled = 2*row-(base-1)
            direct = projection(doubled, root(n))/2
            assert center.contains(direct)
            assert 4*energy >= sum(int(y)**2 for y in doubled)
            assert extreme == int(np.count_nonzero(abs(doubled) == base-1))
            cases += 1
    print("Direct streamed checks", cases)


def physical():
    base = BASES[0]
    rng = np.random.default_rng(SEED)
    start = process_time()
    batches = (rng.integers(base, size=(128, BLOCK), dtype=np.int64)
               for _ in range(N//(128*BLOCK)))
    center, energy, extreme = stream(N, base, batches, BLOCK)
    elapsed = process_time()-start
    z = root(N)
    main = (base-z)/(1-z)
    assert 1000*abs(center) < 4*N*base
    assert 10000*energy < 855*N*base**2
    assert 2000*extreme < N and abs(center) > abs(main)/(1 << 300)
    print("Physical energy upper, centered mode, extreme digits, CPU",
          float(arb(energy)/(N*base**2)), float(abs(center)/(N*base)), extreme, round(elapsed, 5))
    rng = np.random.default_rng(SEED)
    start = process_time()
    independent = 0
    for _ in range(N//(128*BLOCK)):
        digits = rng.integers(base, size=128*BLOCK, dtype=np.int64)
        independent += energy_upper(2*digits-(base-1))
    assert independent == energy
    print("Energy-only CPU including input", round(process_time()-start, 5))
    for r in (0, 1, N//3, N//2, N, 2*N-1):
        first = main+center*z**r
        phase = first.arg()
        offset = (base-z).arg()
        closest = (1., 0, 0)
        for k in range(23, 201):
            theta = (1 << k)*phase-offset
            scaled = N*theta/arb.pi()
            assert scaled.rad() < arb(1)/(1 << 212)
            pos = (scaled.mid()+arb(1)/2).floor().unique_fmpz()
            distance = abs(scaled-int(pos))
            assert distance > arb(1)/(1 << 12)
            closest = min(closest, (float(distance), k, (int(pos)-N//2) % N))
        print("Rotation, nearest distance in grid units, depth and index", r, *closest)


def differences():
    """Constant digit controls at physical length, enclosing both high differences."""
    with ctx.workprec(5400):
        z = acb(arb(1)/N).exp_pi_i()
        base = BASES[0]
        h = (base-z)/(1-z)
        for digit in (base//2, base//2+base//65536, 3*base//4):
            center = (2*digit-base+1)/(1-z)
            phase = [(1 << 200)*(h+center*z**r).arg() for r in range(N//3, N//3+191)]
            for order in range(1, 191):
                phase = [y-x for x, y in zip(phase, phase[1:])]
                if order in (30, 190):
                    lo, hi = (2170, 327) if order == 30 else (46360, 2628)
                    assert all(arb(1)/(1 << lo) < abs(d) < arb(1)/(1 << hi) for d in phase)
                    assert all(d*phase[0] > 0 for d in phase)
                    print("Digit, difference order, log2 magnitude",
                          digit, order, float(abs(phase[0]).log()/arb(2).log()))
    for base in BASES:
        beta = (base-root(N)).arg()
        distances = []
        for k in range(23, 201):
            angle = ((1 << k)-1)*beta
            nearest = (angle*N/arb.pi()+arb(1)/2).floor().unique_fmpz()
            distances.append(abs(angle-int(nearest)*arb.pi()/N))
        assert min(distances) > arb(1)/(1 << 39)
        print("Base and minimum unperturbed phase distance", base, float(min(distances)))


def divided_bounds():
    """Check the interpolating arcs, ordinary-position count and rational separation."""
    orders = (50, 55, 65, 80, 105, 140, 185, 240, 300, 360)
    base = 1 << 39
    loss = Fraction(34811, 100000)
    assert Fraction(295**2, 1000**2)*(2*base)**2 < loss*(base-1)**2
    assert 256*arb.pi()*arb(1).exp() < 2200
    assert arb(".355")/arb(2).sqrt() < arb(".8")*arb(".318")
    assert (arb.pi()/(2*N)).cot() > arb(".636")*N
    centered = arb(".212133")
    third = arb(".1062")
    assert arb(".300")/arb(2).sqrt() < centered
    assert centered**2+third**2+2*centered*third*arb(".953") < arb(".315")**2
    assert arb(".31").cos() < arb(".953")
    assert 4*arb(".31")/3 < arb(".132")*arb.pi()
    assert arb(".347")/arb(2).sqrt() < arb(".2454")
    assert 1/(N*(3*arb.pi()/(2*N)).sin()) < arb(".213")
    assert Fraction(694*base, 1000*(base-1))**2 < Fraction(48164, 100000)
    assert 4*arb("1.02")/(3*arb.pi()) < arb(".434")
    assert (arb(".48")*arb.pi()).cos() > arb(".05")
    previous = None
    for m in orders:
        span = (79*m+49)//50
        p = 278+28*m
        assert 2200**(2*m-2) < 2**(p-301-5*m)
        available = N*(1-Fraction(1, 128*3))-2*m*(m+1)
        beta = 1-Fraction(m, span+1)
        safe = beta*available-loss*N
        assert safe > 66000
        missing = N-available
        weighted = beta*(Fraction(1761, 1000)*N-Fraction(9, 4)*missing-6*span)
        assert weighted > (loss+Fraction(1, 8))*N+2+Fraction(9, 4)*550000
        # At RMS .300 only the third harmonic can require extra exclusions.
        cut = missing+Fraction(132, 1000)*N+2*(m+1)
        energy = Fraction(600*base, 1000*(base-1))**2
        trimmed = beta*(Fraction(1761, 1000)*N-Fraction(9, 4)*cut-6*span)
        assert trimmed > (energy+Fraction(1, 8))*N+2+Fraction(9, 4)*98000
        # Extra RMS levels require a separate bound on the other Fourier modes.
        larger = beta*(Fraction(18632, 1000)*N-25*missing-80*span)
        for rms, guaranteed in ((347, 73000), (350, 47000), (355, 5000)):
            energy = Fraction(2*rms*base, 1000*(base-1))**2
            assert larger > (9*energy+2)*N+24+25*guaranteed
        third_mode_bounds(m, span, beta)
        scale = factorial(span)//factorial(m)
        norm = scale << m
        integer = norm << 177
        low = Fraction(scale, 1 << (22*(m-1)+p+2*m-200))
        high = Fraction(factorial(span), m << (21*m-222))
        error = Fraction(norm, 1 << 50000)
        assert low > Fraction(1, 1 << 17000) and high < Fraction(1, 1 << 445)
        assert integer < 1 << 2387 and error < low
        if previous is not None:
            old_integer, old_upper = previous
            assert max(integer*old_upper, old_integer*(high+error)) < Fraction(1, 1 << 14)
        previous = integer, high+error
        if m == orders[0]:
            assert (low-error)/integer > Fraction(1, 1 << 2884)
        if m == orders[-1]:
            assert high+error < Fraction(1, 1 << 2953)
        yield m, span, norm, low, high


def third_mode_bounds(m, span, beta):
    """Recover ordinary positions from the third harmonic at RMS .347B."""
    third = Fraction(1062, 10000)
    missing = Fraction(N, 384)+(2*m+2)*(m+1)
    maximum = Fraction(324, 100)
    for lo, hi, angle in ((2088, 2270, 72), (2270, 2454, 102)):
        a = Fraction(angle, 100)
        c = Fraction(hi, 10000)
        cosine = 1-a**2/2+a**4/24
        assert c*c+third*third+2*c*third*cosine < Fraction(315, 1000)**2
        total = Fraction(132, 100)*(1-4*a/(3*Fraction(314, 100)))-Fraction(16*213, 10000)
        lower = beta*(total*N-16-maximum*missing-36*span)
        upper = (Fraction(80164, 100000)-Fraction(31984*lo, 10**8))*N
        assert lower > upper+maximum*73000


def irregular_controls():
    limits = list(divided_bounds())
    with ctx.workprec(7800):
        base = BASES[1]
        theta = arb.pi()/N
        z = acb(arb(1)/N).exp_pi_i()
        h = (base-z)/(1-z)
        center = (2*(base//2+base//32)-base+1)/(1-z)
        values = [(1 << 200)*(h+center*z**r).arg()/theta
                  for r in range(N//3, N//3+limits[-1][1]+1)]
        for m, span, norm, low, high in limits:
            # Keep endpoints and omit the middle even when the uniform spacing includes it.
            indices = [span*j//m for j in range(m+1)]
            if span//2 in indices:
                mid = indices.index(span//2)
                indices[mid] += 1 if indices[mid+1]-indices[mid] > 1 else -1
            assert len(set(indices)) == m+1 and span//2 not in indices
            weights = []
            for j in indices:
                denominator = prod(j-i for i in indices if i != j)
                weight, rem = divmod(factorial(span), denominator)
                assert not rem
                weights.append(weight)
            assert sum(map(abs, weights)) <= norm
            for degree, target in ((0, 0), (m-1, 0), (m, factorial(span))):
                assert sum(w*i**degree for w, i in zip(weights, indices, strict=True)) == target
            observed = abs(sum(w*values[i] for w, i in zip(weights, indices, strict=True)))
            assert low.numerator < observed*low.denominator
            assert high.numerator > observed*high.denominator
            print("Order, width, log2 irregular difference", m, span,
                  round(float(observed.log()/arb(2).log()), 3))


def margins():
    n, base = N, 1 << 39
    assert 2**-22 < 2*(arb.pi()/(2*n)).sin() < 2**-21
    assert (arb(".0855")/2).sqrt()+arb(".1062") < arb(".313")
    assert n*(arb(313)/314)**n < arb(1)/(1 << 38000)
    for k in range(23, 201):
        first = (k-18+20)//21
        assert 1 <= first <= 9
        assert k+19-21*first <= 37 and k-64-22*(first+6) >= -207
        assert (1 << 19)*sum(2**j for j in range(first, first+7))*16 < base
    angle_cases = 2*n*178*2
    risk = arb(angle_cases)*arb(1/16).exp()/(1 << 133)
    mode_risk = 4*(-2*n*arb(".004")**2).exp()
    energy_risk = (-32*n*(arb(".0855")-arb(1)/12)**2).exp()
    risk += 2*n*2*(mode_risk+energy_risk)
    risk += 2*n/arb(base)**n
    assert risk < arb(1)/(1 << 100)
    print("Uniform failure upper in units of 2^-100", float(risk*(1 << 100)))
    for m, bits, denominator in ((30, 1650, 1024), (190, 42000, 4096)):
        assert (2*m-1)*(arb.pi()*denominator)**(2*m-2)*2**((m+3)*(m-1)+2) < 1 << bits
        assert factorial(m-1) < 1 << (103 if m == 30 else 1162)
    assert arb(".6364")*n/arb.pi()-192*884-191*arb(n)/2000 > 3800*191
    assert arb.pi()/4-arb(58)/1024-arb(378)/4096 > arb(".6364")
    assert 2*315**100 < 318**100 and (1 << 36) > 100*(63*n+40)
    assert arb(".295")/arb(2).sqrt()+arb(".1062") < arb(".315")
    assert n*(arb(315)/318)**n < arb(1)/(1 << 110000)
    print("Derivative and common-rotation constants passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable certificate checks")
    with ctx.workprec(560):
        margins()
        differences()
        irregular_controls()
        small_panel()
        streamed_checks()
        reduced()
        physical()
