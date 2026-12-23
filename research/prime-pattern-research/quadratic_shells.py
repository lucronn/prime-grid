"""Arithmetic weights, shell counts and a complete tiny Fourier inversion."""

from collections import Counter, defaultdict
from functools import cache
from math import comb, gcd, isqrt, prod
from time import process_time

import numpy as np

from overlap_check import factor
from primitive import divisors
from quadratic_check import ramanujan
from quadratic_cube import shell_points
from quadratic_gaussian import bilinear
from quadratic_lift import gradient
from quadratic_linear import prime_powers, projective_directions
from quadratic_reverse import norm
from quadratic_shell_phase import orientations
from quadratic_single_bounds import LIVE, M, N
from quadratic_theta_block import theta
from structure import primes_through


MODULI = (1, 3, 5, 7, 9, 15)
BOUND = 128
SMALL_PRIMES = primes_through(BOUND)


@cache
def multiplicity(u, v):
    """Count unrestricted relative norm generators on small integral shells."""
    assert 0 < u <= BOUND and 2*v*v < u*u
    content = dict(factor(gcd(u, v), SMALL_PRIMES))
    count = 8
    for p, exponent in factor(u*u-2*v*v, SMALL_PRIMES):
        common = content.get(p, 0)
        if p % 8 == 1:
            count *= (common+1)*(exponent-common+1)
        elif p % 8 in (3, 5):
            count *= common+1
        elif p % 8 == 7 and (common % 2 or exponent % 2):
            return 0
    return count


@cache
def kernels(modulus, common, determinant):
    """Number of projective kernel summands whose annihilator contains w."""
    answer = 1
    for p, q in prime_powers(modulus):
        shared = gcd(q, common)
        if shared == q:
            answer *= q+q//p
        elif determinant % (q*shared):
            return 0
        else:
            answer *= shared
    return answer


@cache
def transform(modulus, common, determinant):
    """Both unnormalized odd transforms, in units of 1/modulus^4."""
    total = sum(b*b*ramanujan(modulus//b, determinant//(b*b)) for b in divisors(common))
    return modulus*total, modulus**2*kernels(modulus, common, determinant)


def masks(modulus):
    points = np.indices((modulus,)*4, dtype=np.int64).reshape(4, -1)
    a, b, c, d = points
    z = bilinear(points)
    actual = np.zeros(len(z), dtype=np.int64)
    for x, y in projective_directions(modulus):
        actual += ((a*x+c*y) % modulus == 0) & (((-b-d)*x+(b-d)*y) % modulus == 0)
    expected = (z % modulus == 0).astype(np.int64), actual
    common = np.gcd.reduce(points, axis=0)
    common = np.gcd(common, modulus)
    transformed = np.array([transform(modulus, int(k), int(v)) for k, v in zip(common, z)])
    recovered = []
    for values, row in zip(expected, transformed.T):
        original = values.reshape((modulus,)*4)
        prediction = row.reshape(original.shape)
        assert np.max(abs(np.fft.fftn(original)-prediction)) < 1e-7
        inverse = np.fft.ifftn(prediction)
        assert np.max(abs(inverse-original)) < 1e-10
        recovered.append(inverse.real.round().astype(np.int16))
    return recovered


def unit_residues():
    checks = changed = 0
    for q in MODULI:
        points = np.indices((q,)*4, dtype=np.int64).reshape(4, -1)
        u, v = norm(points), bilinear(points)
        initial = v % q == 0
        expected = sum(gcd(a, c, q)*q for a, c in np.ndindex(q, q))
        assert expected <= 16*q**3
        for _ in range(4):
            points = (points+np.array(gradient(points))) % q
            u, v = (3*u+4*v) % q, (2*u+3*v) % q
            assert np.array_equal(v, bilinear(points) % q)
            assert int((v == 0).sum()) == expected
            changed += int(((v == 0) != initial).sum())
            checks += len(v)
    assert changed > 0
    print("Unit changes, changed determinant membership", checks, changed)


def group_weights(u, v, modulus):
    """Count exact common contents by subtraction, without listing the points."""
    exact_counts = {}
    answer = [0, 0]
    for b in reversed(divisors(modulus)):
        if u % (b*b) or v % (b*b):
            continue
        count = multiplicity(u//(b*b), v//(b*b))
        count -= sum(n for c, n in exact_counts.items() if c % b == 0)
        assert count >= 0
        exact_counts[b] = count
        for i, value in enumerate(transform(modulus, b, v)):
            answer[i] += count*value
    return answer


def shell_checks():
    checks = Counter()
    for u in range(1, BOUND+1):
        groups = defaultdict(Counter)
        for w in shell_points(u):
            groups[bilinear(w)][gcd(*w)] += 1
            checks["vectors"] += 1
        radius = isqrt((u*u-1)//2)
        for v in range(-radius, radius+1):
            elements = groups[v]
            assert multiplicity(u, v) == sum(elements.values())
            checks["occupied" if elements else "missing"] += 1
            for modulus in MODULI:
                weights = Counter()
                for content, count in elements.items():
                    weights[transform(modulus, gcd(content, modulus), v)] += count
                expected = [sum(pair[i]*n for pair, n in weights.items()) for i in (0, 1)]
                assert group_weights(u, v, modulus) == expected
                checks["group checks"] += 1
                checks["varying within shell"] += len(weights) > 1
    assert norm((3, 0, 0, 0)) == norm((1, 2, 0, 2)) == 9
    assert bilinear((3, 0, 0, 0)) == bilinear((1, 2, 0, 2)) == 0
    print("Odd weight pair on U=9,V=0,J=3", transform(3, 3, 0), transform(3, 1, 0))
    print("Relative norm and content checks", dict(checks))


def unit_orbits():
    """Balance the two conjugates by requiring -u <= 2v < u."""
    limit = 2048
    actual = Counter()
    for u in range(1, isqrt(2*limit)+1):
        for point in shell_points(u):
            v = bilinear(point)
            n = u*u-2*v*v
            if n <= limit and -u <= 2*v < u:
                actual[n] += 1
    for n in range(1, limit+1):
        ideals = 1
        divisor_bound = 1
        for p, e in factor(n, SMALL_PRIMES):
            divisor_bound *= comb(e+3, 3)
            if p % 8 == 1:
                ideals *= comb(e+3, 3)
            elif p != 2:
                ideals *= 0 if e % 2 else e//2+1
        assert actual[n] == 8*ideals and ideals <= divisor_bound
    print("Norm classes, occupied, balanced generators", limit, len(actual), sum(actual.values()))


def binary_inverse():
    """Sum the old affine lifts on the complete frequency grid for h=8."""
    h = 8
    period, m = h*h//2, h//2
    grid = np.indices((h,)*4, dtype=np.int64).reshape(4, -1)
    spectrum = np.zeros((period,)*4)
    for r in orientations(h).T:
        rhs = -(norm(r)+1)//(2*h)
        for f in range(m):
            w = (r[:, None]*f+m*grid) % period
            index = (w.T @ r+h*f*rhs) % period
            # Opposite seeds give complex conjugates, so only the cosine is needed.
            spectrum[tuple(w)] += np.cos(2*np.pi*index/period)
    spectrum *= period**4*2/h**5
    # Transform one coordinate at a time to keep the working set small.
    values = spectrum.astype(np.complex128)
    del spectrum
    for axis in range(4):
        values = np.fft.ifft(values, axis=axis)
    assert np.max(abs(values.imag)) < 1e-10
    result = np.rint(values.real).astype(np.int8)
    assert np.max(abs(values.real-result)) < 1e-10
    assert result.min() == 0 and result.max() == 1 and result.sum() == period**4*2//h**3
    return result


def inversion():
    start = process_time()
    odd = {j: masks(j) for j in MODULI}
    mid = process_time()
    binary = binary_inverse()
    setup = process_time()
    print("Odd coefficients, binary modes, setup CPU", 2*sum(j**4 for j in MODULI),
          binary.size, mid-start, setup-mid)
    counts = Counter()
    for a in (63, 127, 191):
        radius = isqrt(a+31)
        points = np.indices((2*radius+1,)*4, dtype=np.int16).reshape(4, -1)-radius
        radial = norm(points)
        window = (a-32 < radial) & (radial < a+32)
        selected = points[:, window]
        counts["box points"] += len(radial)
        dyadic = binary[tuple(selected % 32)]
        assert np.array_equal(dyadic, (norm(selected) == a) & (bilinear(selected) % 8 == 0))
        active = selected[:, dyadic.astype(bool)]
        signed = bilinear(active)
        for j, pair in odd.items():
            hits = [mask[tuple(active % j)] for mask in pair]
            for z in range(8*j, isqrt((a*a-1)//2)+1, 8*j):
                if gcd(a, z) != 1:
                    continue
                in_window = abs(signed-z) < 4*j
                recovered = [int(row[in_window].sum()) for row in hits]
                target = a*a-2*z*z
                direct = len(theta(target))
                assert recovered == [16*direct]*2
                counts["nonempty" if direct else "empty"] += 1
                counts["odd" if direct % 2 else "even"] += 1
                counts["labels"] += 1
    print("Complete inversions, box and label CPU", dict(counts), process_time()-setup)


def constants():
    # Uniform bound for the summed multiplicity and common divisor terms.
    assert len(primes_through(255)) == 54
    for e in range(64):
        assert (e+1)**8 <= 2**(20+e)
        assert (4*e+1)**2 <= comb(e+24, 24)
    # (e+1)^2 * 2^(-e/4) decreases past e=63.
    assert 65**8 < 2*64**8
    assert 3+54*5 < 280
    # (4e+5)^2/(4e+1)^2 <= (e+25)/(e+1) follows by expansion.
    assert 280+4*25 == 380
    h, t = M//2, N//2-M//2
    assert h == 55_365_475 and t == 27_682_736 and h-1 == 2*t+2
    assert 2*LIVE < 2**25
    # Count the odd central ray samples t0 <= T*J/64 coprime to J.
    assert t-7 == 27_682_729 and t+24_140_073-7-4 == 51_822_798
    # S=1 absolute central contribution, including the full volume.
    j = 24_228_025
    assert h+j-t < 2**26
    assert 4160*2**26*2**27*16*9*64*16 < 2**85
    central = max(j-2*t, h-1+2*j-4*t)+1_031_752+85
    assert central < -5_877_500
    # 28 volume, 2 dyadic density, 128/period, Bessel product, kernels.
    amplitude = 5+1+7+18+4+380-N//2
    assert amplitude < -83_047_780
    print("Central upper, one nonzero shell upper, pooled upper", central, amplitude, amplitude+24)


def orbit_bounds():
    assert len(primes_through(1023)) == 172
    # 2^(-1/5) < 7/8, hence each small Euler majorant costs at most 2^12.
    assert 8**5 < 2*7**5
    for j in range(100):
        assert comb(4*j+3, 3) <= comb(j+34, 34)
    assert 4*24_228_025+2**28 < 2**29
    assert N < 2**28 and M-1 < 2**27
    group = 44+172*12+30+4*35-N//2
    assert group < -83_045_000
    cutoff = 109_350_000
    assert 1+cutoff < 2**27 and cutoff+2**28 < 2**29
    short = 44+29+1+3*cutoff//4+3*27+27+1_031_752-N//2
    assert short+24 < -3500
    print("One absolute norm upper, all short norms upper, pooled upper", group, short, short+24)
    cutoff = 110_730_000
    assert 16*9**4 < 2**17
    assert N//2+cutoff//4+3 < 2**27
    assert 5+1+7+4+17+8+27+1+47 < 150
    small = 150+1_031_752+3*24_228_025-N//2
    large = 150+3*cutoff//4-N//2
    assert max(small, large)+1+24 < -500
    print("Refined short-norm upper, small boxes, large boxes, pooled",
          small, large, max(small, large)+1+24)


if __name__ == "__main__":
    constants()
    orbit_bounds()
    shell_checks()
    unit_orbits()
    unit_residues()
    inversion()
