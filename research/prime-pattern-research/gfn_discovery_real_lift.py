"""Exact ten-plane carry with one packed binary64 predictor and a pruned quarter."""

from collections import Counter
from copy import copy
import ctypes as ct
from fractions import Fraction as F
from functools import cache
from math import floor, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from flint import arb, ctx, nmod_poly
import numpy as np

from gfn_aligned_carry import paired
from gfn_discovery_direct_short import choice, nonsquare
from gfn_discovery_interval_repair import MISSING, erase, roots
from gfn_discovery_parity_check import (
    CELLS, GUARD, Plan, R, center, mont, output_limit,
)
from gfn_discovery_parity_grid import LOW, N, PRIMES, VARIABLE
from gfn_discovery_quarter_mask import (
    branch_factor, first, multiply, norm_adjoint, second,
)
from gfn_dither import dot, shift, square, value


DROPPED = PRIMES[5]
FIXED = PRIMES[:5]
U = prod(FIXED)
T = U*DROPPED
ROUND = F(1, 1 << 53)
TINY = F(1, 10**200)
ENERGY = F(26, 100)
H_LIMIT = 10_900_000
LEVEL_LIMIT = 1_100_000_000


def certify():
    """Dimension-independent carry bounds and physical-length FFT error."""
    assert N == 1 << 21 and DROPPED == 1_091_043_329 and MISSING == FIXED[-1]
    assert [nonsquare(q) for q in FIXED] == [3, 3, 5, 3, 3]
    assert max(map(nonsquare, VARIABLE)) <= 13
    assert F(3*U, LOW) < F(1, 100)
    # C/U <= (T/(5450*d))/U, d >= 344.
    assert F(DROPPED, 5450*344) < 600
    guard = GUARD + F(65*600, DROPPED) + F(65, T)
    assert guard < F(996, 1000)
    assert guard*DROPPED+18 < LEVEL_LIMIT
    assert 3*T*guard/LOW+2 < H_LIMIT
    # Bound original inverse words, transfers and the five-term output image.
    cap = max(output_limit(q) for q in PRIMES)
    first_output = (5*cap*(max(FIXED)//2) + (R//2)*max(FIXED))//R
    sent = max(max(FIXED), first_output+cap)
    bound_v = ((max(FIXED)//2)*first_output + sent + (R//2)*max(FIXED))//R
    assert sent < 2**31 and bound_v < min(FIXED)
    assert max(first_output, cap, LEVEL_LIMIT) + max(PRIMES)//2 < 2**31
    # Emission needs |sum| < R*q/2 before Montgomery reduction.
    assert sum(q//2 for q in FIXED) + LEVEL_LIMIT+H_LIMIT < R
    assert bound_v+2*H_LIMIT < R

    u = ROUND
    gamma7 = (1+u)**7-1
    mu_mass = F(17, 100)
    small = gamma7*(mu_mass+u*11_100_000)+u*u*11_100_000
    error = small + u*F(118, 100) + u*F(101, 100) + F(H_LIMIT, LOW)
    assert error < 5*u
    assert 5*11_100_000*u < F(1, 10**8)
    assert 65*600+17 < 40_000
    assert F(11_100_000, LOW-1) + F(1, 10**8) < F(4, 65536)
    # The 11-term dot for (D-W)/U includes one coefficient for Jc.
    arithmetic = ((1+u)**12-1)*(DROPPED+40_000) + F(65, U)
    assert arithmetic < F(2, 10**6)
    print("Guard, word cap, emission mass, normalization error / u",
          float(guard), bound_v, sum(q//2 for q in FIXED)+LEVEL_LIMIT+H_LIMIT, float(error/u))

    beta = (1+u)**3*(1+u+F(1, 2**90))
    factor = beta**60*(1+u)**2
    for radius, root in ((F(1), F(1)), (ENERGY, F(51, 100))):
        assert root**2 >= radius
        fft = N*((factor-1)*radius + factor*(10*u*root+25*u*u)) + TINY
        passed = fft*DROPPED/5450 + arithmetic
        # After translating by the nearest integer, |difference| < .52.
        assert passed < F(12, 1000)
        extra = 251*passed + F(1, 10**11)
        if radius == ENERGY:
            assert extra < F(8, 10)
        else:
            assert extra > 1
        print("Energy ratio, convolution, quotient, pruned decision bounds",
              float(radius), float(fft), float(passed), float(extra))

    # Independent redraws with adversarial errors inside each midpoint bin.
    per_word = F(1, 4) + F(2, 8192) + F(3, LOW)
    exponent = 2*N*(ENERGY-per_word)**2/(1+F(1, LOW))**4
    assert exponent > 399 and (N//2+683)*F(2, 5)**399 < F(1, 10**150)
    print("Energy Hoeffding exponent", float(exponent))


@cache
def table(m):
    """Dyadic roots from certified 96-bit sine/cosine seeds, then exact products."""
    assert 2 <= m <= N//2 and m & (m-1) == 0
    stride = min(1024, 2*m)
    with ctx.workprec(192):
        step = arb.pi()/(2*m)

        def root(index):
            parts = (step*index).sin_cos()
            coords = []
            for y in reversed(parts):
                fixed = (y*(1 << 96) + arb(1)/2).floor().unique_fmpz()
                assert fixed is not None
                coords.append(int(fixed))
            return tuple(coords)

        small = [root(j) for j in range(stride)]
        large = [root(j) for j in range(0, 2*m, stride)]
    coefficients = np.empty(2*(m-1), dtype=np.float64)
    count = 1
    while count < m:
        for j in range(count):
            index = (4*j+1)*(m//(2*count))
            a, b = small[index % stride]
            c, d = large[index//stride]
            # Integer conversion is the only rounding. Scaling by 2^-192 is exact.
            pos = 2*(count-1+j)
            coefficients[pos] = float(a*c-b*d)*2.0**-192
            coefficients[pos+1] = float(a*d+b*c)*2.0**-192
        count *= 2
    return coefficients


def native(folder):
    source = Path(__file__).with_suffix(".cpp")
    module = Path(folder)/"real_lift.so"
    run(["clang++", "-std=c++20", "-O3", "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC",
         "-ffp-contract=off", "-fsanitize=undefined", "-fsanitize-trap=undefined",
         str(source), "-o", str(module)], check=True)
    lib = ct.CDLL(str(module))
    vector = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    lib.estimate.argtypes = [ct.c_int, vector, vector, vector, ct.c_bool]
    lib.estimate.restype = None
    lib.fused.argtypes = [ct.c_double]*3
    lib.fused.restype = ct.c_double
    return lib


def real_square(lib, normalized, single=False):
    data = np.ascontiguousarray(normalized, dtype=np.float64)
    answer = np.empty_like(data)
    m = len(data)//2
    assert len(data) == 2*m
    lib.estimate(m, data, table(m), answer, single)
    return answer


def physical(lib):
    # Random half signs use the largest variance in the rounding model.
    values = [1 if x & 1 else -1 for x in Random(20261223019).randbytes(N)]
    prime = 469_762_049
    polynomial = nmod_poly(values, prime)
    coefficients = polynomial*polynomial
    del polynomial
    expected = np.fromiter((center(int(coefficients[j])-int(coefficients[j+N]), prime)
                            for j in range(N)), dtype=np.float64, count=N)
    del coefficients
    expected *= 0.25
    data = np.array(values, dtype=np.float64)*0.5
    del values
    assert max(abs(expected.min()), abs(expected.max())) < 5450*float(GUARD)
    for case in ("signs", "constant", "unit"):
        if case != "signs":
            amplitude = 0.5 if case == "constant" else 1.0
            data.fill(amplitude)
            expected = (2*np.arange(N, dtype=np.float64)+2-N)*(amplitude**2)
        approx = real_square(lib, data)
        err = np.abs(approx-expected)
        assert err.max() < (5.868e-8 if case == "unit" else 1.584e-8)
        wrong = np.abs(real_square(lib, data, True)-expected)
        assert wrong.max() > 5e-6
        print("Full replay", case, "peak, double and single errors, singles over 5e-6",
              np.max(np.abs(expected)), err.max(), wrong.max(), np.count_nonzero(wrong > 5e-6))


def reduced_plan(full):
    """Reuse the variable scales and Montgomery transfer of the original plan."""
    plan = copy(full)
    plan.t, plan.fixed = U, FIXED
    plan.fields = full.fields[:5]
    plan.cofactors = []
    for q in FIXED:
        base = plan.s*(U//q)
        k, scale = choice(R*R*pow(base*(N//8), -1, q) % q, q)
        assert k % 2 and (k*base*(N//8)*scale**2-R**2) % q == 0
        plan.fields.append((q, k*base, R, scale))
        plan.cofactors.append(k*(U//q))
    plan.matrix = [[center(R**2*x*pow(plan.s*y, -1, q), q) for x in plan.parts]
                   for q, y in zip(FIXED, plan.cofactors, strict=True)]
    return plan


@cache
def cap(q):
    return output_limit(q)


def inverse_words(plan, raw, image, rho, alternate, stats):
    """Use emitted residues for connected steps. Seed boundary cases directly."""
    rows = [[] for _ in raw]
    for j, (q, denominator, target, scale) in enumerate(plan.fields):
        if image is None:
            source = [x*target*pow(denominator, -1, q) % q for x in raw]
        else:
            inv = (N//8)*pow(R, -1, q) % q
            source = [x*inv % q for x in square(image[j])]
            assert all((x*denominator-y*target) % q == 0
                       for x, y in zip(source, raw, strict=True))
        if rho is not None and q == MISSING:
            source = erase(source, rho, q)
        for row, x in zip(rows, source, strict=True):
            w = center(x, q)
            other = w-q if w >= 0 else w+q
            if alternate and abs(other) <= cap(q):
                w = other
                stats["alternate words"] += 1
            assert abs(w) <= cap(q)
            row.append(w)
    return rows


def estimate_lifts(lib, plan, rows, bits, estimate, stats):
    """Only inverse words, diagonal bits and the FFT estimate enter the predictor."""
    data = [plan.transport(row, b, stats) for row, b in zip(rows, bits, strict=True)]
    raw_weight = float(F(plan.d*plan.radix, U))
    coeffs = [float(F(plan.d*w, U)) for w in plan.parts]
    coeffs += [float(F(-w, U)) for w in plan.cofactors]
    images, guesses, parities = [], [], []
    for i, x in enumerate(shift(estimate)):
        incoming = data[i-1][2]
        if i == 0:
            incoming = [-w for w in incoming]
        v = [center(mont(t*center(plan.radix, q)+w, q), q)
             for t, q, w in zip(data[i][1], FIXED, incoming, strict=True)]
        approx = raw_weight*float(x)
        for y, weight in zip(rows[i][:5]+v, coeffs, strict=True):
            approx = lib.fused(y, weight, approx)
        images.append(v)
        guesses.append(approx)
        parities.append(incoming[0] & 1)
    return images, guesses, parities


def parity_round(y, b):
    bit = b & 1
    return 2*round((y-bit)*0.5)+bit


def repair(plan, rho, images, guesses, parities, stats):
    """Recover an integral lift, correcting the last centered residue in place."""
    levels = [round(x) for x in guesses]
    if rho is None:
        return levels

    q = MISSING
    k = plan.cofactors[-1]//(U//q)
    assert k in (1, 3) and q % 3 == 2
    f = branch_factor(q, rho)
    norm, g = norm_adjoint(f)
    assert norm == q and sum(map(abs, f)) == 251
    assert 126*sum(map(abs, g)) < 2**31
    residual = [x-j for x, j in zip(guesses, levels, strict=True)]
    bits = [(b-sum(v)-j) & 1 for b, v, j in zip(parities, images, levels, strict=True)]
    stride = len(levels)//4
    for start in range(stride):
        projection = multiply(f, residual[start::stride])
        parity = multiply(f, bits[start::stride])
        rounded = []
        for y, b in zip(projection, parity, strict=True):
            z = parity_round(y, b)
            assert parity_round(y, b ^ 1) != z
            assert parity_round(y+2, b) == z+2
            stats["damaged decisions"] += 1
            assert abs(z) <= 126 and abs(y-z) < 0.8
            stats["parity needed"] += int(round(y) != z)
            rounded.append(z)
        for i, delta in zip(range(start, len(levels), stride), multiply(g, rounded), strict=True):
            assert 1000*abs(delta) < 504*q
            e = 0 if k == 1 else center(delta, 3)
            step, remainder = divmod(delta+e*q, k)
            assert remainder == 0
            adjusted = images[i][-1]+step
            assert max(abs(adjusted), abs(delta+e*q)) < 2**31
            new = center(adjusted, q)
            levels[i] += k*((adjusted-new)//q)-e
            images[i][-1] = new
            stats[f"repaired k={k}"] += 1
    return levels


def project(lib, plan, images, levels, draws, a, stats):
    """Choose carries, then normalize without rounding away the small terms."""
    mu = F(a*U, plan.radix)
    high = float(mu)
    low = float(mu-F.from_float(high))
    weights = [float(F(a*y, plan.radix)) for y in plan.cofactors]
    carries, normalized = [], []
    for v, level, draw in zip(images, levels, draws, strict=True):
        assert abs(level) < LEVEL_LIMIT and draw % 8 == 4 and 0 < draw < 65536
        dot_value = 0.0
        for x, w in zip(v, weights, strict=True):
            dot_value = lib.fused(x, w, dot_value)
        approx = lib.fused(level, high, dot_value)
        h = floor(approx+draw/65536)
        assert abs(h) < H_LIMIT
        y = lib.fused(level, high, -h) + lib.fused(level, low, dot_value)
        exact = a*(dot(v, plan.cofactors)+level*U)
        assert abs(F(approx+draw/65536) - F(draw, 65536) - F(exact, plan.radix)) < F(1, 10**8)
        stats["uncompensated errors"] += abs(F(approx-h)-F(exact-h*plan.radix, plan.radix)) > 5*ROUND
        carries.append(h)
        normalized.append(y)
    return carries, normalized


def emit(plan, a, images, levels, carries, bits, exact, normalized):
    """Check the scaled output and next real input against an independent D."""
    c = plan.radix
    output = [[] for _ in plan.fields]
    digits, parity = [], []
    for i, prev in enumerate(shift(carries)):
        h, level, v = carries[i], levels[i], images[i]
        digit = a*exact[i]-c*h+prev
        assert abs(digit) <= c and (digit & 1) == (bits[i]^prev) & 1
        assert abs(F(normalized[i])-F(digit, c)) < 5*ROUND
        digits.append(digit)
        parity.append((bits[i]^prev) & 1)
        for j, (q, _, _, scale) in enumerate(plan.fields):
            if j < 5:
                weights = [a*y for y in plan.cofactors]+[a*U, 1, 0]
                numerator = paired(v+[level, prev, 0], [center(w*R*scale, q) for w in weights])
            else:
                numerator = v[j-5]*center(a*plan.cofactors[j-5]*R*scale, q)
                numerator += paired([h, prev], [center(-c*R*scale, q), center(R*scale, q)])
            out = mont(numerator, q)
            assert abs(out) < q and (out-digit*scale) % q == 0
            output[j].append(out)
    return digits, parity, output, normalized


def update(lib, plan, raw, bits, image, estimate, rho, alternate, a, rng, stats, stress=False):
    n, c = len(raw), plan.radix
    assert max(map(abs, raw)) <= GUARD*plan.s*T
    assert bits == [x & 1 for x in raw]
    rows = inverse_words(plan, raw, image, rho, alternate, stats)
    images, guesses, parities = estimate_lifts(lib, plan, rows, bits, estimate, stats)
    # The exact quotient and raw input are for the oracle only.
    r = [dot(row[:5], plan.parts) for row in rows]
    quotient = [(x-y)//plan.s for x, y in zip(raw, r, strict=True)]
    exact = [plan.d*x+y for x, y in zip(r, shift(quotient), strict=True)]
    assert parities == [x & 1 for x in exact]
    target = [F(x-dot(v, plan.cofactors), U) for x, v in zip(exact, images, strict=True)]
    assert all(abs(F(x)-t) < F(1, 500_000) for x, t in zip(guesses, target, strict=True))
    if stress and rho is not None:
        # Align errors with row zero of the quartic operator. Test both signs.
        f = branch_factor(MISSING, rho)
        for i in range(n):
            coeff = (f[0], -f[3], -f[2], -f[1])[i//(n//4)]
            sign = 1 if (coeff > 0) ^ alternate else -1
            guesses[i] += sign*0.00315
            assert abs(F(guesses[i])-target[i]) < F(3172, 10**6)
    if stress:
        wrong = list(estimate)
        wrong[-1] = -wrong[-1]
        _, changed, _ = estimate_lifts(lib, plan, rows, bits, wrong, Counter())
        assert abs(F(changed[0])-target[0]) > 1
        stats["wrong wrap"] += 1
    levels = repair(plan, rho, images, guesses, parities, stats)
    assert exact == [dot(v, plan.cofactors)+j*U for v, j in zip(images, levels, strict=True)]
    draws = [4, 65532]+[rng.randrange(8192)*8+4 for _ in range(n-2)]
    carries, normalized = project(lib, plan, images, levels, draws, a, stats)
    state = emit(plan, a, images, levels, carries, parities, exact, normalized)
    assert (value(state[0], c)-a*plan.d*value(raw, c)) % (c**n+1) == 0
    stats["seed" if image is None else "connected"] += 1
    stats["words"] += n
    return state


def replay(lib):
    rng = Random(20261223020)
    stats = Counter()
    pool = sorted(VARIABLE)
    plans = [first(), second()]
    plans += [Plan([pool[i] for i in indices], list(PRIMES[:6]), d, Counter())
              for d, indices in CELLS.items()]
    for full in plans:
        plan = reduced_plan(full)
        n, c = 32, plan.radix
        limit = int(GUARD*plan.s*T)
        raw = [limit, -limit, limit-1, 1-limit, 0, 1, -1]
        raw += [rng.randint(-limit, limit) for _ in range(n-len(raw))]
        raw[-1] = -limit
        dense = [rng.randint(-c//2, c//2) for _ in range(n)]
        sparse = [c//2, 0, -c//3]+[0]*(n-4)+[c//4]
        for rho in (None, *roots(MISSING)):
            for alternate in (False, True):
                for a in (1, 3):
                    seed = update(lib, plan, raw, [x & 1 for x in raw], None,
                                  [x/(c*c) for x in raw], rho, alternate, a, rng, stats, True)
                    for initial in (None, dense, sparse):
                        if initial is None:
                            state = seed
                        else:
                            columns = [[center(x*scale, q) for x in initial]
                                       for q, _, _, scale in plan.fields]
                            state = initial, [x & 1 for x in initial], columns, [x/c for x in initial]
                        for factor in (a, 1, 3, 1):
                            digits, parity, image, normalized = state
                            before = plan.d*value(digits, c)
                            assert sum(x*x for x in digits) <= ENERGY*N*c*c
                            diagonal = [0 if i & 1 else parity[i//2]^parity[i//2+n//2]
                                        for i in range(n)]
                            prediction = real_square(lib, normalized)
                            state = update(lib, plan, square(digits), diagonal, image, prediction,
                                           rho, alternate, factor, rng, stats)
                            assert (plan.d*value(state[0], c)-factor*before**2) % (c**n+1) == 0
    assert stats["words"] == 58_240 and stats["connected"] == 1680
    assert stats["parity needed"] >= 112*8 and stats["wrong wrap"] == 140
    assert min(stats["repaired k=1"], stats["repaired k=3"], stats["uncompensated errors"]) > 0
    print("Checks", dict(stats))


def prices():
    """Fully occupied lane arithmetic sensitivity, separate from measured time."""
    warp_count = N//32
    field = 4096*(641+591+1286)
    transform = (40*(N//4)*8+6*(N//2))//N
    assert transform == 83 and 5*field//4 == 12_892_160
    lift = 1+10
    emission = 5+1+1+2+1
    correction = 1+7+2
    for quarters in (4, 5):
        saving = F(quarters*field, 4*warp_count)
        real = transform+lift+emission+(correction if quarters == 5 else 0)
        print("Quarters, gross saved lanes, new double operations",
              quarters, float(saving), real)
        for visits in (137_404_118, 137_338_550):
            total = F(visits, warp_count)
            for ratio in (1, 2, 32):
                serial = total-saving+real*ratio
                overlap = max(total-saving, real*ratio)
                print("Visits, relative cost, serial and independent savings (%)",
                      visits, ratio, round(100*float(1-serial/total), 4),
                      round(100*float(1-overlap/total), 4))
    print("Peak-only ms with 40 SM, 1.59 GHz and two results/clock",
          [round(N*x/127_200_000, 6) for x in (40, 73, 83, 104, 114)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    certify()
    prices()
    with TemporaryDirectory() as folder:
        library = native(folder)
        replay(library)
        physical(library)
