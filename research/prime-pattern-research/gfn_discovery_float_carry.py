"""Replay the nearest-level carry with four C++ binary32 squares and integer controls."""

from collections import Counter
from ctypes import CDLL, POINTER, c_int
from fractions import Fraction as F
from math import prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz

from gfn_discovery_parity_check import (
    BLOCK, CELLS, GUARD, HIGH, LIMIT, LOW, N, ORDER, Plan, R, RATIO, center, dot,
    mont, nearest, nonsquare, output_limit, paired, shift, square, value,
)
from gfn_discovery_parity_grid import PRIMES, VARIABLE


SMALL = (5_767_169, 7_340_033, 13_631_489, 14_155_777)
FIXED = PRIMES[:3]+SMALL
OLD = prod(PRIMES[:6])
T = prod(FIXED)
HALF = F(1, 2)


def float_bounds(q):
    """Check the binary32 range inductively for both square schedules."""
    half = q//2
    small = q < 2**23

    def product(x):
        # The rounded root ratio has absolute error <= 2^-26.
        # The exact high-product correction also absorbs <= 2^22.
        assert x < 2**24
        bound = int(q*(HALF+F(x, 2**26)))
        assert bound+2**22 < 2**24
        return bound

    # The unsigned bias has unit spacing within 2^22 of its midpoint.
    # Only forward butterflies use it for products. The last one or two
    # layers can skip folding before the signed-bias octet products.
    forward = half
    for _ in range(2 if small else 1):
        assert forward < 2**23
        forward += product(forward)
    # The ninth forward layer is lazy only for the two smaller fields.
    inside = half+product(half) if small else half
    assert inside < 2**23
    assert product(forward) < 2**24

    # Eight products below 2^48, followed by signed division by 2^32.
    inverse = half+2**19
    peak = max(q-1, forward)
    for _ in range(18):
        weighted = product(2*inverse)
        peak = max(peak, 2*inverse, weighted)
        inverse = max(half, weighted) if small else half
        assert inverse < 2**23
    assert inverse < q and peak < 2**24

    # The exact quotient for integral input is >= 1/(2q) away from
    # any half-integer. Test the rounded reciprocal at the largest fold.
    unit = 1 << (q.bit_length()+23)
    reciprocal = F(nearest(unit, q), unit)
    error = peak*abs(q*reciprocal-1)
    assert error < HALF
    print("Field, peak fold input, scaled rounding error, packed forward and inverse",
          q, peak, float(error), inside, inverse)


def bounds():
    assert FIXED[:3] == (1_103_626_241, 1_102_053_377, 1_099_431_937)
    assert len(set(VARIABLE+FIXED)) == 65 and N == 2**21
    for q in SMALL:
        assert fmpz(q).is_prime() and q % ORDER == 1 and q < 2**24
        float_bounds(q)
    # The small transforms may return any signed representative below q.
    words = {q: output_limit(q) for q in VARIABLE+FIXED[:3]}
    words.update({q: q-1 for q in SMALL})
    k = {q: nonsquare(q) for q in words}
    u = max(words[q] for q in VARIABLE)
    transfers, vs = [], []
    for q in FIXED:
        first = 5*u*(q//2)
        p = (first+LIMIT*q)//R
        sent = p+words[q]
        second = p*(q//2)+sent
        assert max(first, second) < 2**63 and sent < LIMIT
        transfers.append(sent)
        vs.append((second+LIMIT*q)//R)

    # Keep the old absolute guard. With c=r+S b, D=d r+J b,
    # |D|/T <= .995 Told/T + (1+C) max(|r|/S)/T.
    radius = sum(sorted(F(k[q]*words[q], q) for q in VARIABLE)[-5:])
    lift = (GUARD*OLD+radius*(HIGH+1))/T
    mu_min, mu = F(T, HIGH), F(3*T, LOW)
    mass = sum(vs)
    y = sum(F(k[q]*v, q) for q, v in zip(FIXED, vs, strict=True))
    level = int(y+lift)
    h = int(mu*lift)+2
    # Rounding each high weight costs <= 1/2 + 1/(2*BLOCK).
    # Include the arithmetic shift of the high dot and reciprocal rounding.
    error = 1+F(mass, 2*BLOCK)+F(mass, 2*BLOCK**2)
    top = mu*y+error
    lift_error = error/mu_min+top/(2*BLOCK**2)
    final_error = F(mass, 2*BLOCK**2)+F(level, 2*BLOCK)+mu/(LOW-1)
    assert lift+lift_error < HALF and final_error < F(4, 65536)
    reciprocal = F(BLOCK**2, mu_min)+1
    hi = max(mu*BLOCK*k[q]/q+1 for q in FIXED)
    assert max(u, *vs)+max(max(FIXED)//2, hi, BLOCK//2) < LIMIT
    assert max(top, reciprocal, level*(mu+1)+h) < LIMIT
    assert top*reciprocal+BLOCK**2//2 < 2**63
    assert (mass//2+BLOCK)*BLOCK < 2**63
    assert top*BLOCK+mass//2+BLOCK+level*(BLOCK//2) < 2**63
    assert mass+level+2*h < R
    # A fixed field emits one diagonal term and two slope terms, each
    # multiplied by a centered weight, before signed Montgomery reduction.
    packed = [(v+2*h)*(q//2)//R+q//2+1
              for q, v in zip(FIXED, vs, strict=True) if q in SMALL]
    assert max(packed) < 2**23
    print("Packed carry output limits", packed)
    print("T/Told, minimum ST/C²", T/OLD, RATIO*T/OLD)
    print("u, sent, v, emission mass", u, max(transfers), max(vs), mass+level+2*h)
    print("Lift with error, projection error", float(lift+lift_error), float(final_error))
    print("High weight, shifted dot, level, h bounds", int(hi), int(top), level, h)
    return words


def odd_dot(x, weights):
    """Use paired products up to the final scalar term."""
    result = paired(x[:-1], weights[:-1])+x[-1]*weights[-1]
    assert -(1 << 63) <= result < 1 << 63
    return result


def carry(plan, coefficients, rows, draws, a, stats):
    c = plan.radix
    weights = [nearest(a*x*BLOCK**2, c) for x in plan.cofactors]
    hi = [nearest(w, BLOCK) for w in weights]
    lo = [w-BLOCK*h for w, h in zip(weights, hi, strict=True)]
    reciprocal = nearest(BLOCK**2*c, a*T)
    whole = nearest(a*T, c)
    frac = nearest((a*T-whole*c)*BLOCK, c)
    r, quotients, projected, sent = [], [], [], []
    for coeff, row in zip(coefficients, rows, strict=True):
        u = row[:5]
        r.append(dot(u, plan.parts))
        b, rem = divmod(coeff-r[-1], plan.s)
        assert rem == 0
        quotients.append(b)
        p = [mont(odd_dot(u, w), q) for w, q in zip(plan.matrix, FIXED, strict=True)]
        projected.append(p)
        sent.append([x-y for x, y in zip(row[5:], p, strict=True)])

    outputs = []
    for i, previous in enumerate(shift(quotients)):
        incoming = sent[i-1] if i else [-x for x in sent[-1]]
        v = [mont(x*center(c, q)+y, q)
             for x, y, q in zip(projected[i], incoming, FIXED, strict=True)]
        top, low = odd_dot(v, hi), odd_dot(v, lo)
        level = -nearest((top >> 24)*reciprocal, BLOCK**2)
        raw = dot(v, plan.cofactors)
        exact = plan.d*r[i]+previous
        assert raw+level*T == exact and abs(level) <= 14
        if not i and previous:
            assert raw+level*T != plan.d*r[i]-previous
            stats["wrong wrap rejected"] += 1
        remainder = top+((low+(draws[i] << 32)) >> 24)+level*frac
        h = level*whole+(remainder >> 24)
        scaled = top*BLOCK+low+level*(whole*BLOCK+frac)*BLOCK
        assert abs(scaled*c-a*exact*BLOCK**2)*65536 < 4*c*BLOCK**2
        assert h == (scaled+(draws[i] << 32)) >> 48 and abs(h) <= 10_800_829
        outputs.append((v, level, h, exact))

    digits = []
    image = [[] for _ in plan.fields]
    for i, (v, level, h, exact) in enumerate(outputs):
        prev = outputs[i-1][2] if i else -outputs[-1][2]
        digit = a*exact-c*h+prev
        assert abs(digit) <= c
        digits.append(digit)
        for j, (q, _, _, scale) in enumerate(plan.fields):
            if j < 5:
                factors = [a*x for x in plan.cofactors[:6]]+[a*T, 1, a*plan.cofactors[6]]
                terms = v[:6]+[level, prev, v[6]]
                num = odd_dot(terms, [center(w*R*scale, q) for w in factors])
            else:
                num = v[j-5]*center(a*plan.cofactors[j-5]*R*scale, q)
                num += paired([h, prev], [center(-c*R*scale, q), center(R*scale, q)])
            word = mont(num, q)
            assert abs(word) < q and (word-digit*scale) % q == 0
            if q in SMALL:
                assert abs(word) < 2**23
            image[j].append(word)
    assert (value(digits, c)-a*plan.d*value(coefficients, c)) % (c**len(digits)+1) == 0
    stats["positions"] += len(digits)
    return digits, image


def build_square(folder):
    source = Path(__file__).with_name("gfn_discovery_float_square.cpp")
    library = Path(folder)/"square.so"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fno-fast-math", "-ffp-contract=off", "-DSHORT_REPLAY", "-fPIC",
         "-shared", source, "-o", library], check=True, timeout=60)
    native = CDLL(str(library)).short_square
    native.argtypes = [POINTER(c_int), c_int]
    native.restype = None
    return native


def replay(variable, d, words, shift_bits, rng, stats, native):
    plan = Plan(list(variable), list(FIXED), d, stats)
    assert plan.s*OLD >= RATIO*plan.radix**2
    # The C++ octet finish has the same 2^-14 gain as the integer fields.
    # Keep two alternative scaling conventions as exact-arithmetic controls.
    for j in range(8, 12):
        q, base, target, scale = plan.fields[j]
        scale = scale*pow(2, -shift_bits, q) % q
        plan.fields[j] = q, base, target, min(scale, q-scale)
    n = 32
    limit = int(GUARD*plan.s*OLD)
    coeffs = [limit, -limit, limit-1, 1-limit, 0, 1, -1]
    coeffs.extend(rng.randint(-limit, limit) for _ in range(n-len(coeffs)))
    rows = [[center(x*target*pow(base, -1, q), q) for q, base, target, _ in plan.fields]
            for x in coeffs]
    draws = [4, 65532]+[rng.randrange(8192)*8+4 for _ in range(n-2)]
    for a in (1, 3):
        digits, image = carry(plan, coeffs, rows, draws, a, stats)
        for factor in (1, 3, 3, 1, 3, 1):
            actual = square(digits)
            assert max(map(abs, actual)) <= limit
            inverse = [[] for _ in actual]
            for (q, base, target, _), plane in zip(plan.fields, image, strict=True):
                bits = shift_bits if q in SMALL else 0
                gain = pow(2, 2*bits-14, q)
                observed = None
                if q in SMALL and bits == 0:
                    assert len(plane) == 32
                    observed = (c_int*32)(*plane)
                    native(observed, q)
                    stats["native squares"] += 1
                for i, x in enumerate(square(plane)):
                    expected = center(gain*x, q)
                    if observed is not None:
                        w = observed[i]
                        assert w == expected
                        stats["native words"] += 1
                        stats["wrong gain rejected"] += w != center(x, q)
                    else:
                        w = expected
                        other = w-q if w >= 0 else w+q
                        if abs(other) <= words[q] and rng.getrandbits(1):
                            w = other
                    assert abs(w) <= words[q] and (w*base-target*actual[i]) % q == 0
                    inverse[i].append(w)
            digits, image = carry(plan, actual, inverse, draws, factor, stats)
            stats["squares"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the carry checks")
    limits = bounds()
    rng = Random(20261222)
    cells = {d: [VARIABLE[::-1][i] for i in indices] for d, indices in CELLS.items()}
    cells[484] = [VARIABLE[i] for i in (0, 1, 10, 16, 21)]
    cells[538] = [VARIABLE[i] for i in (2, 3, 5, 15, 35)]
    with TemporaryDirectory() as folder:
        native = build_square(folder)
        for bits in (7, 16, 0):
            counts = Counter()
            for d, variables in cells.items():
                replay(variables, d, limits, bits, rng, counts, native)
            assert counts["squares"] == 84 and counts["wrong wrap rejected"] > 0
            if bits == 0:
                assert counts["native squares"] == 336 and counts["native words"] == 10_752
                assert counts["wrong gain rejected"] > 0
            label = f"Control input scale 2^-{bits}" if bits else "Native octets, original input scale"
            print(label, dict(counts))
