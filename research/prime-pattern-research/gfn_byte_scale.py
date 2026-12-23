"""Check weighted inverse words through byte-tiled carries and successive squares."""

from fractions import Fraction
from random import Random

import numpy as np
from gmpy2 import mpz

from gfn_byte_carry import chunks_by_lane, pack_columns
from gfn_byte_quad import MASK24, owner_words, projections
from gfn_byte_scale_transform import FACTORS, scales
from gfn_grid_t4 import CASES
from gfn_pair_envelope import (
    COFACTORS, DELTA, FIELDS, GUARD, LARGE, N, Q, R, SCALE, SMALL, SPLIT, TABLE, UNIT,
    center, dot, montgomery, nearest, projection, shift, square,
)
from gfn_projection_chain import evaluate
from gfn_scale_projection_exit import limit, redraw

ROOTS = tuple(scales())
BASES = [b*m for b, m in zip(FACTORS, COFACTORS, strict=True)] + [Q]
RECOVER = [pow(m, -1, q) for m, q in zip(BASES[:-1], FIELDS, strict=True)]
OCTET = [(N//8)*pow(R, -1, q) % q for q in FIELDS]
UNSIGNED = [True, True, True, False]*11 + [True, True, False, False]
GUARDED = int(GUARD*Q)
MASS = sum(FACTORS)
WEIGHT = sum(FIELDS)+MASS


def bounds():
    # The transform scale and the minimum admissible weights are separate checks.
    for j, q in enumerate(FIELDS):
        assert OCTET[j]*ROOTS[j]**2*BASES[j] % q == 1
        assert FACTORS[j] == next(b for b in range(1, 12)
                                  if pow(b*COFACTORS[j], (q-1)//2, q) == 1)
    assert sum(b != 1 for b in FACTORS) == 6
    assert MASS == 35 and WEIGHT == 12_740_198_446
    assert 10953*LARGE**2 < Q and 3*Q < 64000*SMALL*(SMALL-1)
    top = MASS*64000*UNIT + WEIGHT
    biased = top + 32000*UNIT + (1 << 29)
    error = (Fraction(WEIGHT+(1 << 29)+2, 10953*UNIT)
             + Fraction(biased, 1 << 62))
    assert error < Fraction(1, 2)-GUARD
    assert biased >> 29 < R//2 and nearest(1 << 61, 10953*UNIT) < R//2
    assert Fraction(WEIGHT, SCALE) < DELTA
    assert WEIGHT*(UNIT//2+1) + 2*top + WEIGHT + UNIT < 1 << 63
    assert 2*WEIGHT*SPLIT < 1 << 63
    common = dot(FIELDS[::2], [*FIELDS[1::2], MASS])
    assert common < 1 << 63
    assert max(FIELDS)+UNIT//2+1 < R//2
    assert 6*(UNIT//2+1)**2 < 1 << 63

    # Low half, coefficient rounding at byte 2, clipping at byte 3, h, draw, floor.
    residual = 11*(32768+255*128+128*256) + (MASS+1)//2 + 3
    guarded = residual + 64000*GUARD
    free = residual + 2*MASS*64000
    assert free < 1 << 23
    # The unsigned-byte bias can also be added once after the tensor products.
    raw_low = 48*128**2*257
    assert raw_low+max(FIELDS)//2 < 1 << 30
    quotients = []
    for q in FIELDS:
        # Include the single folded offset and both signed raw chunks.
        matrix = max(48*255*(q//2), (1+65536)*raw_low + (1 << 30) + q//2)
        assert matrix < 1 << 63
        z = (matrix+q*(R//2))//R
        assert z < R//2
        assert q*(q//2)+z*(q//2+1) < q*(R//2)
        quotients.append(z)
    print("Weights, lift error, projection error, common sum",
          MASS, float(error), WEIGHT/SCALE, common)
    print("Guarded and unrestricted residual bounds, maximum |z|",
          int(guarded), free, max(quotients))
    return int(guarded), free


def byte_matrix(whole, e, d):
    expanded = []
    for a, second, third in zip(whole[:-1], e, d, strict=True):
        expanded.extend((a, 256*a, 65536*a+256*second, (a << 24)+256*third))
    expanded.extend((1, 256, 65536, whole[-1]))
    columns = [[root*R**2*x for x in expanded] for root in ROOTS]
    return pack_columns(columns, UNSIGNED, fields=FIELDS)


def fold_bias(bias):
    # Reduce the polynomial in 256 modulo each field only once, off device.
    halves = bias[:, 0::2]+256*bias[:, 1::2]
    values = (halves[0::2]+65536*halves[1::2]).ravel()
    middle = 1 << 30
    return np.array([middle+center(int(x)-middle, q)
                     for x, q in zip(values[:11], FIELDS, strict=True)]+[0]).reshape(3, 4)


def folded_words(staged, matrix, offsets):
    packed, bias = matrix
    chunks = chunks_by_lane(staged, packed, np.zeros_like(bias),
                            mutation=True, last_mask=0x00008080)
    low = chunks[:, :, 0::2]+offsets
    assert 0 < low.reshape(32, 12)[:, :11].min() and low.max() < 1 << 31
    result = low+65536*chunks[:, :, 1::2]
    assert not result[:, :, 2, 3].any()
    return result


def paired(row, coefficients):
    # As in the device dot, only the final signed interpretation is bounded.
    left, right = row[::2], row[1::2]
    even, odd = coefficients[::2], coefficients[1::2]
    value = -dot(left, right)-dot(even, odd)
    for x, y, a, b in zip(left, right, even, odd, strict=True):
        assert -R//2 <= x+b < R//2 and -R//2 <= y+a < R//2
        value = (value+(x+b)*(y+a)) % (1 << 64)
    signed = center(value, 1 << 64)
    assert signed == dot(row, coefficients)
    return signed


class Plan:
    def __init__(self, radix, a):
        self.radix = radix
        self.a = a
        scaled = [a*x for x in BASES]
        self.whole = [nearest(x, radix) for x in scaled]
        fractions = [projection(center(x, radix), radix) for x in scaled]
        self.frac_hi, self.frac_lo = zip(*fractions, strict=True)
        self.frac = projections(fractions)
        slopes = [projection(x, radix**2) for x in scaled]
        self.slope = projections(slopes)
        self.high, self.low = zip(*slopes, strict=True)
        self.reciprocal = nearest(1 << 61, self.high[-1])
        self.e = [nearest(f*256, SCALE) for f in self.frac[:-1]]
        self.d = [min(32767, max(-32768, nearest(f*65536, SCALE))) for f in self.frac[:-1]]
        self.matrix = byte_matrix(self.whole, self.e, self.d)
        self.offsets = fold_bias(self.matrix[1])
        self.raw = [center(a*BASES[j]*ROOTS[j]*R, q) for j, q in enumerate(FIELDS)]
        self.cancel = [center(-radix, q) for q in FIELDS]

    def lift(self, t):
        high = paired(t[:10], self.high[:10])+t[10]*self.high[10]+self.high[-1]//2
        h = -(((high >> 29)*self.reciprocal) >> 32)
        assert abs(h) <= MASS
        return [*t, h]

    def slope_parts(self, row):
        high = paired(row[:10], self.high[:10])+row[10]*self.high[10]+row[11]*self.high[11]
        low = paired(row, self.low)
        assert high*SPLIT+low == dot(row, self.slope)
        return high, low

    def pack(self, row, previous, draw):
        prev_hi, prev_lo = previous
        high = paired(row, self.frac_hi)+prev_hi+(draw << 14)
        low = paired(row, self.frac_lo)+prev_lo
        small = (high+(low >> 24)) >> 30
        fixed = dot(row, self.frac)+prev_hi*SPLIT+prev_lo+draw*(SCALE//TABLE)
        assert small == fixed//SCALE
        # DP2A.hi uses the upper two signed bytes after the low-three-byte XOR.
        partial = 128*sum(self.e)
        for t, e, d in zip(row[:-1], self.e, self.d, strict=True):
            partial += (((t >> 16) & 255)-128)*e + (t >> 24)*d
        assert abs(partial) < R//2
        residual = small-256*partial
        last = (residual & MASK24) | ((row[-1] & 255) << 24)
        assert center(last, 1 << 24) == residual and center(last >> 24, 256) == row[-1]
        integral = dot(row, self.whole)
        return row[:-1]+[last], integral+small, integral*SCALE+fixed, abs(residual)


def signed_words(x, signs):
    return [x*inv % q - ((signs >> j) & 1)*q
            for j, (q, inv) in enumerate(zip(FIELDS, RECOVER, strict=True))]


def as_rows(words):
    return words.transpose(1, 0, 2, 3).reshape(32, 12)[:, :11].tolist()


def matrix_check(plan, staged, expected):
    original = as_rows(owner_words(staged, plan.matrix))
    folded = as_rows(folded_words(staged, plan.matrix, plan.offsets))
    for z, row, alternative in zip(expected, original, folded, strict=True):
        for j, q in enumerate(FIELDS):
            assert (row[j]-ROOTS[j]*R**2*z) % q == 0
            assert (row[j]-alternative[j]) % q == 0
    return [[montgomery(w, q) for w, q in zip(row, FIELDS, strict=True)] for row in folded]


def mutations(plan, staged):
    dropped = byte_matrix(plan.whole, [0]*11, [0]*11)
    missing = staged.copy()
    missing[:, -1] &= MASK24
    correct = as_rows(owner_words(staged, plan.matrix))
    variants = (owner_words(staged, dropped), owner_words(missing, plan.matrix),
                folded_words(staged, plan.matrix, np.full((3, 4), 1 << 30)*
                             (plan.offsets != 0)))
    for changed in variants:
        assert any((x-y) % q for row, other in zip(correct, as_rows(changed), strict=True)
                   for x, y, q in zip(row, other, FIELDS, strict=True))


def edge_checks(plan, rng, free):
    tests = 0
    for c in (-GUARDED, 0, GUARDED):
        for mask in range(2048):
            t = signed_words(c, mask)
            assert dot(plan.lift(t), BASES) == c
            tests += 1
    for _ in range(256):
        c = rng.randint(-GUARDED, GUARDED)
        assert dot(plan.lift(signed_words(c, rng.getrandbits(11))), BASES) == c
        tests += 1
    # Every ±q corner is a representative of zero. Exercise arbitrary words
    # as well, including ambiguous lifts near the half-modulus cut.
    rows = [plan.lift([q if mask >> j & 1 else -q for j, q in enumerate(FIELDS)])
            for mask in range(2048)]
    assert all(dot(row, BASES) == 0 for row in rows)
    assert {row[-1] for row in rows} >= {-MASS, MASS}
    rows.extend(plan.lift(signed_words(c, rng.getrandbits(11)))
                for c in (Q//2, -Q//2, Q//2-1, 1-Q//2))
    while len(rows) < 2304:
        rows.append(plan.lift([rng.randint(-q, q) for q in FIELDS]))
    peak = 0
    for start in range(0, len(rows), 32):
        batch = rows[start:start+32]
        packed, expected = [], []
        for i, row in enumerate(batch):
            incoming = ((-1)**i*2*MASS*64000*UNIT, 0)
            words, z, _, residual = plan.pack(row, incoming, (i % 2)*(TABLE-1))
            assert residual <= free
            peak = max(peak, residual)
            packed.append(words)
            expected.append(z)
        staged = np.array(packed, dtype=np.int64)
        matrix_check(plan, staged, expected)
        if start == 0:
            mutations(plan, staged)
    return tests, len(rows), peak


def field_square(plane, q):
    # Independent polynomial square by packing nonnegative residues in 80 bits.
    n = len(plane)
    assert n*q*q < 1 << 80
    packed = b"".join((t % q).to_bytes(10, "little") for t in plane)
    data = (mpz.from_bytes(packed, "little")**2).to_bytes(20*n, "little")
    values = [int.from_bytes(data[i:i+10], "little") for i in range(0, len(data), 10)]
    return [(values[i]-values[n+i]) % q for i in range(n)]


def step(plan, digits, image, draws, rng, guarded, detected):
    radix = plan.radix
    coefficients = square(digits)
    assert max(map(abs, coefficients)) <= GUARDED
    inverse = []
    for j, q in enumerate(FIELDS):
        raw = field_square(image[j], q)
        plane = []
        for word, c in zip(raw, coefficients, strict=True):
            t = word*OCTET[j] % q - rng.getrandbits(1)*q
            assert (t*BASES[j]-c) % q == 0
            if (t*COFACTORS[j]-c) % q:
                detected.add("scale")
            plane.append(t)
        inverse.append(plane)
    rows = [plan.lift(t) for t in zip(*inverse, strict=True)]
    slopes = [plan.slope_parts(row) for row in rows]
    prior = [(-slopes[-1][0], -slopes[-1][1]), *slopes[:-1]]
    packed, quotients = [], []
    peak = 0
    for i, previous in enumerate(prior):
        assert dot(rows[i], BASES) == coefficients[i]
        words, z, fixed, residual = plan.pack(rows[i], previous, draws[i])
        assert residual <= guarded
        peak = max(peak, residual)
        prev = coefficients[i-1] if i else -coefficients[-1]
        target = plan.a*(radix*coefficients[i]+prev)*SCALE + draws[i]*(SCALE//TABLE)*radix**2
        assert abs(fixed*radix**2-target) <= WEIGHT*radix**2
        assert fixed//SCALE == z
        packed.append(words)
        quotients.append(z)
    digits = [plan.a*c-radix*z+prev
              for c, z, prev in zip(coefficients, quotients, shift(quotients), strict=True)]
    assert max(map(abs, digits)) <= limit(radix)
    owners = []
    for start in range(0, len(rows), 32):
        staged = np.array(packed[start:start+32], dtype=np.int64)
        owners.extend(matrix_check(plan, staged, quotients[start:start+32]))
    following = []
    for j, q in enumerate(FIELDS):
        plane = []
        for i, digit in enumerate(digits):
            previous = owners[i-1][j] if i else -owners[-1][j]
            numerator = rows[i][j]*plan.raw[j]+owners[i][j]*plan.cancel[j]+previous
            assert abs(numerator) < q*(R//2)
            out = montgomery(numerator, q)
            assert -q < out < q and (out-ROOTS[j]*digit) % q == 0
            if i == 0 and 2*previous % q:
                detected.add("wrap")
            if i and i % 4 == 0 and (owners[i-2][j]-previous) % q:
                detected.add("stale")
            plane.append(out)
        following.append(plane)
    return digits, following, peak


def trajectory(radix, plans, n, rng, guarded):
    modulus = mpz(radix)**n+1
    detected = set()
    peak = 0
    steps = 0
    for initial in ([-1]+[0]*(n-1), [radix//2]*n, [rng.randrange(radix) for _ in range(n)]):
        draws = [rng.randrange(TABLE) for _ in range(n)]
        carry = [redraw(x, u, radix) for x, u in zip(initial, draws, strict=True)]
        digits = [x-radix*z+prev for x, z, prev in zip(initial, carry, shift(carry), strict=True)]
        expected = evaluate(initial, radix, modulus)
        assert evaluate(digits, radix, modulus) == expected
        image = [[center(x*root, q) for x in digits] for root, q in zip(ROOTS, FIELDS, strict=True)]
        for a in (1, 1, 1, 1, 3, 1, 3, 3):
            digits, image, residual = step(plans[a], digits, image, draws, rng, guarded, detected)
            peak = max(peak, residual)
            expected = a*expected**2 % modulus
            assert evaluate(digits, radix, modulus) == expected
            steps += 1
    assert detected == {"scale", "wrap", "stale"}
    return steps, peak


def check():
    rng = Random(20261221358)
    guarded, free = bounds()
    lifts = edges = steps = words = 0
    edge_peak = trajectory_peak = 0
    physical = [(d << s)**4 for s, d, _ in CASES.values()]
    for radix in (SMALL, *physical, LARGE):
        plans = {a: Plan(radix, a) for a in (1, 3)}
        for plan in plans.values():
            count, rows, peak = edge_checks(plan, rng, free)
            lifts += count
            edges += rows
            edge_peak = max(edge_peak, peak)
        if radix in physical:
            for n in (32, 256):
                count, peak = trajectory(radix, plans, n, rng, guarded)
                steps += count
                words += count*n*len(FIELDS)
                trajectory_peak = max(trajectory_peak, peak)
    print("Guarded lifts, unrestricted matrix rows, connected steps, field words",
          lifts, edges, steps, words)
    print("Peak absolute residuals on stress cases and trajectories", edge_peak, trajectory_peak)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions for arithmetic replay")
    check()
