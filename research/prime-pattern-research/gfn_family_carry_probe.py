"""Certify distinct exact carry responses on nonzero receiving strips at d=484."""

from collections import Counter
from fractions import Fraction as F
from math import log2
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from flint import ctx, fmpq_mat, fmpz_mat, fmpz_poly

from gfn_discovery_parity_check import GUARD, N, R, output_limit
from gfn_discovery_parity_kernel import center, kernel, nearest, plan
from gfn_family_local512_exterior import inputs


# Small combinations for the two fixed lists of physical field constants.
# Only their image, rank and exact column sums enter the certificate.
DIRECTIONS = {
    1: [
        (7808, -14901, -44996, -3487, 36289),
        (749, 359, 42354, -13038, -36369),
        (-10969, 36293, 7301, 1240, -62034),
        (7532, -4740, -55425, 14855, -13978),
        (-7988, 16756, -33372, 58147, -21769),
        (-28211, 27520, 24764, 89706, 40650),
        (7091, -42123, 50785, 36941, 32701),
        (-48694, 105528, 7801, -5908, 4747),
        (17173, -10576, -22603, -19746, -79050),
        (-20830, 33212, -14098, -17320, 85823),
        (-20005123, -9135718, -1694589, -1670510, -1616716),
    ],
    3: [
        (-7532, 4740, 55425, -14855, 13978),
        (749, 359, 42354, -13038, -36369),
        (-48694, 105528, 7801, -5908, 4747),
        (10969, -36293, -7301, -1240, 62034),
        (28211, -27520, -24764, -89706, -40650),
        (27314, -52887, -7351, 5382, -29718),
        (-3161, 21392, -37695, -2247, -25745),
        (-18846, 31845, 47157, 73447, -74689),
        (20830, -33212, 14098, 17320, -85823),
        (15991, -46584, 28306, -46756, 69514),
        (-6646742, -3093549, -557520, -532021, -566750),
    ],
}

FREE = (0, 1, 2, 4, 5)
DRAW = 32772
UNIT = 1 << 48
PAIRS = 1875
SPAN = 241 * PAIRS - 1
EDGE = 255 * 4096 + 415
X = 256 * 2000 + 144
Y = EDGE + 1 - X


def normalized(x, q):
    return F(center(x, q), q)


def dots(x, y):
    return sum(s * t for s, t in zip(x, y, strict=True))


def residuals(p, a):
    k = [c // (p.t // q) for q, c in zip(p.fixed, p.cofactors, strict=True)]
    assert k == [3, 1, 5, 1, 1, 3]
    assert [v * (p.t // q) for v, q in zip(k, p.fixed, strict=True)] == p.cofactors
    m = nearest((a * p.t) << 24, p.radix) << 24
    errors = [F(q * nearest(a * c * UNIT, p.radix) - w * m, UNIT)
              for q, c, w in zip(p.fixed, p.cofactors, k, strict=True)]
    assert min(abs(errors[j]) for j in FREE) > F(4, 10**7)
    # Includes the small change in the omitted coordinate induced by d*r.
    slack = 4 * F(p.radix, p.t)
    assert slack < F(2, 10**6)
    error = (F(3, 10**9) + slack / 2**25 + abs(errors[3]) * (F(13, 2000) + slack)
             + sum(abs(errors[j]) for j in FREE) / 2000)
    assert error < F(2, 10**8)
    print("Multiplier, total rounding bound", a, float(error))
    return k, F(m, UNIT), errors


def certificate(p, a):
    """Centered images of integer directions in the eleven target coordinates."""
    fields = [row[0] for row in p.fields[:5]]
    rows = []
    for direction in DIRECTIONS[a]:
        r = 4 * dots(direction, p.parts)
        row = [F(4 * v, q) for v, q in zip(direction, fields, strict=True)]
        row.append(normalized(a * r, p.s))
        for j in FREE:
            q = p.fixed[j]
            row.append(normalized(p.d * r * pow(p.cofactors[j], -1, q), q))
        rows.append(row)

    den = [*fields, p.s, *(p.fixed[j] for j in FREE)]
    integers = [[int(x * d) for x, d in zip(row, den, strict=True)] for row in rows]
    assert all(x * d == t for row, values in zip(rows, integers, strict=True)
               for x, d, t in zip(row, den, values, strict=True))
    assert abs(fmpz_mat(integers).det()) == 4**5 * p.s * (p.t // p.fixed[3])
    widths = [sum(abs(v) for v in col) / 2 for col in zip(*rows, strict=True)]
    assert sum(widths[:5]) < F(3, 10)
    assert sum(b * q * c for b, q, c in zip(widths[:5], fields, p.parts, strict=True)) < 4 * p.s
    assert all(b < F(1, 5) and output_limit(q) * 5 < 4 * q
               for b, q in zip(widths[:5], fields, strict=True))
    assert widths[5] < F(3, 10**9) and max(widths[6:]) < F(1, 2000)
    print("Width sum, phase, five-coordinate max", *(float(x) for x in
          (sum(widths[:5]), widths[5], max(widths[6:]))))
    return den, fmpq_mat(integers).inv()


def displacements(p):
    """Check both signs of all possible nonzero differences by symmetry."""
    weights = [pow(c, -1, q) for c, q in zip(p.cofactors, p.fixed, strict=True)]
    margins = [F(3 * abs(center(p.radix, q)), 5 * R) + F(1, 1000) for q in p.fixed]
    thresholds = [int(2 * x * q) + 1 for x, q in zip(margins, p.fixed, strict=True)]
    assert max(margins) < F(3, 40)
    # One admissible change of representative suffices for a pair.
    exceptions = []
    for step in range(1, SPAN // 2 + 1):
        for j in FREE:
            if abs(center(4 * step * weights[j], p.fixed[j])) >= thresholds[j]:
                break
        else:
            exceptions.append(step)
    print("Differences, no forced crossing", SPAN // 2, exceptions)
    return weights, margins, exceptions


def separate(p, data, shifts, step):
    """Pick two normalized v vectors that straddle a projection threshold."""
    k, rate, errors = data
    weights, margins, _ = shifts
    delta = [normalized(4 * step * w, q) for w, q in zip(weights, p.fixed, strict=True)]
    assert (dots(k, delta) - F(4 * step, p.t)).denominator == 1
    base = 4 * step * rate / p.t + dots(delta, errors)
    crossing = None
    if abs(base) <= F(4, 10**8):
        crossing = next(j for j in FREE if abs(delta[j]) > 2 * margins[j])
        delta[crossing] += -1 if delta[crossing] > 0 else 1
    gap = 4 * step * rate / p.t + dots(delta, errors)
    assert abs(gap) > F(4, 10**8)
    return delta, crossing, abs(gap)


def probe(p, a, data, basis, shifts, b, step):
    k, rate, errors = data
    den, inverse = basis
    delta, crossing, _ = separate(p, data, shifts, step)
    movable = [j for j in FREE if j != crossing]
    mass = sum(k[j] for j in movable)
    assert mass >= 8
    offset = F(b, p.t) + dots(k, delta) / 2
    mid = [(offset - round(offset)) / mass if j in movable else F(0) for j in range(6)]
    first = [m - d / 2 for m, d in zip(mid, delta, strict=True)]
    phase = -F(DRAW, 65536) - rate * (b + 2 * step) / p.t - dots(errors, mid)
    target = [F(0)] * 5 + [phase % 1]
    for j in FREE:
        q = p.fixed[j]
        target.append(first[j] - normalized(b * shifts[0][j], q))
    scaled = [v * q for v, q in zip(target, den, strict=True)]
    coords = fmpq_mat([[x.numerator for x in scaled]])
    for i, x in enumerate(scaled):
        coords[0, i] /= x.denominator
    coeffs = [round(F(int(x.p), int(x.q))) for x in (coords * inverse).entries()]
    u = [4 * dots(coeffs, col) for col in zip(*DIRECTIONS[a], strict=True)]
    r = dots(u, p.parts)
    assert abs(r) < 4 * p.s and r % 4 == 0
    return r, crossing


def case(p, a, b, h, r):
    """A physically realizable five-coefficient window with signed representatives."""
    assert abs(h) <= a * SPAN and b % 4 == 0
    v, rem = divmod(b // 4, 241)
    v, w = 2 * v, 2 * rem
    u = 2 * nearest(h * p.radix, 4 * a * 241)
    limit = PAIRS * (p.radix // 2 - 2)
    assert abs(v) <= limit and abs(u) <= limit
    raw = [0, 2 * p.s * 241 * u, p.s * b, r, 0]
    inverse = [[center(x * t * pow(d, -1, q), q) for q, d, t, _ in p.fields] for x in raw]
    stats = Counter()
    messages = [p.transport(row, 0, stats) for row in inverse]
    assert [x[0] for x in messages] == [0, 0, 0, r, 0]
    projections = p.project(messages, raw, [DRAW] * 5, a, stats)
    digits, bits, image = p.emit(projections, a, stats)
    assert projections[2][3] == h and projections[4][3] == 0
    assert digits[3] + p.radix * digits[4] == a * (p.d * r + b) + h
    record = [a]
    for i, row in enumerate(inverse):
        record.extend(z % R for z in row)
        record.extend([projections[i][3], bits[i]])
        record.extend(plane[i] for plane in image)
    return digits[3:], " ".join(map(str, record)), (u, v, w, r, raw)


def support(p, sample, damage=None):
    """Independently square by residue classes and check both complete strips."""
    u, v, w, r, raw = sample
    z = {X: 1, Y: r // 2, X - 128: p.s, EDGE - X + 128: w}
    for amount, offset, target, omit in ((v, 16, EDGE, 1), (u, 143, EDGE - 1, 0)):
        quotient, extra = divmod(amount // 2, PAIRS)
        indices = [256 * j + offset for j in range(2000) if j % 16 != omit]
        assert len(indices) == PAIRS
        for j, left in enumerate(indices):
            z[left] = 241 * p.s
            z[target - left] = 2 * (quotient + (j < extra))
    if damage == "overlap":
        z[272] = 241 * p.s
    if damage == "offset":
        assert r != 0
        z[Y + 1] = z.pop(Y)
    assert max(z) * 2 < N and max(map(abs, z.values())) < p.radix // 2
    assert len(z) == 4 * PAIRS + 4 + (damage == "overlap")
    assert len(z) * p.radix**2 < 4 * GUARD * p.s * p.t
    parity = {X, X - 128}
    for j in range(2000):
        if j % 16 != 1:
            parity.add(256 * j + 16)
        if j % 16:
            parity.add(256 * j + 143)
    if damage == "overlap":
        parity.add(272)
    assert {i for i, x in z.items() if x & 1} == parity
    assert all(i % 4096 not in range(416, 520) for i in z)
    assert all((Y + i) % 4096 not in range(312, 416) for i in z)
    pieces = {}
    for index, value in z.items():
        pieces.setdefault(index % 256, {})[index // 256] = value
    series = {j: fmpz_poly([v.get(i, 0) for i in range(max(v) + 1)]) for j, v in pieces.items()}
    product = {}
    for j, left in series.items():
        for k, right in series.items():
            pos = (j + k) % 256
            block = (left * right).left_shift((j + k) // 256)
            product[pos] = product.get(pos, fmpz_poly()) + block

    def coefficient(i):
        return int(product[i % 256][i // 256]) if i % 256 in product else 0

    if damage == "offset":
        assert coefficient(EDGE + 1) != r and coefficient(EDGE + 2) == r
        return
    assert [coefficient(i) for i in range(EDGE - 2, EDGE + 3)] == raw
    if damage == "overlap":
        assert coefficient(X + 272) == 2 * 241 * p.s
        return
    assert all(coefficient(i) == (r if i == EDGE + 1 else 0)
               for row in range(512) for i in range(4096 * row + 416, 4096 * row + 520))


def compiled(cases):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        source = inputs()
        for name in (kernel.CARRY, kernel.PLAN):
            (folder / name).write_text(source[name])
        binary = folder / "probe"
        run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
             Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=30)
        run([binary], input="\n".join([str(len(cases)), *cases]) + "\n",
            text=True, check=True, timeout=20)


def probes(p, a, data, basis, shifts):
    rng = Random(20261224182 + a)
    lower = -241 * PAIRS * ((p.radix // 2 - 2) // 2)
    width = 241 * (PAIRS * (p.radix // 2 - 2) + 1)
    for step in [1, SPAN // 2, *shifts[2]] + [rng.randint(1, SPAN // 2) for _ in range(256)]:
        b = 4 * rng.randint(lower, lower + width - step - 1)
        r, crossing = probe(p, a, data, basis, shifts, b, step)
        yield step, crossing, case(p, a, b, 2 * a * step, r), case(p, a, b + 4 * step, -2 * a * step, r)


def audit():
    assert ctx.threads == 1
    p = plan()
    shifts = displacements(p)
    cases = []
    width = 241 * (PAIRS * (p.radix // 2 - 2) + 1)
    assert 4 * width < p.t and width > 2**160
    assert p.radix // (2 * 241) > 2 * PAIRS + 1
    for a in (1, 3):
        count = width * (2 * a * SPAN + 1)
        assert count > 2**192
        print("Distinct states, bits", count, log2(count))
        data = residuals(p, a)
        basis = certificate(p, a)
        exceptions = shifts[2]
        assert exceptions
        print("Minimum exceptional gap", float(min(separate(p, data, shifts, dx)[2]
                                                   for dx in exceptions)))
        crosses = Counter()
        for step, crossing, left, right in probes(p, a, data, basis, shifts):
            crosses[crossing] += 1
            assert abs(left[0][1] - right[0][1]) == 1
            assert abs(left[0][0] - right[0][0]) == p.radix
            cases.extend([left[1], right[1]])
            if step in (1, SPAN // 2) or step == exceptions[-1]:
                for result in (left, right):
                    support(p, result[2])
                if step == 1:
                    support(p, left[2], damage="overlap")
                    support(p, left[2], damage="offset")
                    b = left[2][-1][2] // p.s
                    zero = [case(p, a, b, 2 * a, 0), case(p, a, b + 4, -2 * a, 0)]
                    assert zero[0][0] == zero[1][0]
                    cases.extend(entry[1] for entry in zero)
        print("Probe pairs, by crossing field", sum(crosses.values()), dict(crosses))
    compiled(cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the certificate checks")
    audit()
