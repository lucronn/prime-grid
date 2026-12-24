"""Test how many distinct messages a zero receiving strip can require."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import product
from math import log2
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from flint import ctx, fmpz_poly

from gfn_discovery_parity_check import GUARD, LOW, N, output_limit
from gfn_discovery_parity_kernel import center, kernel, nearest, plan
from gfn_family_local512_exterior import inputs


@dataclass(frozen=True)
class Cut:
    pairs: int
    stride: int
    offset: int
    first: int

    @property
    def edge(self):
        return 255 * 4096 + self.first - 1


CUTS = (Cut(1000, 512, 104, 104), Cut(2000, 256, 143, 416))


def limits(cut, c, d, a):
    width = d // 2 - 1
    digit = c // 2 - 2
    bound = a * (width * cut.pairs - 1)
    count = width * (cut.pairs * digit + 1)
    joint = count * (2 * bound + 1)
    # Taking h = 0,...,4a-1 fills the gaps between consecutive 4a multiples.
    outputs = 4 * a * count
    assert bound >= 4 * a - 1
    assert joint > 2**192 and outputs > 2**160
    assert 4 * cut.pairs + 2 < 4 * GUARD * 5450
    assert 4 * count < 5450 * d * c
    assert 2 * (bound * c // (4 * a * width) + 1) <= cut.pairs * digit
    assert (2 * c + 1) * (2 * 10_800_829 + 1) < 2**192
    print("Pairs,C,d,a", cut.pairs, c, d, a, "bits joint/output", log2(joint), log2(outputs))


def distribute(cut, amount, maximum):
    assert amount % 2 == maximum % 2 == 0 and abs(amount) <= cut.pairs * maximum
    base, extra = divmod(amount // 2, cut.pairs)
    terms = [2 * base + 2] * extra + [2 * base] * (cut.pairs - extra)
    assert sum(terms) == amount and max(map(abs, terms)) <= maximum
    return terms


def shape(cut, p, a, v, w, slope):
    half = p.d // 2 - 1
    digit = p.radix // 2 - 2
    u = 2 * nearest(slope * p.radix, 4 * a * half)
    assert abs(2 * a * half * u - slope * p.radix) <= 2 * a * half
    assert abs(u) <= cut.pairs * digit and abs(v) <= cut.pairs * digit
    assert 0 <= w < 2 * half and not (u | v | w) & 1
    return u, [0, 2 * p.s * half * u, 2 * p.s * (half * v + w), 0, 0]


def polynomial(cut, p, a, v, w, slope, damage=False):
    u, expected = shape(cut, p, a, v, w, slope)
    digit = p.radix // 2 - 2
    high = (p.d // 2 - 1) * p.s
    z = {}
    for i, (x, y) in enumerate(zip(distribute(cut, v, digit), distribute(cut, u, digit), strict=True)):
        left = cut.stride * i + cut.offset
        z[left] = z[left + cut.stride // 2] = high
        z[cut.edge - left] = x
        z[cut.edge - 1 - left - cut.stride // 2] = y
    last = cut.pairs * cut.stride + cut.offset
    z[last] = p.s
    z[cut.edge - last + int(damage)] = w
    assert len(z) == 4 * cut.pairs + 2 and 2 * max(z) < N
    assert max(map(abs, z.values())) < p.radix // 2
    assert len(z) * max(map(abs, z.values())) ** 2 < GUARD * p.s * p.t

    # Compute the whole square, with polynomials in X^stride as coefficients.
    blocks = defaultdict(dict)
    for i, x in z.items():
        blocks[i % cut.stride][i // cut.stride] = x
    parts = {}
    for r, row in blocks.items():
        parts[r] = fmpz_poly([row.get(i, 0) for i in range(max(row) + 1)])
    result = defaultdict(fmpz_poly)
    for r, s in product(parts, repeat=2):
        shift, index = divmod(r + s, cut.stride)
        result[index] += (parts[r] * parts[s]).left_shift(shift)

    def coeff(i):
        return int(result[i % cut.stride][i // cut.stride])

    if damage:
        assert coeff(cut.edge + 1) != 0
        return
    assert set(result) == (
        {102, 103, 208, 253, 358, 359, 464, 508, 510} if cut.stride == 512 else {30, 31, 32, 158, 159}
    )
    assert [coeff(i) for i in range(cut.edge - 2, cut.edge + 3)] == expected
    assert all(coeff(4096 * r + c) == 0 for r in range(512) for c in range(cut.first, cut.first + 104))
    parity = {i for i, x in z.items() if x & 1}
    strip = {i: x for i, x in z.items() if cut.first <= i % 4096 < cut.first + 104}
    if cut.stride == 256:
        assert not strip
    return parity, strip


def replay(cut, p, a, v, w, slope, draw, stats):
    _, raw = shape(cut, p, a, v, w, slope)
    # Signed inverse representatives, at the real field scales. Every first
    # group word vanishes, and every diagonal input is zero.
    inverse = [[center(x * target * pow(den, -1, q), q) for q, den, target, _ in p.fields] for x in raw]
    assert all(not any(row[:5]) for row in inverse) and not any(x & 1 for x in raw)
    messages = [p.transport(row, 0, stats) for row in inverse]
    assert all(r == 0 for r, _, _ in messages)
    outputs = p.project(messages, raw, [draw] * 5, a, stats)
    digits, bits, image = p.emit(outputs, a, stats)
    assert outputs[2][3] == slope and outputs[4][3] == 0
    exact = a * (raw[2] // p.s) + slope
    assert digits[3] + p.radix * digits[4] == exact
    assert all(abs(x) <= p.radix for x in digits)
    # A six-word code for the zero strip only. Two signed outputs recover
    # all later digits because every subsequent projection has zero input.
    assert abs(digits[4]) <= 10_800_829
    code = (digits[4] + 10_800_829) * (2 * p.radix + 1) + digits[3] + p.radix
    assert 0 <= code < 2**192
    high, low = divmod(code, 2 * p.radix + 1)
    assert (low - p.radix, high - 10_800_829) == tuple(digits[3:])
    stats["rejected zero"] += exact != 0
    case = [a, draw, slope]
    for i, row in enumerate(inverse):
        case.extend(word % 2**32 for word in row)
        case.extend([outputs[i][3], bits[i]])
        case.extend(plane[i] for plane in image)
    case.append(int(exact != 0))
    return " ".join(map(str, case))


def compiled(cases):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        source = inputs()
        for name in (kernel.CARRY, kernel.PLAN):
            (folder / name).write_text(source[name])
        binary = folder / "sample"
        run(
            [
                "clang++",
                "-std=c++17",
                "-O2",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-fsanitize=undefined",
                "-fno-sanitize-recover=all",
                "-I",
                folder,
                Path(__file__).with_suffix(".cpp"),
                "-o",
                binary,
            ],
            check=True,
            timeout=30,
        )
        run(
            [binary], input="\n".join([str(len(cases)), *cases]) + "\n", text=True, check=True, timeout=15
        )


def audit():
    assert ctx.threads == 1
    p = plan()
    assert all(output_limit(q) < q for q, *_ in p.fields)
    assert p.s * p.t >= 5450 * p.radix**2
    stats, cases = Counter(), []
    for cut in CUTS:
        sample(p, cut, stats, cases)
    print(
        "Fourteen whole squares and four damaged supports. Nonzero received pairs",
        stats["rejected zero"],
        "of",
        len(cases),
    )
    compiled(cases)


def sample(p, cut, stats, cases):
    last = cut.pairs * cut.stride + cut.offset
    assert 2 * (cut.edge - cut.offset) < N and 2 * last < cut.edge - 2
    assert 2 * (cut.edge - last) > cut.edge + 2
    rng = Random(20261224 + cut.pairs)
    size = cut.pairs * (p.radix // 2 - 2)
    snapshot = polynomial(cut, p, 1, 0, 0, 0)
    for a in (1, 3):
        limits(cut, LOW, 344, a)
        limits(cut, p.radix, p.d, a)
        edge = a * ((p.d // 2 - 1) * cut.pairs - 1)
        for v, w, h in ((-size, 0, -edge), (size, 480, edge), (2, 478, -1)):
            assert polynomial(cut, p, a, v, w, h) == snapshot
        polynomial(cut, p, a, size, 480, edge, damage=True)
        for draw in (4, 32772, 65532):
            for v, w, h in product((-size, -2, 0, 2, size), (0, 2, 480), (-edge, -1, 0, 1, edge)):
                cases.append(replay(cut, p, a, v, w, h, draw, stats))
        for _ in range(256):
            v = 2 * rng.randint(-size // 2, size // 2)
            w = 2 * rng.randrange(241)
            h = rng.randint(-edge, edge)
            draw = 4 + 8 * rng.randrange(8192)
            cases.append(replay(cut, p, a, v, w, h, draw, stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable carry checks")
    audit()
