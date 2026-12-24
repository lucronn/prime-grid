"""Local projection collisions for the cubic carry, using only integer arithmetic."""

from collections import defaultdict
from fractions import Fraction
from math import prod

from structure import progression_primes, strong_prime_check


N = 1 << 21
L = N // 8
TARGET = 4 * L
RADIUS = L - 3 * 464 - 1
DRAW = 8192
CAP = 1_103_626_241
LOW = 482742260268369167531433449238149766900520433211
SMALL = (270532609, 274726913, 447741953, 463470593, 469762049, 576716801)
T = prod(SMALL[:5])
TAIL = Fraction(15 * N, 2 * (LOW - 1))
QUARTER = Fraction(4097, 2 * DRAW)

# Each tuple is a factor 1 + sum(sign(i) X^abs(i)). They correspond
# in order to fixed fields 3 through 6 and the last added small field.
CASES = {
    484: (535255573885629324128182618837934620010063331812, (
        (8, -30, 31, -45, 47, 64),
        (-31, -37, 39, -45, 57, -68),
        (-20, 29, -41, 45, 67, -75),
        (-12, -29, 44, 45, 83, 84),
        (-10, -24, 32, 45, -56, -60),
    )),
    538: (574094988618953658392043778029369607617131840026, (
        (5, -21, -38, -45, -60, -79),
        (14, 17, 37, -45, -63, -80),
        (12, -40, 41, -46, -50, -80),
        (17, -36, -40, 54, 62, 68),
        (-23, -33, 40, -46, 52, 59),
    )),
}


def bounds():
    assert 8 * 2**155 < LOW and 15 * 31 == 465
    assert (3 * 465)**2 * 2 < 15 * N * 8**3
    assert TAIL < Fraction(1, 2**120)
    assert 6 * Fraction(2**155, LOW) < Fraction(568, 1000)
    assert 6 * Fraction(CAP**5, LOW) < Fraction(21, 1000)
    assert Fraction(CAP**5, LOW - 1) < Fraction(28, DRAW)
    assert Fraction(1, LOW) < Fraction(1, 2**20)
    assert Fraction(55682, 10**9) < Fraction(1, 2 * DRAW) - Fraction(1, 2**20)
    floor = Fraction(DRAW - 56, DRAW)**1395 / 4
    assert floor > Fraction(17467, 10**9)
    print("Window radius, local failure floor", RADIUS, float(floor))

    # Delete the most expensive pass in each compiled arm, with free carry.
    for visits, forward in ((243970048, 745), (244514816, 764)):
        saving = (forward + 836 + 2260) * 4096
        assert visits - saving > 217744615
        print("Transform visits deleting one or two passes", visits - saving, visits - 2 * saving)


def multiply(left, right):
    out = defaultdict(int)
    for i, a in left.items():
        for j, b in right.items():
            out[i + j] += a * b
    return {i: a for i, a in out.items() if a}


def polynomial(base, fields, factors):
    f = {0: 1}
    for q, indices in zip(fields, factors, strict=True):
        part = {0: 1, **{abs(i): (1 if i > 0 else -1) for i in indices}}
        assert len(part) == 7 and sum(v * pow(base, i, q) for i, v in part.items()) % q == 0
        f = multiply(f, part)
    assert f[0] == 1 and max(f) <= 464
    return f


def packed_cube(f):
    """Independent signed radix evaluation. The coefficient bound excludes carries."""
    assert sum(map(abs, f.values()))**3 < 2**63
    value = sum(a << (64 * i) for i, a in f.items())**3
    result = {}
    for i in range(3 * max(f) + 1):
        digit = (value + 2**63) % 2**64 - 2**63
        if digit:
            result[i] = digit
        value = (value - digit) >> 64
    assert value == 0
    return result


def packet_check(x, f, u, v, w):
    raw = multiply(multiply(x, x), x)
    assert N < max(raw) < 2 * N
    cube = defaultdict(int)
    for i, a in raw.items():
        cube[i % N] += -a if i >= N else a
    weights = (u**3, 3*u*u*v - w**3, 3*u*v*v, v**3 + 3*u*u*w,
               6*u*v*w, 3*v*v*w, 3*u*w*w, 3*v*w*w)
    shape = packed_cube(f)
    expected = {j * L + i: weight * a for j, weight in enumerate(weights)
                for i, a in shape.items()}
    assert cube == expected
    assert raw[L] + raw[N + L] != cube[L]
    assert cube[TARGET] == 6*u*v*w
    assert all(i not in cube for i in range(TARGET - 4, TARGET))
    return dict(cube)


def in_window(i):
    return abs(i - TARGET) <= RADIUS


def centered_cofactor(cube, base, q, cofactor):
    """Solve backwards on the occupied packets, then check the entire sparse identity."""
    solution = {}
    degree = max(cube) % L
    for start in range(N - L, -1, -L):
        for i in range(start + degree, start - 1, -1):
            y = (base * solution.get(i, 0) - cube.get(i, 0)) % q
            if y:
                solution[(i - 1) % N] = y if i else -y
    scale = pow(cofactor, -1, q)
    u = {i: (y * scale + q // 2) % q - q // 2 for i, y in solution.items()}
    assert all(abs(y) <= q // 2 for y in u.values())
    assert all(not in_window(i) for i in u)
    image = defaultdict(int)
    for i, word in u.items():
        image[i] += base * word
        image[(i + 1) % N] += word if i == N - 1 else -word
    for i in image.keys() | cube.keys():
        assert (cofactor * image[i] - cube.get(i, 0)) % q == 0
    return u


def inverse_target(cube, base, q):
    """Take the target row of the full geometric inverse, including negative wrap."""
    value = 0
    for i, a in cube.items():
        power = N - 1 - ((TARGET - i) % N)
        value += (a if i <= TARGET else -a) * pow(base, power, q)
    return value * pow(pow(base, N, q) + 1, -1, q) % q


def carry_check(base, output_product, sign, expected_floor):
    # k is zero locally. Include the worst omitted tail at both positions.
    shift = sign * Fraction(6 * output_product, base)
    assert TAIL < QUARTER < 1 - TAIL
    assert expected_floor + TAIL < QUARTER + shift < expected_floor + 1 - TAIL
    return sign * 6 * output_product - base * expected_floor


def replay(d, base, factors, primes, wide):
    rotations = tuple(q for q in primes[6:] if base % q == 0)
    assert len(rotations) == 5 and d * prod(rotations) == base >= LOW
    others = primes[2:6] + (SMALL[-1],)
    fields = rotations + others
    s = prod(fields)
    bank = sorted(fields + SMALL[:5])
    assert len(set(bank)) == 15 and max(bank) <= CAP
    assert all(strong_prime_check(q) and pow(base, N, q) != q - 1 for q in bank)
    assert all(base % q for q in others)
    parts = tuple(prod(bank[i::3]) for i in range(3))
    assert prod(parts) == s * T
    f = polynomial(base, others, factors)
    x = {j * L + i: part * a for j, part in zip((0, 1, 3), parts, strict=True)
         for i, a in f.items()}
    assert all(not in_window(i) and 8 * abs(a) < base for i, a in x.items())
    assert len(x) <= 1395
    risk = Fraction(1, 4)
    for a in x.values():
        excluded = 1 + DRAW * (abs(a) + 1) // base
        assert 0 < 2 * excluded < DRAW
        risk *= Fraction(DRAW - 2 * excluded, DRAW)
    assert risk > Fraction(1, 1000)

    cube = packet_check(x, f, *parts)
    assert all(a % (3 * s * T) == 0 for i, a in cube.items() if in_window(i))
    assert 2 * max(map(abs, cube.values())) <= 15 * N * base**3
    k = defaultdict(int)
    for q in fields:
        assert inverse_target(cube, base, q) == 0
        for i, word in centered_cofactor(cube, base, q, s // q).items():
            k[i] += (s // q) * word
    for i in (TARGET - 1, TARGET):
        assert k[i] == k[i - 1] == 0
        assert cube.get(i, 0) == (6 * s * T if i == TARGET else 0)
    for sign in (-1, 1):
        assert carry_check(base, T, sign, 0) == sign * 6 * T
        h = -1 if sign < 0 else 0
        assert carry_check(base, wide, sign, h) == sign * 6 * wide - base * h
    assert base != 12 * wide

    damaged = dict(f)
    damaged[0] += 1
    shape = packed_cube(damaged)
    faulty = {j * L + i: cube[j * L] * a for j in range(8) for i, a in shape.items()}
    assert faulty[TARGET] == 8 * cube[TARGET]
    assert all(inverse_target(faulty, base, q) != 0 for q in others)
    print(d, "degree, terms, max coefficient, cube support, failure floor, wide 6T/B",
          max(f), len(f), max(map(abs, f.values())), len(cube), float(risk), 6 * wide / base)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    bounds()
    bank = tuple(q for q in reversed(progression_primes(N // 4, CAP)) if q >= 810024961)
    assert len(bank) == 64
    widest = prod(progression_primes(N // 4, 2**31 - 1)[-5:])
    for multiplier, (radix, factors) in CASES.items():
        replay(multiplier, radix, factors, bank, widest)
