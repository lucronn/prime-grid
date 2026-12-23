"""Sturm checks and a 2-adic moment certificate for the mod-32 pentagonal row."""

from math import gcd, isqrt

from quadratic_line_radius_strip_singular_hecke import divisor_mark


MODULUS = 4096
BOUND = 2048
WEIGHTS = (4, 8, 10, 8)
BASES = tuple(b for b in range(1, 128, 6) if b % 31)


def multiply(a, b):
    result = [0] * len(a)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:len(a)-i]):
                if y:
                    result[i+j] += x*y
    return result


def forms():
    """Signed Euler products times normalized level-one Eisenstein series."""
    size = 311
    euler = [1] + [0]*(size-1)
    for k in range(1, size//3 + 1):
        for i in range(size-1, 3*k-1, -1):
            euler[i] -= euler[i-3*k]
    for _ in range(3):
        euler = multiply(euler, euler)
    f = [0] + euler[:-1]
    others = []
    for power, scale in ((3, 240), (5, -504)):
        eisenstein = [1] + [0]*(size-1)
        for d in range(1, size//3 + 1):
            for i in range(3*d, size, 3*d):
                eisenstein[i] += scale*d**power
        others.append(multiply(f, eisenstein))
    return f, *others, multiply(f, f)


def hecke(series, k, m, r):
    return sum(d**(k-1)*series[m*r//(d*d)]
               for d in range(1, gcd(m, r)+1) if m % d == r % d == 0)


def sturm(data):
    for i, (series, k) in enumerate(zip(data, WEIGHTS)):
        table = []
        for m in (1, 2, 4, 5, 7, 8, 10, 31):
            image = [hecke(series, k, m, r) for r in range(1, k+1)]
            dest = i if m % 3 == 1 else (3 if i == 1 else 1 if i == 3 else None)
            if dest is None:
                assert not any(image)
                table.append(0)
            else:
                scalar = image[int(dest == 3)]
                assert image == [scalar*a for a in data[dest][1:k+1]]
                table.append(scalar)
        print("T_m scalars, form", i, table)
    return [series[31] for series in data[:3]]


def eigenpowers(t, k):
    """Coefficients of T_31^(r) with the prime-power Hecke recurrence."""
    prev, last = 0, 1
    q = pow(31, k-1, MODULUS)
    values = []
    for _ in range(BOUND):
        values.append(last)
        for _ in range(2):
            prev, last = last, (t*last-q*prev) % MODULUS
    assert (prev, last) == (0, 1)
    return values


def poly(c):
    return 16*c**3 - 360*c*c + 2598*c - 2450


def linear(c):
    return 210 - 21*c


def shifted(c, state):
    scale, f, g, h = state
    return poly(c*scale)*f, linear(c*scale)*g, 7*h


def certificate(left, right, j):
    """Four points on each odd residue modulo eight certify the cubic."""
    for c in range(1, 32, 2):
        a, b, h = (v-u for u, v in zip(shifted(c, left), shifted(c, right)))
        assert h % 14 == 0
        a -= poly(c)*(h//7)
        b -= linear(c)*(h//7)
        divisor = 8//gcd(c-1, 8)
        assert b % 32 == 0
        multiplier = 7*a + b*(12*c*c - 130*c + 125)
        assert divisor*(multiplier-256*j*(c-1)) % MODULUS == 0


def cubic(b, state, data):
    value = sum(x*series[b] for x, series in zip(shifted(b, state), data))
    assert value % 2048 == 0
    return (value // 2048) % 2


def periods(data, traces):
    powers = [eigenpowers(t, k) for t, k in zip(traces, WEIGHTS)]
    states = list(zip((pow(31, 2*j, MODULUS) for j in range(BOUND)), *powers))
    assert pow(31, 2*BOUND, MODULUS) == 1
    for j, state in enumerate(states):
        certificate(states[j-1], state, j)
    for b in BASES:
        for j in (1, 2):
            difference = cubic(b, states[j-1], data) ^ cubic(b, states[j], data)
            assert difference == j*((b-1)*data[0][b]//8) % 2
    assert cubic(7, states[0], data) != cubic(7, states[1], data)
    print("Certified height residues, interpolation points, sharp failure (j,b)",
          len(states), 16*len(states), (1, 7))
    return states


def rows(b, j, data, states):
    c = b*31**(2*j)
    full = {9: 0, 25: 0}
    primitive = {9: 0, 25: 0}
    correction = {9: 0, 25: 0}
    count = 0
    for w in range(1, isqrt(8*c) + 1, 2):
        r = w*w % 32
        if r not in full or w % 3 == 0:
            continue
        mark = divisor_mark(8*c-w*w)
        full[r] ^= mark
        if w % 31:
            primitive[r] ^= mark
        count += 1
    for x in range(1, isqrt(8*b)+1):
        r = x*x % 32
        rest = 8*b-x*x
        if r in correction and 31*isqrt(rest//31)**2 == rest:
            correction[r] ^= 1
    parent = (c-1)*states[j][1]*data[0][b]
    assert parent % 8 == 0
    assert full[9] ^ full[25] == (parent//8) % 2
    assert full[9] == cubic(b, states[j], data)
    return full, primitive, correction, count


def replay(data, states):
    total = raw_odd = misses = 0
    previous = {}
    for j, bases in enumerate((BASES, BASES, (1, 7, 13))):
        for b in bases:
            full, primitive, correction, count = rows(b, j, data, states)
            if j:
                for r in full:
                    assert primitive[r] == full[r] ^ previous[b][r] ^ correction[r]
                    assert full[r] ^ previous[b][r] == j*((b-1)*data[0][b]//8) % 2
                misses += primitive[9] != correction[9]
            previous[b] = full
            total += count
            raw_odd += full[9]
    print("Rows, labels, lost cubic bits at 11-bit precision, correction-only misses",
          2*len(BASES)+3, total, raw_odd, misses)


if __name__ == "__main__":
    coefficients = forms()
    eigenvalues = sturm(coefficients)
    heights = periods(coefficients, eigenvalues)
    replay(coefficients, heights)
