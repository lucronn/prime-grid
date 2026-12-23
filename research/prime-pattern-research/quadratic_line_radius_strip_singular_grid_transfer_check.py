"""Independent cubic transport and target controls using a 384-bit group ring."""

from math import isqrt


WIDTH = 128
BITS = 3*WIDTH
MASK = (1 << BITS)-1
L = 332_192_807
R = 1 << 28
M = R//WIDTH
D = 8*R


def step(a, b, c, sign):
    return 2*b, 3*c+sign*a, c-sign*a


def pair(point, first, last):
    return step(*step(*point, first), last)


def project(point):
    a, b, c = point
    inverse = pow(c, -1, 512)
    return a*inverse % 512, b*inverse % 512, 1


def directions():
    points = {(2, 3, 1)}
    for _ in range(12):
        new = {project(step(*point, sign)) for point in points for sign in (-1, 1)}
        if new == points:
            print("Stable projective directions", len(points))
            return sorted(points)
        points = new
    raise AssertionError("Projective directions did not stabilize")


def table():
    # At three a point is normalized by its unit a, with b a multiple of 3.
    # At two it is normalized by c. Keep the two multipliers in a single
    # cyclic ring via the CRT isomorphism C384 -> C128 x C3.
    points = directions()
    index = {point: i for i, point in enumerate(points)}
    exponent = {pow(9, i, 1024): i for i in range(WIDTH)}
    shift = {(j % WIDTH, pow(4, j, 9)): j for j in range(BITS)}
    rows = []
    for point in points:
        for c in range(3):
            for b in (0, 3, 6):
                row = []
                for first in (-1, 1):
                    for last in (-1, 1):
                        child = pair(point, first, last)
                        dyadic = exponent[child[2]**2 % 1024]
                        a1, b1, c1 = pair((1, b, c), first, last)
                        inv = pow(a1, -1, 9)
                        cubic = a1*a1*pow(16, -1, 9) % 9
                        target = 9*index[project(child)]+3*(c1*inv % 3)+(b1*inv % 9)//3
                        row.append((target, shift[dyadic, cubic]))
                rows.append(row)
    return rows


def rotate(value, shift):
    return ((value << shift) & MASK) ^ (value >> (BITS-shift))


def apply(rows, vector):
    result = []
    for row in rows:
        entry = 0
        for index, amount in row:
            entry ^= rotate(vector[index], amount)
        result.append(entry)
    return result


def multiply(a, b):
    # Carryless cyclic multiplication modulo Y^128 + 1.
    result = 0
    while b:
        bit = b & -b
        result ^= a << (bit.bit_length()-1)
        b -= bit
    return (result ^ (result >> WIDTH)) & ((1 << WIDTH)-1)


def component(value):
    # Read cubic coefficient 0. The dyadic exponent of bit j is j mod 128.
    return sum(((value >> j) & 1) << (j % WIDTH) for j in range(0, BITS, 3))


def unit():
    rows = table()
    # 1 + xi kills the trivial cubic component, leaving both other characters.
    vector = [(1+(1 << (2*WIDTH))) if (i//3 % 3 and i % 3) else 0
              for i in range(len(rows))]
    for _ in range(WIDTH):
        vector = apply(rows, vector)
    image = apply(rows, vector)
    pivot = next(i for i, value in enumerate(vector) if component(value).bit_count() % 2)
    start = component(vector[pivot])
    inverse = 1
    for _ in range(7):
        inverse = multiply(multiply(inverse, inverse), start)
    assert multiply(start, inverse) == 1
    beta = multiply(component(image[pivot]), inverse)
    offsets = [j for j in range(WIDTH) if beta >> j & 1]
    for value, expected in zip(vector, image):
        result = 0
        for j in offsets:
            result ^= rotate(value, 3*(pow(3, -1, WIDTH)*j % WIDTH))
        assert result == expected
    # Substitute Y=1+z by Horner evaluation.
    polynomial = 0
    for j in range(WIDTH-1, -1, -1):
        polynomial ^= (polynomial << 1) ^ ((beta >> j) & 1)
    print("Unit degrees", [j for j in range(WIDTH) if polynomial >> j & 1])
    print("All verified coordinates, shift indices", len(vector), offsets)
    assert len(offsets) == 17 and 0 in offsets and polynomial % 512 == 257
    return offsets


def prime(n):
    if n % 2 == 0:
        return n == 2
    return n > 1 and all(n % p for p in range(3, isqrt(n)+1, 2))


def search():
    lower = (2*L+4*M+4096)//59
    valid = []
    for q in range(lower+1, lower+100_001):
        if q % 24 != 7 and prime(q) and prime(59*q-4*M):
            valid.append(q)
            if len(valid) < 3:
                continue
            slack = 59*(2*valid[-3]-valid[-1])-4*M+2-2*L
            print("Grid attempts, triple, early and late slack", q-lower, valid[-3:],
                  slack, slack+4*M)
            if slack > 0:
                return valid[-3:]
    raise AssertionError("No eligible triple")


def lucas(w, height, power, modulus):
    # Direct quadratic-algebra powering with T^2 = w*T - 2^height.
    q = pow(2, height, modulus)
    a, b = 1, 0
    for bit in bin(power)[2:]:
        a, b = (a*a-q*b*b) % modulus, (2*a*b+w*b*b) % modulus
        if bit == "1":
            a, b = -q*b % modulus, (a+w*b) % modulus
    return (2*a+w*b) % modulus


def check_seeds():
    assert prime(59) and prime(61) and prime(535_103)
    mersenne = 2**61-1
    test = 4
    for _ in range(59):
        test = (test*test-2) % mersenne
    assert test == 0
    other = 2**61-(2**30+1)**2
    assert other % 535_103 == 0 and other % 535_103**2 and 535_103 % 24 == 23
    assert (2**30-1) % 3 == 0


def target(offsets, qs):
    check_seeds()
    # The inverse powers use a bit lift of the entire cyclic orbit at two.
    orbit = [1]
    step9 = pow(9, M, D)
    for _ in range(1, WIDTH):
        orbit.append(orbit[-1]*step9 % D)
    assert len(set(orbit)) == WIDTH and orbit[-1]*step9 % D == 1
    squares = [orbit[-offset] for offset in offsets]
    assert all(s % 16 == 1 for s in squares)
    assert all(s*orbit[j] % D == 1 for s, j in zip(squares, offsets))
    print("Earlier dyadic squares", squares)
    for q in qs:
        late = 59*q
        early = late-4*M
        assert (early-1)//2 >= R+2*31+6
        for n in (early, late):
            # Height-one core seven misses every selected dyadic cell.
            assert lucas(1, 1, n, 16)**2 % 16 == 9
        w = lucas(1, 59, q, 9*D)
        assert w*w % D == 1
        sign = 1 if w % 12 in (1, 11) else -1
        assert sign == (-1)**(q//4)
        normalized = w*w*pow(4, 1-(late-1)//2, 9) % 9
        before = normalized*pow(4, (early-1)//2-1, 9) % 9
        assert before == w*w*pow(4, M, 9) % 9
        # The q-lift remains an unresolved contribution at 59q.
        source = [i for i in range(36) if i % 2 and i % 3
                  and lucas(i, q, 59, 36)**2 % 9 == w*w % 9
                  and (lucas(i, q, 59, 36) % 12 in (1, 11)) == (sign == 1)]
        assert len(source) == 2
        print("q, early, late, sign, earlier/later mod 9, q-source mod 36",
              q, early, late, sign, before, w*w % 9, source)
    for gap in (4*M, 0):
        low, high = 59*qs[0]-gap, 59*qs[-1]-gap
        a = (high+8)//3
        assert high+2 < 3*a-3 and 2*low-high+2 > 2*L
        coarse, proof = ((low+2)//2-e-4 for e in (31, a))
        assert proof > 100_000_000 and proof > (qs[-1]+3)//2+2
        print("Height range, proof bits, cell and proof floors", low, high, a, coarse, proof)


if __name__ == "__main__":
    target(unit(), search())
