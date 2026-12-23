"""Check the two-sparse terminal circuit by expanding each quadratic coefficient.

For every input index i, the polar map at X^i is multiplication by 2 X^i,
invertible modulo X^16-T. Thus 16 independent product outputs must touch i.
At least one has i in both forms to supply the diagonal. This costs at
least 17 incidences for each input, so 16*17/4 = 68 products are necessary.
"""

from collections import Counter, defaultdict
from itertools import combinations, count, product
from math import isqrt
from random import Random

from gfn_family_octet_check import ORDER, square_root


def circuit(q, nonsquare, w, u):
    twist = w*w % q
    alpha = -twist * pow(u, -2, q) % q
    beta = -u*u % q
    ratio = w * pow(u, -1, q) % q
    reciprocal = pow(w, -1, q)
    half = pow(2*w, -1, q)
    gates = []
    # A form (i, j, t) represents x_i + t*x_j with i < j.
    for i in range(4):
        a, b, c, d = range(i, 16, 4)
        for left, right, constant in ((a, c, alpha), (b, d, beta)):
            disc = (constant**2 - twist) % q
            root = square_root(disc, q, nonsquare) if disc else 0
            gates.append(((left, right, (constant + root) % q),
                          (left, right, (constant - root) % q)))
        gates.append(((a, b, u), (c, d, u)))
        gates.append(((a, c, w), (b, d, w)))
        gates.append(((a, d, u*w % q), (b, c, ratio)))
    for i, j in combinations(range(4), 2):
        for v in (w, q-w):
            left = [(i, i+8, v), (i+4, i+12, v)]
            right = [(j, j+8, v), (j+4, j+12, v)]
            gates.extend(product(left, right))

    def decode(values):
        # Accumulate into the ordinary degree-18 polynomial first. On each
        # cross term the square's factor two cancels the inverse CRT half.
        coefficients = [0] * 19
        entries = iter(values)
        for i in range(0, 8, 2):
            g0, g1, p0, p1, p2 = (next(entries) for _ in range(5))
            middle = (p1 - p2 + ratio*p0) * half % q
            low = p0 - u*middle
            coefficients[i] += g0 - 2*alpha*low
            coefficients[i+4] += 2*(p1 - w*middle)
            coefficients[i+8] += g1 + 2*low
            coefficients[i+12] += 2*middle
        for i, j in combinations(range(4), 2):
            for v, inverse in ((w, reciprocal), (-w, -reciprocal)):
                ac, ad, bc, bd = (next(entries) for _ in range(4))
                even, odd = ac + v*bd, ad + bc
                coefficients[i+j] += even
                coefficients[i+j+4] += odd
                coefficients[i+j+8] += inverse*even
                coefficients[i+j+12] += inverse*odd
        assert next(entries, None) is None
        for i in range(3):
            coefficients[i] += twist * coefficients[16+i]
        return [value % q for value in coefficients[:16]]

    return gates, decode


def check_coefficients(q, twist, gates, decode, repeated):
    assert len(gates) == 68
    forms = {form for pair in gates for form in pair}
    assert all(0 <= i < j < 16 and 0 < t < q for i, j, t in forms)
    assert len(forms) == (32 if repeated else 48)
    assert sum(left == right for left, right in gates) == (8 if repeated else 0)
    touch = [set() for _ in range(16)]
    incidence = Counter()
    coefficients = defaultdict(lambda: [0]*68)
    for index, ((a, b, t), (c, d, s)) in enumerate(gates):
        incidence.update((a, b, c, d))
        for i in (a, b, c, d):
            touch[i].add(index)
        for i, x in ((a, 1), (b, t)):
            for j, y in ((c, 1), (d, s)):
                coefficients[min(i, j), max(i, j)][index] += x*y
    assert all(incidence[i] == 17 and len(touch[i]) == 16 for i in range(16))
    assert len(coefficients) == 136
    images = [set() for _ in range(16)]
    for (i, j), values in coefficients.items():
        expected = [0]*16
        slot = (i+j) % 16
        expected[slot] = (1 if i == j else 2) * (twist if i+j >= 16 else 1) % q
        assert decode(values) == expected
        # Polarization doubles diagonal values. Each row of the polar map
        # hits all sixteen different output coordinates with nonzero weight.
        assert expected[slot] != 0
        images[i].add(slot)
        images[j].add(slot)
    assert all(len(image) == 16 for image in images)


def direct(f, twist, q):
    result = [0]*16
    for i, a in enumerate(f):
        for j, b in enumerate(f):
            result[(i+j) % 16] += a*b*(twist if i+j >= 16 else 1)
    return [a % q for a in result]


def replay(q, g, r, w, gates, decode, rng, totals):
    # w=g^(r+8j), so w² changes by (g^j)^16. Scale X by g^j.
    for j in (0, 1, ORDER//8 - 1):
        scale = pow(g, j, q)
        twist = pow(g, 2*(r+8*j), q)
        assert pow(scale, 16, q)*w*w % q == twist
        f = [rng.randrange(1, q) for _ in range(16)]
        x = [v*pow(scale, i, q) % q for i, v in enumerate(f)]
        values = [(x[a]+t*x[b])*(x[c]+s*x[d]) % q
                  for (a, b, t), (c, d, s) in gates]
        output = decode(values)
        actual = [v*pow(scale, -i, q) % q for i, v in enumerate(output)]
        assert actual == direct(f, twist, q)
        assert actual != direct(f, -twist, q)
        totals["dense squares and wrong-twist controls"] += 1
        if j == 1:
            for i in range(68):
                values[i] += 1
                assert decode(values) != output
                values[i] -= 1
                totals["detected product faults"] += 1


def main():
    primes = [q for q in range(810_024_961, 1_103_626_242, ORDER)
              if all(q % a for a in range(3, isqrt(q)+1, 2))]
    assert len(primes) == 64
    rng = Random(2026122368)
    totals = Counter()
    largest = 0
    for q in primes:
        nonsquare = next(a for a in count(2) if pow(a, (q-1)//2, q) == q-1)
        g = pow(nonsquare, (q-1)//ORDER, q)
        assert pow(g, ORDER//2, q) == q-1
        for r in (1, 3, 5, 7):
            w = pow(g, r, q)
            twist = w*w % q
            u = next(t for t in count(1) if pow(t**4 - twist, (q-1)//2, q) == 1)
            largest = max(largest, u)
            cases = {"nonzero": u}
            for label, rhs in (("zero plus", w), ("zero minus", q-w)):
                if pow(rhs, (q-1)//2, q) == 1:
                    cases[label] = square_root(rhs, q, nonsquare)
            assert len(cases) == (3 if (q-1) % (2*ORDER) == 0 else 1)
            for label, value in cases.items():
                repeated = label != "nonzero"
                assert (pow(value, 4, q) == twist) == repeated
                gates, decode = circuit(q, nonsquare, w, value)
                check_coefficients(q, twist, gates, decode, repeated)
                replay(q, g, r, w, gates, decode, rng, totals)
                totals[label] += 1
                totals["quadratic coefficients"] += 136
                totals["full-rank polar projections"] += 16
    print("Fields, maximum first nonzero parameter", len(primes), largest)
    print("Physical w and distinct twists", len(primes)*ORDER//2, len(primes)*ORDER//4)
    for name, value in totals.items():
        print(name, value)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
