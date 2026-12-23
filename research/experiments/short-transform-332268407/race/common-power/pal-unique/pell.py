"""Enumerate prefixes with determinant odd part 1 via Pell and binary norms."""

from functools import cache
from itertools import product
from pathlib import Path
import json
import sys

from flint import fmpz

from selector import determinant, signs, state


def pell_coordinates(r):
    # p+q sqrt(2)=(sqrt(2))^e (1+sqrt(2))^n, up to overall sign.
    a, b = 1, 0
    for e in range(r+8):
        bound = (r+7-e)//2
        p, q = a, b
        for _ in range(bound):
            p, q = 2*q-p, p-q
        for _ in range(2*bound+1):
            if (p+q) % 4 == 0 and q % 4 == 0:
                yield p+q, q
                yield -p-q, -q
            p, q = p+2*q, p+q
        a, b = 2*b, a


def mul(z, w):
    # omega^2 = omega - 2.
    x, y = z
    a, b = w
    return x*a-2*y*b, x*b+y*a+y*b


def conjugate(z):
    return z[0]+z[1], -z[1]


def norm(z):
    x, y = z
    return x*x+x*y+2*y*y


@cache
def prime_generator(p):
    if p == 2:
        return 0, 1
    if p == 7:
        return -1, 2
    root = (1+int(fmpz(-7).sqrtmod(p))) * pow(2, -1, p) % p
    a, b = (p, 0), (-root, 1)
    while b != (0, 0):
        x, y = mul(a, conjugate(b))
        d = norm(b)
        j = (2*y+d)//(2*d)
        i = (2*x+y-j*d+d)//(2*d)
        term = mul((i, j), b)
        a, b = b, (a[0]-term[0], a[1]-term[1])
    assert norm(a) == p
    return a


@cache
def binary_norm(m):
    if m == 0:
        return [(0, 0)]
    factors = [(int(p), int(e)) for p, e in fmpz(m).factor()]
    assert m < 1 << 63 and all(fmpz(p).is_prime() for p, _ in factors)
    if any(p % 7 in (3, 5, 6) and e % 2 for p, e in factors):
        return []
    values = [(1, 0), (-1, 0)]
    for p, e in factors:
        if p % 7 in (3, 5, 6):
            choices = [(p**(e//2), 0)]
        else:
            pi = prime_generator(p)
            powers = [(1, 0)]
            for _ in range(e):
                powers.append(mul(powers[-1], pi))
            choices = [powers[-1]] if p == 7 else [
                mul(z, conjugate(w)) for z, w in zip(powers, reversed(powers))
            ]
        values = [mul(z, t) for z in values for t in choices]
    return values


def prefixes(r):
    values = set()
    examined = 0
    for u, w in pell_coordinates(r):
        residue = 49*(1 << (r+1))-7*(5*u*u+2*u*w+3*w*w)//4
        if residue < 0:
            continue
        examined += 1
        for x, y in binary_norm(residue):
            a, ra = divmod(x+5*u+w, 7)
            d, rd = divmod(y+(u+3*w)//2, 7)
            if ra or rd:
                continue
            c = u-a
            b = w+c-2*d
            sign = (-1)**r
            if any((t-sign) % 4 for t in (a, b, -c, d)):
                continue
            v = a, b, c, d
            assert determinant(v) == 1
            assert a*a+b*b+2*c*c+4*d*d == 1 << (r+3)
            assert v not in values
            values.add(v)
    return values, examined

def invert(v, r):
    a, b, c, d = v
    reversed_signs = []
    for j in range(r, 0, -1):
        s = 1 if j <= 2 else (-1)**(j-1)
        value = (a-b)//4
        orientation = 1 if (value-s) % 4 == 0 else -1
        reversed_signs.append(orientation)
        a, b, c, d = (a+b)//2, c, d, orientation*value
    assert (a, b, c, d) == (1, 1, 1, 1)
    word = tuple(reversed(reversed_signs))
    assert state(word) == v
    return word


def full_matrix(j, modulus):
    # Independent short matrix computation for a product of sampled primes.
    def multiply(left, right):
        columns = tuple(zip(*right))
        return tuple(tuple(sum(a*b for a, b in zip(row, column)) % modulus
                           for column in columns) for row in left)

    matrix = tuple(tuple(int(i == k) for k in range(4)) for i in range(4))
    single = ((1, 0, 0, 2), (1, 0, 0, -2), (0, 1, 0, 0), (0, 0, 1, 0))
    for bit in bin(j)[2:]:
        matrix = multiply(matrix, matrix)
        if bit == "1":
            matrix = multiply(single, matrix)
    return matrix


def main():
    from math import gcd, prod
    from selector import (BITS, LIMIT, SCALE, S, apply, coefficients, initial_indices,
                          inner, log2_ten, normalized_index, primes, scaled_matrix, sieve)

    small = {}
    for width in range(2, 13):
        found, _ = prefixes(width)
        brute = set()
        for word in product((-1, 1), repeat=width):
            v = state(word)
            if determinant(v) == 1:
                brute.add(v)
        assert found == brute
        small[str(width)] = len(found)

    r = 56
    h = 166096404
    p = 2*h+3
    lower, upper = log2_ten()
    assert 99999999*upper < 2*h-1 and 100000001*lower > p
    matrix = scaled_matrix(h-r)
    vectors, examined = prefixes(r)
    eligible = []
    for v in vectors:
        word = invert(v, r)
        x = normalized_index(matrix, v, r)
        if (abs(x)+(1 << (BITS-64))+1)**2 <= 3*SCALE*SCALE:
            eligible.append((signs(word), *initial_indices(v), x))
    eligible.sort()
    intervals = sorted(abs(row[-1]) for row in eligible)
    assert all(b-a > 1 << (BITS-62) for a, b in zip(intervals, intervals[1:]))

    trial = primes(LIMIT)
    winners, tested = sieve(eligible, h, r, trial)
    sample = trial[:128] + trial[128::367] + [trial[-1]]
    modulus = prod(sample)
    independent = full_matrix(h-r, modulus)
    weights = coefficients(h-r, modulus)
    selected = []
    for prefix, x0, x1, x2, approx in winners:
        v = state([1 if s == "+" else -1 for s in prefix])
        end = apply(independent, v)
        x = inner(S(end), end)*pow(8, -1, modulus) % modulus
        assert x == sum(a*b for a, b in zip((x0, x1, x2), weights)) % modulus
        assert gcd(pow(2, p, modulus)-x*x, modulus) == 1
        selected.append(dict(prefix=prefix, initial=[x0, x1, x2],
                             ratio=round(approx/SCALE, 12)))

    report = dict(small=small, r=r, h=h, p=p, suffix_plus=h-r,
                  signed_norm_inputs=examined, max_input_bits=(49 << (r+1)).bit_length(),
                  primitive=len(vectors), size_verified=len(eligible), digits=100000001,
                  trial_limit=LIMIT, trial_primes=len(trial), evaluated_primes=tested,
                  independent_sample=len(sample), selected=selected)
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as output:
            json.dump(report, output, indent=2)
            output.write("\n")
    assert report == json.loads(path.read_text())
    print(examined, len(vectors), len(eligible), len(selected), len(sample))


if __name__ == "__main__":
    main()
