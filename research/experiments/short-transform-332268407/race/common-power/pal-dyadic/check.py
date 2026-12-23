"""Small controls for the dyadic palindrome projection, standard library."""

from math import isqrt
from pathlib import Path
import sys


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "transient"))
from check import divide, lambert, times, valuation, xor


def steps(v, n):
    if not n:
        yield v
        return
    a, b, c, d = v
    yield from steps((a+2*d, a-2*d, b, c), n-1)
    yield from steps((a-2*d, a+2*d, b, c), n-1)


def palindrome(v):
    a, b, c, d = v
    return ((a+b)**2 + 4*c*(a+b) - 4*c*c + 8*d*(a-b)) // 8


def weight(j):
    """Bits of (1+z)^j."""
    return sum(1 << r for r in range(j+1) if r & j == r)


def gamma_checks():
    D = 64
    w = [weight(j) for j in range(D)]
    character = {5*pow(25, i, 8*D) % (8*D): w[i] for i in range(D)}
    normalized = {}
    for h in range(2, 17):
        char = additive = 0
        for v in steps((1, 1, 1, 1), h):
            x = palindrome(v)
            char ^= character[x % (8*D)]
            additive ^= w[(x-5)//8 % D]
        assert valuation(char) == valuation(additive) == h
        normalized[h] = char >> h
        for a in range(7):
            d = 1 << a
            weights = xor(w[i] for i in range(d) if (char >> i) & 1)
            if h < d:
                assert weights.bit_count() >= 1 << h.bit_count()
            else:
                assert weights == 0
        if h <= 7:
            unrestricted = xor(character[a % (8*D)] if a % 8 == 5 else 0
                               for a, _, _, _ in steps((1, 1, 1, 1), 2*h))
            assert unrestricted == char
    return normalized


def theta_checks(k, width):
    D = 1 << k
    chi = {sign*pow(5, i, 4*D) % (4*D): weight(i)
           for i in range(D) for sign in [-1, 1]}

    def mul(a, b):
        return times(a, b, D)

    def quotient(a, b):
        assert b[0] == 1
        out = []
        for j, value in enumerate(a):
            out.append(value ^ xor(mul(out[j-i], b[i])
                                   for i in range(1, j+1) if b[i]))
        return out

    # Direct weighted triangular series for Psi and direct Lambert series for W.
    triangular = [0]*width
    for d in range(1, isqrt(8*width)+1, 2):
        triangular[d*d//8] = chi[d % (4*D)]
    psi = quotient(triangular, [a & 1 for a in triangular])
    lambert_sum = [0]*width
    for d in range(1, 2*width, 2):
        for j in range(d//2, width, d):
            lambert_sum[j] ^= chi[d % (4*D)]
    root = [0]*width
    for d in range(1, isqrt(2*width)+1, 2):
        root[d*d//2] = 1
    W = quotient(lambert_sum, root)
    ratio = quotient(psi, W)

    # Change coordinate from q to t=Delta(q) by triangular elimination.
    t = sum(1 << (d*d) for d in range(1, isqrt(width-1)+1, 2))
    power = 1
    for j in range(width):
        for i in range(j+1, width):
            if power >> i & 1:
                ratio[i] ^= ratio[j]
        power = times(power, t, width)
    assert ratio[0] == 1
    for j, coeff in enumerate(ratio):
        assert not coeff or 2*j <= valuation(coeff)**2

    # Reconstruct the weighted first-coordinate count directly at low heights.
    for h in range(2, 5):
        b = 1 << (2*h)
        expected = xor(chi[palindrome(v) % (4*D)] for v in steps((1, 1, 1, 1), h))
        actual = xor(psi[b-d*d] for d in range(1, isqrt(b)+1, 2))
        assert actual == expected


def eigenvalue(width):
    """Independent first unit from the Lambert matrix, modulo z^width."""
    _, R, _ = lambert(6)
    mask = (1 << width)-1
    matrix = [[((R[2*i-j] << j) >> (i+1)) & mask if j <= 2*i else 0
               for j in range(1, width+1)] for i in range(1, width+1)]

    def apply(v):
        return [xor(times(a, b, width) for a, b in zip(row, v)) for row in matrix]

    vector = [1] + [0]*(width-1)
    for _ in range(1 << (width-1).bit_length()):
        vector = apply(vector)
    image = apply(vector)
    beta = divide(image[0], vector[0], width)
    assert image == [times(beta, b, width) for b in vector]
    return beta


def large_table(normalized):
    b = 13
    d = 1 << 28
    h = d-b
    mask = (1 << b)-1
    beta = divide(normalized[b+3] & mask, normalized[b+2] & mask, b)
    assert beta == eigenvalue(b)
    for j in range(3, 16):
        error = normalized[j+1] ^ times(normalized[j], beta, b)
        assert error & ((1 << (j-2))-1) == 0

    # Frobenius gives beta^16 == 1 mod z^13.
    value = normalized[b+2] & mask
    for _ in range((h-b-2) % 16):
        value = times(value, beta, b)
    truth = xor(weight(16-b+j) for j in range(b) if value >> j & 1)
    residues = sorted(5*pow(25, i, 128) % 128 for i in range(16) if truth >> i & 1)
    print("h", h, "p", 2*h+3, "projection modulus", 8*d)
    print("beta", hex(beta), "normalized", hex(value), "table", hex(truth))
    print("odd classes iff X mod 128 in", residues)
    print("odd classes", len(residues)*(d//16))


if __name__ == "__main__":
    theta_checks(5, 512)
    large_table(gamma_checks())
