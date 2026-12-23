"""Signed native quartic squares with two half-length negative-twist packings."""

from collections import Counter
from math import gcd, prod
from random import Random

from flint import nmod_mat

import prime_norm_window_wheel_quarticprice as q
from prime_norm_window_wheel_nativefold import mul, power
from prime_norm_window_wheel_quarticnegfields import JOINT_ORDER, PRIMARY_ORDER, catalog


def conjugate(z, p):
    return z[0], -z[1] % p


def square(z, p):
    a, b = z
    return (a+b)*(a-b) % p, 2*a*b % p


def dft(data, root, p):
    """Small unnormalized oracle for the common transform blocks."""
    length = len(data)
    table = [power(root, j, p) for j in range(length)]
    return [q.old.dot((table[j*k % length] for j in range(length)), data, p)
            for k in range(length)]


def center(values, root, p, negative):
    if negative:
        return [square(z, p) for z in values]
    m = len(values)
    out = [None]*m
    a, b = values[0]
    cross = 2*a*b % p
    out[0] = ((a+b)**2-cross) % p, cross
    out[m//2] = square(values[m//2], p)
    for k in range(1, m//2):
        left = values[k]
        right = conjugate(values[m-k], p)
        difference = (left[0]-right[0], left[1]-right[1])
        x, y = power(root, k, p)
        coefficient = mul((1+x, y), (pow(4, -1, p), 0), p)
        delta = mul(coefficient, square(difference, p), p)
        a, b = square(left, p)
        out[k] = (a-delta[0]) % p, (b-delta[1]) % p
        a, b = square(right, p)
        out[m-k] = (a-delta[0]) % p, (delta[1]-b) % p
    return out


def mixed(data, eta, p, negative):
    """Radix three first, then three equal binary transforms."""
    m = len(data)
    r = m//3
    omega = power(eta, 4, p)
    ternary = power(omega, r, p)
    binary = power(omega, 3, p)
    # rho=eta^-3, rho^r=-i, rho^m=i. The cyclic control has rho=1.
    shift = -3 if negative else 0
    turns = [power(eta, (shift*r*j) % (4*m), p) for j in range(3)]
    table = [[power(eta, ((4*k+shift)*t) % (4*m), p) for t in range(r)] for k in range(3)]
    branches = [[] for _ in range(3)]
    for t in range(r):
        triple = [mul(data[t+j*r], turns[j], p) for j in range(3)]
        for k, z in enumerate(dft(triple, ternary, p)):
            branches[k].append(mul(z, table[k][t], p))
    spectrum = [None]*m
    for k, branch in enumerate(branches):
        spectrum[k::3] = dft(branch, binary, p)
    squared = center(spectrum, omega, p, negative)
    inverse = [dft(squared[k::3], conjugate(binary, p), p) for k in range(3)]
    out = [None]*m
    for t in range(r):
        triple = [mul(inverse[k][t], conjugate(table[k][t], p), p) for k in range(3)]
        for j, z in enumerate(dft(triple, conjugate(ternary, p), p)):
            out[t+j*r] = mul(z, conjugate(turns[j], p), p)
    return out


def binary_stage(data, rho, p, inverse):
    """One outer radix-two split of X^r=i around two ordinary transforms."""
    r = len(data)
    half = r//2
    sigma = power(rho, half, p)
    assert sigma[0] == sigma[1] and square(sigma, p) == (0, 1)
    phase = [[power(rho, (1+4*k)*s, p) for s in range(half)] for k in range(2)]
    root = power(rho, 8, p)
    result = [None]*r
    if inverse:
        branches = [dft(data[k::2], conjugate(root, p), p) for k in range(2)]
        for s in range(half):
            a, b = mul(branches[0][s], conjugate(phase[0][s], p), p)
            c, d = mul(branches[1][s], conjugate(phase[1][s], p), p)
            result[s] = (a+c) % p, (b+d) % p
            result[s+half] = mul((a-c, b-d), conjugate(sigma, p), p)
    else:
        branches = [[], []]
        for s in range(half):
            a, b = data[s]
            c, d = mul(data[s+half], sigma, p)
            branches[0].append(mul((a+c, b+d), phase[0][s], p))
            branches[1].append(mul((a-c, b-d), phase[1][s], p))
        for k, branch in enumerate(branches):
            result[k::2] = dft(branch, root, p)
    return result


def good_thomas(data, eta, p):
    """Independent orientation. Three length-r transforms in X^r=i."""
    m = len(data)
    r = m//3
    rho = power(eta, 3, p)
    assert power(rho, r, p) == (0, 1)
    ternary = power(eta, 4*r, p)
    branches = [[None]*r for _ in range(3)]
    for j, z in enumerate(data):
        # j mod 3 and j mod r uniquely identify this slot.
        turn = power((0, 1), j//r, p)
        branches[j%3][j%r] = mul(z, turn, p)
    branches = [binary_stage(branch, rho, p, False) for branch in branches]
    for t in range(r):
        spec = dft([branch[t] for branch in branches], ternary, p)
        values = dft([square(z, p) for z in spec], conjugate(ternary, p), p)
        for branch, z in zip(branches, values, strict=True):
            branch[t] = z
    branches = [binary_stage(branch, rho, p, True) for branch in branches]
    return [mul(branches[j%3][j%r], power((0, p-1), j//r, p), p) for j in range(m)]


def channel(digits, e, a, x, p, eta, negative, stats):
    n = len(digits)//4
    m = n//2
    y = x*pow(2, -a, p) % p
    sign = -1 if negative else 1
    assert pow(y, (p-1)//2, p) == sign % p
    real = pow(sign*y, pow(n, -1, (p-1)//2), p)
    assert pow(real, n, p) == sign*y % p
    weights = [pow(2, e[j], p)*pow(real, j, p) % p for j in range(n)]
    values = [sum(d*x**b for b, d in enumerate(digits[j::n]))*weights[j] % p for j in range(n)]
    if negative:
        packed = list(zip(values[:m], values[m:], strict=True))
        result = mixed(packed, eta, p, True)
        opposite = good_thomas([conjugate(z, p) for z in packed], eta, p)
        assert result == [conjugate(z, p) for z in opposite]
        assert result != opposite
        out = [z[0] for z in result]+[z[1] for z in result]
        stats["negative"] += 1
    else:
        packed = list(zip(values[::2], values[1::2], strict=True))
        result = mixed(packed, eta, p, False)
        out = [component for z in result for component in z]
        stats["cyclic"] += 1
    return [z*pow(m*x*x*w, -1, p) % p for z, w in zip(out, weights, strict=True)]


def check(fields, digits, n, a, v, t, negative, stats):
    e = [(a*j+n-1)//n for j in range(8*n)]
    raw = q.old.raw(digits, e)
    diagonal = [0]*(8*n)
    for j, d in enumerate(digits):
        if e[2*j] == 2*e[j]:
            diagonal[2*j] = d%2
    rows = [q.row(w, t, v) for w in q.IDENTITY]
    expected = [q.dot(row, raw[j::n]) for row in rows for j in range(n)]
    parity = [q.dot(row, diagonal[j::n])%2 for row in rows for j in range(n)]
    primes = []
    residues = []
    for p, base_roots in fields:
        primes.append(p)
        roots = [t*x % p for x in base_roots]
        assert all((x**4+t*x**3+v*x*x+1) % p == 0 for x in roots)
        eta = q.exact_root(p, 2*n, (2, 3))
        if power(eta, n//2, p) != (0, 1):
            eta = conjugate(eta, p)
        assert power(eta, n//2, p) == (0, 1)
        channels = [channel(digits, e, a, x, p, eta, negative, stats) for x in roots]
        vandermonde = nmod_mat([[x**j % p for j in range(4)] for x in roots], p)
        lifted = vandermonde.inv()*nmod_mat(channels, p)
        values = [int(z) for z in lifted.entries()]
        assert values == [z % p for z in expected]
        residues.append(values)
    assert max(map(abs, expected)) < prod(primes)
    recovered = q.lift(residues, primes, parity)
    assert recovered == expected
    length = 1 << a
    modulus = length**4+t*length**3+v*length**2+1
    source = sum(d << e[j] for j, d in enumerate(digits))
    result = sum(d << e[j] for j, d in enumerate(recovered))
    assert (length**2*result-source**2) % modulus == 0
    stats["squares"] += 1
    stats["signed coefficients"] += len(expected)


def replay(order):
    rng = Random(20261220431)
    stats = Counter()
    v = 5
    fields = catalog(order, (v,))
    for n in (12, 24, 48, 96):
        for a in (52*n+1, 53*n-2):
            digits = [rng.randrange(-(1 << 51), 1 << 51) for _ in range(4*n)]
            digits[0], digits[-1] = -(1 << 51), (1 << 51)-1
            for t in (-1, 1):
                check(fields[v, t], digits, n, a, v, t, True, stats)
                check(fields[v, -t], digits, n, a, v, t, False, stats)
    print("signed replay", dict(stats))


def rotation_cost(r, negative):
    """Count fourth- and eighth-root exceptions on the three middle diagonals."""
    m = 3*r
    slots = 0
    eighth = 0
    for branch in range(3):
        slope = 4*branch-(3 if negative else 0)
        # Denominator of the angle measured in quarter turns.
        period = m//gcd(m, slope)
        quarter_count = (r-1)//period+1
        slots += r-quarter_count
        if period%2 == 0:
            eighth += (r-1)//(period//2)+1-quarter_count
    return 3*slots-eighth


def costs():
    for r in (16, 32, 64, 128, 1 << 18):
        m = 3*r
        cyclic = rotation_cost(r, False)
        negative = rotation_cost(r, True)
        assert cyclic == 6*r-19 and negative == 9*r-10
        if r <= 128:
            for shift, count in ((0, cyclic), (-3, negative)):
                angles = [(4*j+shift)*t % m for j in range(3) for t in range(r)]
                assert count == sum(0 if z == 0 else 2 if 2*z == m else 3 for z in angles)
            for shift, count in ((0, 3*(r//2)-8), (1, 3*r-6)):
                angles = [(4*j+shift)*t % r for j in range(2) for t in range(r//2)]
                assert count == sum(0 if z == 0 else 2 if 2*z == r else 3 for z in angles)
    extra_products = 5*(m//2-1)-1
    extra_adds = 12*(m//2-1)-1
    difference = 2*(negative-cyclic)
    print("n, packed slots, cyclic and negative middle costs each direction", 2*m, m, cyclic, negative)
    print("cyclic postpass extra products, adds", extra_products, extra_adds)
    print("matched radix-three-first products and adds saved",
          extra_products-difference, extra_adds-difference)
    print("products and adds saved vs cyclic Good-Thomas with the same binary kernels",
          extra_products-2*negative, extra_adds-2*negative)
    # With Good-Thomas on both sides, split the first binary stage.
    # An eighth-root phase on half the inputs scales their existing weights.
    half = r//2
    delta = 6*((6*half-6)-(3*half-8))
    print("both Good-Thomas, first radix-two split, products and adds saved",
          extra_products-delta, extra_adds-delta-12*half)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    replay(PRIMARY_ORDER)
    replay(JOINT_ORDER)
    costs()
