"""Test the Frobenius and shifted determinant bounds for Jacobi sums."""

from collections import Counter
from math import gcd
from time import process_time

from jacobi import M, jacobi_sum, modular_rank, verify_product
from structure import primes_through


def multiply(f, g):
    d = len(f)
    out = [0] * (2*d)
    for i, x in enumerate(f):
        if x:
            for j, y in enumerate(g):
                out[i+j] += x*y
    return [x-y for x, y in zip(out[:d], out[d:])]


def norm(f):
    """Descend by X -> -X, keeping arbitrary precision integer coefficients."""
    while len(f) > 1:
        a, b = f[::2], f[1::2]
        a2, b2 = multiply(a, a), multiply(b, b)
        f = [a2[0] + b2[-1]] + [x-y for x, y in zip(a2[1:], b2)]
    return f[0]


def norm_control(f, p, h):
    d = len(f)
    tau = [(-x if j % 2 else x) for j, x in enumerate(f)]
    star = [f[0]] + [-x for x in f[:0:-1]]
    u = multiply(star, tau)
    w = multiply(multiply(u, u), u)
    for i, x in enumerate(u):
        j = 3*i % (2*d)
        w[j % d] -= (-x if j >= d else x) * p*p
    assert all(x % 3 == 0 for x in w)
    value = norm(w)
    if h == 0:
        assert u[0] % p == 0
        return
    assert 0 < value <= (2*p**3)**d
    assert value % (3**d * p**(3*d-4*h)) == 0
    assert 8 * p.bit_length() * h > d


def spectrum(f, p, omega):
    mask = 0
    for i in range(len(f)):
        x = pow(omega, 2*i + 1, p)
        value = 0
        for c in reversed(f):
            value = (x * value + c) % p
        if value == 0:
            mask |= 1 << i
    return mask


def rotate(mask, s, d):
    return (mask >> s) | ((mask & ((1 << s) - 1)) << (d-s))


def check_shifts(f, p, zero, h):
    d = len(f)
    ranks = {1 << j: modular_rank(f, 1 << j, p) for j in range(1, d.bit_length())}
    switches = zero & ~rotate(zero, d//2, d)
    assert switches.bit_count() == h
    for step in range(1, d):
        a = d // gcd(step, d)
        rank = ranks[a]
        variations = (zero ^ rotate(zero, step, d)).bit_count()
        starts = switches
        for j in range(1, rank):
            starts &= rotate(zero, j*step % d, d)
        assert h - (rank-1)*variations <= starts.bit_count() <= rank*(a-rank)


def controls(m, p):
    order = 1 << m
    d = order//2
    reference, g = jacobi_sum(p, d, primes_through(order))
    omega = pow(g, (p-1)//order, p)
    logs = [0] * p
    value = 1
    for j in range(p-1):
        logs[value] = j
        value = value * g % p
    counts = Counter()
    for c in range(order):
        f = [0] * d
        for t in range(2, p):
            j = (logs[t] + c*logs[1-t]) % order
            f[j % d] += -1 if j >= d else 1
        if c in (0, order-1):
            assert sum(x*x for x in f) == 1
            counts["degenerate"] += 1
            continue
        if c == d:
            assert f == reference
        alternating = verify_product(f, p)
        zero = spectrum(f, p, omega)
        predicted = sum(1 << i for i, j in enumerate(range(1, order, 2))
                        if j + (j*c % order) < order)
        assert zero == predicted and zero.bit_count() == d//2
        h = (zero & ~rotate(zero, d//2, d)).bit_count()
        assert bool(h) == (gcd(alternating, p) == 1)
        norm_control(f, p, h)
        check_shifts(f, p, zero, h)
        counts["valid" if h else "gcd_failed"] += 1
        counts["shift_checks"] += d-1
    return counts


def target():
    slopes = 1_000_000
    bits = 2*M
    scale = (M-2)//(slopes+1)
    support_scale = (M-2)//slopes
    rank_divisor = 8*bits*(slopes+1)
    assert 1 + scale*slopes + scale <= M-1
    assert 1 << scale > (1 << 114) * rank_divisor
    assert 1 << support_scale > (1 << 146) * slopes
    assert 320_000_000_000 * 8 * 86400 * 366 < 1 << 67
    print("Slopes, scale bits, rank divisor:", slopes, scale, rank_divisor)


if __name__ == "__main__":
    start = process_time()
    totals = Counter()
    for m, p in ((5, 673), (6, 2113), (7, 9601)):
        totals.update(controls(m, p))
    print("All two-character controls:", dict(totals))
    target()
    print("CPU seconds:", process_time() - start)
