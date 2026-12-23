"""Bound centered parity pairs at every node, including both inverse child orders."""

import numpy as np

from gfn_discovery_direct_short import nonsquare
from gfn_discovery_parity_check import output_limit
from gfn_discovery_parity_grid import PRIMES
from gfn_half_fold_check import K, LIMIT, R


def folded(q):
    # The full signed input range, including exact half ties rounded upward.
    radius = 0
    for d in range(-2, 3):
        start = max(-LIMIT, d*K-K//2)
        stop = min(LIMIT-1, d*K+K//2-1)
        radius = max(radius, abs(start-d*q), abs(stop-d*q))
    return radius


def roots(q):
    """Heap order. Mirror followed by negation gives the reciprocal."""
    powers = np.ones(1 << 17, dtype=np.int64)
    for depth in range(17):
        n = 1 << depth
        step = pow(nonsquare(q), (q-1)//(4*n), q)
        powers[n:2*n] = (powers[:n]*step) % q
    rem = (powers*R) % q
    return np.minimum(rem, q-rem)


def trace(q, exact, *, ordinary_only=False):
    h = q//2
    plain = folded(q)
    errors = roots(q) if exact else None

    def product(depth, bound, inverse):
        if exact:
            n = 1 << depth
            row = errors[n:2*n]
            g = np.arange(n)
            reciprocal = (g&1)==0 if inverse else (g&2)!=0
            if ordinary_only and not inverse:
                reciprocal = False
            residual = np.where(reciprocal, row[::-1], row)
        else:
            residual = h
        return (q*LIMIT+bound*residual)//R

    forward = q
    front = []
    for depth in range(17):
        arm = plain if depth&1 else forward
        forward = arm+product(depth, forward, False)
        front.append(int(np.max(forward)))
        if exact:
            forward = np.repeat(forward, 2)
    # For the terminal decoder, both encodings have error <= 3/4
    # for any signed operand. Both decoded octets are centered.
    assert 3*q < R

    pad = max(q-K, 2*(K-q))
    incoming = q+2*max(pad, (q+3)//4)
    back = []
    for depth in reversed(range(17)):
        back.append(int(np.max(incoming)))
        leaf = incoming if depth&1 else plain
        weighted = product(depth, incoming, True)
        if depth == 0:
            break
        if exact:
            left, right = weighted[::2], weighted[1::2]
            if depth&1:
                incoming = np.maximum(leaf[::2]+right, leaf[1::2]+left)
            else:
                incoming = plain+np.maximum(left, right)
        else:
            incoming = leaf+weighted
    return max(front), max(back), max(plain, int(np.max(weighted)))


def check():
    assert len(PRIMES) == 64
    cases = []
    for q in PRIMES:
        generic = trace(q, False)
        actual = trace(q, True)
        cap = output_limit(q)
        assert all(v <= u for v, u in zip(actual, generic, strict=True))
        if max(generic[:2]) >= LIMIT or generic[2] > cap:
            print("Generic miss q, generic, actual, carry cap", q, generic, actual, cap)
        cases.append((*actual, cap-actual[2], q))
    print("Max forward, inverse, carry", [max((row[i], row[-1]) for row in cases) for i in range(3)])
    print("Smallest carry margin and field", min((row[3], row[-1]) for row in cases))
    assert all(max(f, b) < LIMIT and margin >= 0 for f, b, _, margin, _ in cases)
    q = max(PRIMES)
    invalid = trace(q, True, ordinary_only=True)
    assert invalid[0] >= LIMIT
    # Interval witness for a stale subtraction at the second inverse join.
    # The d=16 right child has ordinary orientation and takes a-b.
    u = pow(nonsquare(q), (q-1)//(4 << 16), q)
    w = pow(u, (1 << 16)+1, q)
    t = (R*w+q//2)//q
    assert (w, t) == (163836457, 637600121)
    x, y = 566755329-q, 735092597
    plain = x-q*((x+K//2)//K)
    product = y*w-q*((y*t+LIMIT)//R)
    assert -LIMIT <= plain+product < LIMIT and plain+product-q < -LIMIT
    print("All ordinary forward cap, stale subtraction", invalid[0], plain+product-q)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable bound checks")
    check()
