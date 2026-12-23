"""Finite checks of the proposed ternary trace identity, independent of the proof."""
from math import comb
from time import process_time

import numpy as np


def roots(q):
    return {x*x % q: x for x in range(1, q, 3)}


def sphere(h):
    """The original two choices, ignoring signs of x,z but retaining signed y."""
    w = 3**h
    q = 3*w
    root = roots(q)
    y, j = np.indices((w, w)).reshape(2, -1)
    z = 1+3*j
    x = np.array([root[r] for r in (8-3*y*y-z*z) % q])
    half = pow(2, -1, q)
    targets = []
    for s in (-1, 1):
        yy = (s*x-y)*half % w
        zz = -(x+3*s*y)*half % q
        assert np.all(zz % 3 == 1)
        targets.append(yy*w+(zz-1)//3)
    return targets, ((z*z % q)-1)//3


def direct(h):
    """All singleton tests to h=3, then deterministic linear combinations."""
    w = 3**h
    b = w//3
    (left, right), index = sphere(h)
    if h <= 3:
        masks = np.eye(w, dtype=np.int8)
    else:
        masks = np.random.default_rng(h).integers(0, 3, (w, 2), dtype=np.int8)
    values = masks[index]
    folded = -masks.reshape(3, b, -1).sum(axis=0) % 3
    expected = folded[index % b]
    for depth in range(1, 3*b+1):
        once = values[left]+values[right]
        values = (once[left]+once[right]-values) % 3
        if depth == 2*b:
            assert np.array_equal(values, expected)
    assert not values.any()
    return len(index), masks.shape[1]


def distribution(h):
    """Walk the dual row independently. The final rotation is in the xy plane."""
    w = 3**h
    q = 3*w
    b = w//3
    root = roots(q)
    u, y = np.indices((w, w)).reshape(2, -1)
    z = np.array([root[r] for r in (1-9*u*u-3*y*y) % q])
    half = pow(2, -1, q)
    r = (-(u+y)*half % w)*w + (3*u-y)*half % w
    s = u*w + (z-y)*half % w
    for p in (r, s):
        assert np.array_equal(p[p[p]], np.arange(w*w))
    law = np.zeros(w*w, np.int8)
    law[0] = 1
    for _ in range(b):
        law = (law+law[s]+law[s[s]]) % 3
        law = (law+law[r]+law[r[r]]) % 3
    # Raw translation variables. The three shifts by -b, 0, b all have
    # coefficient -1 in the predicted leading distribution.
    residual = law.reshape(w, w).astype(np.int32)
    residual[::b, 0] += 1
    table = np.array([[comb(j, i) % 3 for j in range(w)] for i in range(w)], np.int32)
    coeffs = (table @ residual @ table.T) % 3
    support = np.argwhere(coeffs)
    order = int(support.sum(axis=1).min())
    assert order >= 3*b+1
    return order


def main():
    start = process_time()
    print("h, b, states, masks, residual order in truncated dual ring")
    for h in range(1, 6):
        print(h, 3**(h-1), *direct(h), distribution(h))
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
