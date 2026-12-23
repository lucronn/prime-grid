"""Signed terminal quotient by C-X. Run without -O to check all controls."""

from random import Random

from gfn_skip_layers import FIELDS, K, ORDER, R, half, layers
from gfn_skip_middle_cut import octet, root, split, times
from gfn_skip_slope import RADICES


MODULI = FIELDS[:6]
LIMIT = R//2
PREFIX = K//2+2*(max(MODULI)-K)
INPUT = LIMIT-1-PREFIX


def wide_fold(x, q):
    """Use the signed wide product, including the tie at -K/2."""
    assert -LIMIT <= x < LIMIT
    d = (4*x+LIMIT)//R
    y = half.signed(x-d*q)
    assert y == x-d*q and abs(y) <= PREFIX
    return y


def ranges():
    caps = []
    for q in MODULI:
        assert K < q and (q-1) % ORDER == 0 and (q-1) % (8*ORDER)
        assert all(c % q for c in RADICES.values())
        pre = layers(q, False)[-1]
        folded = half.folded_bound(pre, q)
        raw = max(half.raw_bounds(q, folded, 0xff))
        weighted = (LIMIT*q+raw*(q//2))//R
        assert max(raw, weighted) <= INPUT
        h = K//2+2*(q-K)
        for d in range(-2, 3):
            lo = max(-LIMIT, d*K-K//2)
            hi = min(LIMIT-1, d*K+K//2-1)
            for x in (lo, hi):
                assert wide_fold(x, q) == x-d*q and abs(x-d*q) <= h
        correction = (LIMIT*q+h*(q//2))//R
        assert max(raw+h, 2*correction, 3*h) < LIMIT
        assert q-K < q//4 and max(layers(q, True)) < LIMIT
        caps.append((pre, folded, raw, weighted, h, raw+h, correction, 2*correction, 3*h))
    print("Input, folded, raw, weighted, prefix, prefix input, d, d pair, join",
          *map(max, zip(*caps, strict=True)))
    x = K+K//2
    for q in MODULI:
        bad = half.signed(x-q*(half.signed(x+K//2) >> 30))
        assert bad % q != wide_fold(x, q) % q
    print("Uniform raw allowance, narrow shift failures", INPUT, len(MODULI))


def prefixes(raw, t, c, q):
    """Input u_i = C^i c_i, and t is the original signed octet root."""
    p = []
    total = 0
    for u in raw:
        assert abs(u) <= INPUT
        total = wide_fold(total+u, q)
        p.append(total)
    factor = t*pow(pow(c, 8, q)-t, -1, q) % q
    return p, times(total, factor, q, True)


def terminal(left, right, w, c, q, preweighted, fault=None):
    """Return signed depth-17 words, still scaled by C^(1+i), for nonzero C."""
    assert c % q
    adjusted = w
    if preweighted and fault != "root":
        adjusted = w*pow(c, -8, q) % q
    pair = []
    for values, sign in ((left, 1), (right, -1)):
        raw = octet(values, sign, adjusted, q, False)
        if not preweighted:
            for i in range(1, 8):
                raw[i] = times(raw[i], pow(c, i, q), q, True)
        t = w if fault == "sign" else sign*w
        pair.append(prefixes(raw, t, c, q))
    (a, da), (b, db) = pair
    common = wide_fold(da+db, q)
    difference = wide_fold(da-db, q)
    plain, weighted = [], []
    inv = pow(w, -1, q)
    for x, y in zip(a, b, strict=True):
        total, delta = x+y+common, x-y+difference
        assert max(abs(total), abs(delta)) < LIMIT
        plain.append(total-q*(total//K))
        weighted.append(times(delta, inv, q, False))
    bound = (q+3)//4
    assert all(-bound <= x <= q+bound for x in plain+weighted)
    return plain+weighted


def reference(values, t, c, q):
    """Literal convolution and the descending equation for (C-X) z = values²/R."""
    raw = [0]*8
    for i, a in enumerate(values):
        for j, b in enumerate(values):
            raw[(i+j) % 8] += a*b*(t if i+j >= 8 else 1)
    inverse = pow(R, -1, q)
    raw = [x*inverse % q for x in raw]
    z = [0]*8
    z[7] = sum(x*c**i for i, x in enumerate(raw))*pow(c**8-t, -1, q) % q
    for i in range(7, 0, -1):
        z[i-1] = (c*z[i]-raw[i]) % q
    assert (c*z[0]-t*z[7]) % q == raw[0]
    if c == 0:
        fallback = [-x for x in raw[1:]]+[-raw[0]*pow(t, -1, q)]
        assert [x % q for x in fallback] == z
    return z


def replay():
    rng = Random(822119)
    pairs = zero = 0
    for q in MODULI:
        magnitude = layers(q, False)[-1]
        omega = root(q, ORDER)
        for index in half.INDICES:
            exponent = 1+2*int(f"{index:017b}"[::-1], 2)
            w = pow(omega, exponent, q)
            for values in half.samples(magnitude, q, rng):
                for sign, start in ((1, 0), (-1, 8)):
                    reference(values[start:start+8], sign*w, 0, q)
                    zero += 1
                for radix in RADICES.values():
                    c = radix % q
                    a = reference(values[:8], w, c, q)
                    b = reference(values[8:], -w, c, q)
                    expected = [(x+y)*pow(c, i+1, q) % q
                                for i, (x, y) in enumerate(zip(a, b, strict=True))]
                    expected.extend((x-y)*pow(c, i+1, q)*pow(w, -1, q) % q
                                    for i, (x, y) in enumerate(zip(a, b, strict=True)))
                    for preweighted in (False, True):
                        inputs = values
                        if preweighted:
                            inputs = [times(x, pow(c, i % 8, q), q, True)
                                      for i, x in enumerate(values)]
                        result = terminal(inputs[:8], inputs[8:], w, c, q, preweighted)
                        assert [v % q for v in result] == expected
                    pairs += 1
    print("Physical sibling cases, joined words across both paths, C=0 octets",
          pairs, 32*pairs, zero)


def quotient32(data, w, c, q, swapped, fault=None):
    """Split in X^32-w^4, with both choices of the order-16 parent orientation."""
    z = w*w % q
    left, right = [], []
    for i, (a, b) in enumerate(zip(data[:16], data[16:], strict=True)):
        weight = pow(c, i % 8, q)
        x = times(a, weight, q, True) if i % 8 else a
        y = times(b, weight*z, q, True)
        left.append(x+y)
        right.append(x-y)
    parts = []
    for child, t in ((left, w), (right, w*root(q, 4) % q)):
        if swapped:
            child = child[8:]+child[:8]
        a, b = split(child, pow(t, -1, q) if swapped else t, q)
        parts.append(terminal(a, b, t, c, q, True, fault))
    low, high = [], []
    for i, (a, b) in enumerate(zip(*parts, strict=True)):
        scale = K if fault == "scale" else K*pow(c, -1-i % 8, q)
        plain = times(a+b-q, scale, q, True)
        back = z if swapped else pow(z, -1, q)
        other = times(a-b, scale*back, q, True)
        low.append(other if swapped else plain)
        high.append(plain if swapped else other)
    return low+high


def multiply_back():
    rng = Random(272109)
    failures = dict.fromkeys(("root", "scale", "sign"), 0)
    cases = 0
    for q in MODULI:
        for radix in RADICES.values():
            c = radix % q
            for swapped in (False, True):
                for _ in range(4):
                    w = pow(root(q, ORDER), rng.randrange(1, ORDER, 2), q)
                    wrap = pow(w, 4, q)
                    data = [rng.randint(-q, q) for _ in range(32)]
                    square = [0]*32
                    for i, x in enumerate(data):
                        for j, y in enumerate(data):
                            square[(i+j) % 32] += x*y*(wrap if i+j >= 32 else 1)
                    for fault in (None, *failures):
                        out = quotient32(data, w, c, q, swapped, fault)
                        bad = any((c*x-out[i-1]*(wrap if i == 0 else 1)-square[i]) % q
                                  for i, x in enumerate(out))
                        if fault is None:
                            assert not bad
                        else:
                            failures[fault] += int(bad)
                    cases += 1
    assert all(count == cases for count in failures.values())
    print("32-word squares, recovered words, detected faults", cases, 32*cases, failures)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed arithmetic checks")
    ranges()
    replay()
    multiply_back()
