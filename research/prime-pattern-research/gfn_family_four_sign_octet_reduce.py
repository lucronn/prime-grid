"""Check eight reductions for filtered and plain signed octets at physical roots."""

from itertools import combinations, product
from random import Random

from gfn_family_four_sign_host import FIELDS, LABELS


M = 1 << 18
WORD = 1 << 32
MASK = WORD-1
WIDE = 1 << 64


def weighted_reduce(value, factor, q):
    """Unsigned high product and two wrapping low products."""
    assert 0 <= value < WIDE and 0 < factor < q
    reciprocal = (factor << 64)//q
    high = (value*reciprocal) >> 64
    low = ((value & MASK)*factor-(high & MASK)*q) & MASK
    assert low == value*factor-high*q and low < 2*q
    return low-q if low >= q else low


def wrap_word(value, root, negative, q):
    """Emulate the resident signed rounding instruction at a canonical input."""
    rounded = (((root << 32)//q)+1)//2
    estimate = (value*rounded+(1 << 30)) >> 31
    residue = value*root-estimate*q
    assert abs(residue) < q
    if negative:
        residue = -residue
    return residue+q if residue < 0 else residue


def octet(left, right, root, negative, factor, q):
    square = right is None
    data = left if square else right
    start = 4 if square else 1
    wrapped = [0]*start+[wrap_word(v, root, negative, q) for v in data[start:]]
    raw = [0]*8
    for i, a in enumerate(left):
        for j in range(i if square else 0, 8):
            b = wrapped[j] if i+j >= 8 else data[j]
            raw[(i+j) % 8] += (2 if square and i != j else 1)*a*b
    assert max(raw) <= 8*(q-1)**2
    reduced = [weighted_reduce(v, 1, q) for v in raw[:7]]
    if factor is None:
        return reduced+[weighted_reduce(raw[7], 1, q)]
    # Lane 7 only contributes to the initial prefix. Keep its dot intact.
    initial = weighted_reduce(raw[7]+sum(reduced), factor, q)
    result = [initial]
    for v in reduced:
        result.append((result[-1]-v) % q)
    return result


def cases(q, rng, basis):
    if basis:
        units = [[int(i == j) for j in range(8)] for i in range(8)]
        for row in units:
            yield row, None
        for a, b in combinations(units, 2):
            yield [x+y for x, y in zip(a, b, strict=True)], None
        yield from product(units, repeat=2)
    yield [q-1]*8, None
    yield [q-1]*8, [q-1]*8
    yield [rng.randrange(q) for _ in range(8)], None
    yield [rng.randrange(q) for _ in range(8)], [rng.randrange(q) for _ in range(8)]


def check(q, t, negative, delta, weight, rng, basis):
    """Undo the input scale and verify the original degree-eight linear equation."""
    assert delta**8 % q != t
    factor = t*pow(t-delta**8, -1, q) % q if delta else None
    scale = delta or 1
    wrap = t*pow(scale, -8, q) % q
    root = q-wrap if negative else wrap
    undo = [pow(scale, -i, q) for i in range(8)]
    counts = [0, 0]
    for left, right in cases(q, rng, basis):
        packed = octet(left, right, root, negative, factor, q)
        answer = [v*weight*undo[i] % q for i, v in enumerate(packed)]
        other = left if right is None else right
        raw = [0]*15
        for i in range(8):
            for j in range(8):
                raw[i+j] += left[i]*undo[i]*other[j]*undo[j]
        direct = [weight*(raw[i]+(t*raw[i+8] if i < 7 else 0)) % q for i in range(8)]
        for i in range(8):
            shifted = (t if i == 0 else 1)*(answer[i-1]-direct[i-1])
            assert (shifted-delta*answer[i]) % q == 0
        counts[right is not None] += 1
    return counts


def main():
    rng = Random(202612237)
    squares = products = zero = edges = 0
    for field, q in enumerate(FIELDS):
        assert 8*(q-1)**2+7*(q-1) < WIDE and 2*q < WORD
        for a in range(2, q):
            g = pow(a, (q-1)//(2*M), q)
            if pow(g, M, q) == q-1:
                break
        for factor in (1, 2, q//2, q-1):
            for value in (0, 1, q-1, q, WORD-1, WORD, WIDE-1, 8*(q-1)**2+7*(q-1)):
                assert weighted_reduce(value, factor, q) == value*factor % q
                edges += 1
        for exponent in (1, 3, 5, 7):
            for negative in (False, True):
                t = pow(g, exponent+negative*M, q)
                assert pow(t, M, q) == q-1
                w = (pow(t, M//4, q)-pow(t, 3*M//4, q)) % q
                assert w*w % q == 2
                for label, (x, y, k, _) in enumerate(LABELS):
                    for sign in (-1, 1):
                        delta = pow(x+sign*y*w, 8, q) if field < 5 else 0
                        weight = pow(sign*w-1, k, q)
                        assert bool(delta) == (field < 5)
                        s, p = check(q, t, negative, delta, weight, rng, label == 4)
                        squares += s
                        products += p
                if field < 5:
                    s, p = check(q, t, negative, 0, 1, rng, False)
                    zero += s+p
    print("Squares, products, zero-delta controls, reciprocal edges", squares, products, zero, edges)
    print("Wide reductions saved, square wraps saved, extra low products, extra packed bytes",
          82*M, 38*M, 5*M, 20*M)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with checks enabled")
    main()
