"""Check interval inversion signs and 2-adic conditioning of a reciprocal resultant."""

from math import comb, perm, prod
from time import process_time

from flint import arb, ctx, fmpz_poly

from proth_eta_erasure import EXPONENT, trial_support, verified_tile


X = fmpz_poly([0, 1])


def inversion_parity(values):
    return sum(right < left for i, left in enumerate(values) for right in values[i+1:]) % 2


def interval_signs():
    cases = 0
    examples = []
    for m in range(3, 8):
        w = 1 << m
        odds = list(range(1, w, 2))
        inverse = {x: pow(x, -1, w) for x in odds}
        for i in range(len(odds)):
            for j in range(i+1, len(odds)+1):
                subset = odds[i:j]
                images = [inverse[x] for x in subset]
                outside = [y for y in images if not subset[0] <= y <= subset[-1]]
                fixed = [k for k, x in enumerate(subset) if inverse[x] == x]
                below = sum(y < subset[0] for y in outside)
                predicted = inversion_parity(outside)+sum(fixed)+comb(len(fixed), 2)+len(fixed)*below
                actual = inversion_parity(images)
                assert actual == predicted % 2
                if w == 64 and i in (1, 2) and j == i+5:
                    pairs = sum(x < inverse[x] <= subset[-1] for x in subset)
                    examples.append((actual, pairs))
                cases += 1
    assert examples == [(0, 0), (0, 1)] and cases == 2790
    print("Intervals checked", cases, "examples (sign exponent, pairs)", examples)


def valuation(value):
    value = int(value)
    assert value != 0
    return (value & -value).bit_length()-1


def norms(poly, m):
    """Evaluate the two quadratic norms and compare with the minimizing coefficient."""
    def norm(y):
        even = sum(int(poly[i])*y**(i//2) for i in range(0, poly.degree()+1, 2))
        odd = sum(int(poly[i])*y**(i//2) for i in range(1, poly.degree()+1, 2))
        return even*even-y*odd*odd

    scale = 1 << (2*m-1)
    numerator, denominator = norm(scale), norm(-scale)
    v = valuation(numerator)
    assert v == valuation(denominator)
    unit = (numerator >> v)*pow(denominator >> v, -1, 4) % 4
    costs = [(2*valuation(c)+(2*m-1)*i, i) for i, c in enumerate(poly.coeffs()) if c]
    best, index = min(costs)
    assert best == v and sum(cost == best for cost, i in costs) == 1
    assert unit == (-1)**index % 4
    return v, index, unit


def translation(m, s, a):
    w, n = 1 << m, 1 << s
    block = 1 << (2*s+2-m)
    end = pow(a, -1, w)
    assert end > 12*n and end % 3 == 1 and a % 3 == 2
    roots = [a*(end-6*(n-1-j))-1 for j in range(n)]
    step = 6*a
    factors = [X-x for x in roots]
    original = prod(factors)
    shifted = sum(comb(n, r)*step**r*perm(n, r)*prod(factors[:n-r])
                  for r in range(0, n+1, block))
    exact = prod(X-x+step*n for x in roots)
    v = 2*n-2-s
    derivative = original.derivative()
    changed = shifted.derivative()
    for x in roots:
        assert valuation(derivative(x)) == v
        y = x-step*n
        assert int(shifted(y)) % (1 << (v+m)) == 0
        assert valuation(changed(y)) == v
    precision = min(valuation(z) for z in (shifted-original).coeffs() if z)
    assert precision >= block
    before = norms(original, m)
    after = norms(shifted, m)
    assert before == (2*v+2*m-1, 1, 3)
    assert after == norms(exact, m) and after[1:] == (0, 1)
    print("Depth, length, common bits, norms before and after", m, n, precision, before, after)


def prize_interval():
    a, t = 1_073_743_397, 40_543_234
    assert (a, t) in verified_tile(trial_support())
    h = 2+3*t
    m = EXPONENT
    s = m-41
    block_bits = 2*s+2-m
    assert block_bits == 332_192_727 and s-block_bits == 39
    assert a % 3 == 2 and m > 128
    ratio = arb(h)/a
    low = ratio-arb(6)/2**40
    high = ratio+arb(2)**-128
    assert arb(1)/16 < low < high < arb(1)/8
    for bits, slot in ((26, -210861538), (27, -421723075)):
        scale = (1 << bits)/arb(2).log()
        assert slot+arb(1)/2 < low.log()*scale < high.log()*scale < slot+1
        assert (1 << bits)*arb(2)**-62/arb(2).log() < arb(1)/2
        print("Log depth and common b slot relative to W", bits, slot)
    print("Block exponent and shared precision 2^exponent + 77", block_bits, block_bits+1)


if __name__ == "__main__":
    ctx.prec = 128
    start = process_time()
    interval_signs()
    for args in ((9, 5, 83), (11, 6, 11), (13, 7, 5), (15, 8, 47)):
        translation(*args)
    prize_interval()
    print("CPU seconds", round(process_time()-start, 3))
