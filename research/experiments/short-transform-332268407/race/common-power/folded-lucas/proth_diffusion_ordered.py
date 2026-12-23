"""Retain both ordered factors through a power-of-four change of determinant."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_slope import direct, known_point
from proth_diffusion_transport import collision


def seeds(d):
    """Signed triples on the two cones ac > 0, including both signs of b."""
    values = {}
    for b in range(-isqrt(d), isqrt(d)+1):
        product = d-b*b
        assert product > 0
        for a in range(1, product+1):
            c, remainder = divmod(product, a)
            if remainder == 0:
                values[a, b, c] = 1
                values[-a, b, -c] = -1
    return values


def lift(values):
    result = Counter()
    for (a, b, c), sign in values.items():
        result[2*a, 2*b, 2*c] += sign
        if a % 2:
            result[a, 2*b, 4*c] += sign
            result[a, 2*b-a, 4*c+4*b-a] += sign
        if c % 2:
            result[4*a, 2*b, c] += sign
            result[4*a-4*b-c, 2*b+c, c] += sign
    return {triple: value for triple, value in result.items() if value}


def children(state):
    p, q, s = state
    common = p-2*q+s
    return ((p, 2*q, 4*s), (common, 2*abs(q-s), 4*s),
            (common, 2*abs(q-p), 4*p))


def expand(states):
    result = Counter()
    for state, weight in states.items():
        direct_state, left, right = children(state)
        result[direct_state] += weight
        result[left] += weight
        result[right] -= weight
    return {state: coefficient % 4 for state, coefficient in result.items()
            if coefficient % 4}


def functional(values, state):
    p, q, s = state
    return sum(weight for (a, b, c), weight in values.items()
               if p*a+2*q*b-s*c == 1)


def layers(values, multiplier):
    return {(a, b, c) for a, b, c in values
            if b % 4 == 1 and a-multiplier*c == 1}


def band(d, r, values):
    """Sum all terminal states with s=4^r by quadratic root tests per seed."""
    scale = 1 << r
    result = 0
    for (a, b, c), sign in values.items():
        radicand = d*scale**2-a*(a-1)
        if radicand < 0 or isqrt(radicand)**2 != radicand:
            continue
        root = isqrt(radicand)
        for value in {root, -root}:
            m, rest = divmod(value-scale*b, 2*a)
            if rest or not 0 <= m <= scale//4:
                continue
            result += sign*(1 if m in (0, scale//4) else 2)
    return result % 4


def controls():
    checks = 0
    for d in (2, 6, 10, 14, 58):
        values = seeds(d)
        for k in range(1, 6):
            before = values
            values = lift(before)
            target = d << (2*k)
            assert all(a*c+b*b == target and sign == (1 if a > 0 else -1) and a*c > 0
                       for (a, b, c), sign in values.items())
            if k <= 2:
                assert values == seeds(target)
            if k < 2:
                continue
            for j in (1, 2, 3):
                m = 4**j
                hits = layers(values, m)
                points = {(2*a-1, abs(b) << (j+1)) for a, b, c in hits}
                expected = {(x, y) for x, y in direct(1+4*m*target)
                            if (y & -y) == 1 << (j+1)}
                assert len(hits) == len(points) and points == expected
                odd = functional(before, (1+m, 2*m, 4*m))-functional(before, (1+m, 2, 4))
                assert odd == 2*sum(values[key] for key in hits)
                checks += 1
    print("Layer, direct circle and signed functional comparisons", checks)


def growth():
    d = 58
    base = seeds(d)
    # Starting with the odd lead discards the all-even branch.
    states = {(1, 0, 4): 1}
    for r in range(2, 15):
        states = expand(states)
        unit_weights = {s for s, weight in states.items() if weight % 2}
        m = 4**(r-1)
        assert unit_weights == {(1, 0, 4*m), (1+m, 2*m, 4*m), (1+m, 2, 4)}
        assert all(p*s-q*q == 4**r for p, q, s in states)
        limit = 1 << (r-2)
        top = {state: weight for state, weight in states.items() if state[2] == 4**r}
        assert top == {(1+4*i*i, i << (r+1), 4**r): 1 if i in (0, limit) else 2
                       for i in range(limit+1)}
        direct_band = sum(weight*functional(base, state) for state, weight in top.items())
        assert direct_band % 4 == band(d, r, base)
        if r == 7:
            test_base = seeds(70)
            positive = sum(weight*functional(test_base, state) for state, weight in top.items())
            assert positive % 4 == band(70, r, test_base) == 2
        if r >= 6:
            assert all(functional(base, state) == 0 for state in unit_weights)
        if r in (3, 4, 5, 7, 11, 12, 14):
            n = 1+(232 << (2*r))
            points = direct(n)
            value = sum(weight*functional(base, state) for state, weight in states.items())
            assert value % 4 == 2*(len(points) % 2)
            assert all(gcd(x, y) == 1 for x, y in points)
            assert (value % 4 == 2) == bool(fmpz(n).is_prime())
            if r == 5:
                assert {(abs(x), y) for x, y in points} == {(487, 20), (295, 388)}
            print("r, states mod 4, points, coefficient, band", r, len(states),
                  len(points), value % 4, direct_band % 4)


def collision_check():
    collision()
    x, y = known_point(93, 29)
    j = (y & -y).bit_length()-2
    b = y >> (j+1)
    a = (x+1)//2
    c, rem = divmod(a-1, 4**j)
    assert not rem and a*c+b*b == 58 << (2*(45-j))
    assert a % 2 and c % 2 and b % 2 and j == 1
    p = 3_527
    assert p % 4 == 3 and (1+29*pow(2, 2*1_359_129+3, p*p)) % (p*p) == 2586*p
    print("Known prime signed circle and layer", (x, y), j)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    growth()
    collision_check()
    print("CPU seconds", round(process_time()-start, 4))
