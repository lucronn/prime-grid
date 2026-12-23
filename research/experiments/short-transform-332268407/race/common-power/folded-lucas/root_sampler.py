"""Exact checks for rational signed-root challenges and their coefficient test."""

from math import gcd

from flint import fmpz, fmpz_poly


def scaled_series(coefficients):
    """Return the first coefficients of the normalized square root at 4*c*z."""
    c = coefficients[0]
    series = [fmpz_poly([1])]
    for j, h in enumerate(coefficients[1:], 1):
        doubled = 4**j * c**(j - 1) * h
        doubled -= sum(series[i] * series[j - i] for i in range(1, j))
        value = doubled // 2
        assert 2 * value == doubled
        series.append(value)
    return series


def quartic_check(coefficients, n):
    """Compare all coefficients of a monic quadratic squared modulo odd n."""
    c, *tail = coefficients
    assert gcd(c, n) == 1
    normalizer = pow(c, -1, n)
    h1, h2, h3, h4 = [v * normalizer % n for v in tail]
    a = h1 * pow(2, -1, n) % n
    b = (h2 - a**2) * pow(2, -1, n) % n
    return h3 == 2 * a * b % n and h4 == b**2 % n


def multiplier_check():
    m = 148
    variable = fmpz_poly([0, 1])
    shift = variable - 3
    defect = (variable - 5) * (variable - 11)
    coefficients = [variable, 2 * variable * shift, variable * (shift**2 + 4),
                    variable * (4 * shift + defect), 4 * variable]
    series = scaled_series(coefficients)
    assert series[3] == 32 * variable**3 * defect
    assert series[4] == -128 * variable**4 * shift * defect
    assert all(value.degree() <= 3 * j for j, value in enumerate(series))
    common = series[3].gcd(series[4])
    assert sorted(int(k) for k, _ in common.roots()) == [0, 5, 11]
    square = coefficients.copy()
    square[3] = 4 * variable * shift
    assert not any(scaled_series(square)[3:])

    hits = []
    checked = 0
    for k in range(5, 96, 6):
        n = (k << m) - 1
        values = [int(h(k)) for h in coefficients]
        assert max(abs(v) for v in values) < 2**21
        assert 4 * (21 + 3) < m
        passes = quartic_check(values, n)
        assert passes == (int(common(k)) == 0)
        if not passes:
            continue
        hits.append(k)
        for x in range(128):
            proposed = (k << (m // 2)) * (x**2 + (k - 3) * x + 2)
            target = sum(v * x**(4 - j) for j, v in enumerate(values))
            assert (proposed**2 - target) % n == 0
            checked += 1
    assert hits == [5, 11]
    primality = {k: bool(fmpz((k << m) - 1).is_prime()) for k in (5, 11, 29)}
    assert primality == {5: True, 11: False, 29: True}
    assert ((11 << m) - 1) % 5 == 0
    return hits, checked, primality


def branch(gamma):
    """Represent x squared, 1/(x+1), their product and a final inverse."""
    x = fmpz_poly([0, 1])
    numerators = [x]
    denominator = fmpz_poly([1])
    for step in range(1, 5):
        if step in (1, 3):
            product = numerators[0]**2 if step == 1 else numerators[1] * numerators[2]
            numerators = [u * denominator for u in numerators] + [product]
            denominator = denominator**2
        else:
            if step == 2:
                operand = numerators[0] + denominator
            else:
                operand = numerators[3] - gamma * denominator
            numerators = [u * operand for u in numerators] + [denominator**2]
            denominator *= operand
        assert max(v.degree() for v in [*numerators, denominator]) <= 2**step
    return numerators[-1], denominator


def path_check():
    p = 5 * 2**8 - 1
    assert fmpz(p).is_prime()
    leaves = {gamma: branch(gamma) for gamma in (-3, 3)}
    valid = hits = 0
    for x in range(p):
        gamma = 3 if x % 2 else -3
        top, bottom = leaves[gamma]
        num, den = int(top(x)) % p, int(bottom(x)) % p
        if (x + 1) * (x**2 - gamma * (x + 1)) % p == 0:
            assert den == 0
            continue
        actual = pow(x**2 * pow(x + 1, -1, p) - gamma, -1, p)
        assert den != 0 and num == den * actual % p
        valid += 1
        hits += int(actual**2 % p in (x, -x % p))
    assert hits <= 2**(1 + 1) * (2**(4 + 1) + 1)
    return valid, hits


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    assert 6 < 2**(138 - 135) and 6 / 8 < 0.95
    assert 4 * (93 + 3) < 332_192_838
    print("Multiplier hits, checked roots, primality", multiplier_check())
    print("Valid inputs and signed hits on the two paths", path_check())
