"""Direct matrices and a digit recurrence for the weighted Frobenius trace."""

from itertools import product
from math import gcd, isqrt, lcm, prod
from random import Random

from flint import fq_default_ctx, nmod_mat, nmod_poly

from proth_eta import COUNT, EXPONENT


FIELD = fq_default_ctx(3, 17, "u")
X = nmod_poly([0, 1], 3)
LIFT = 1 << 28


def encoded(value):
    """The 17 ternary digits in the power basis of FIELD."""
    digits = []
    for _ in range(17):
        value, digit = divmod(value, 3)
        digits.append(digit)
    assert value == 0
    return FIELD(digits)


def decode(first, second):
    # With zero padding the discriminant is (a-b)^2 = 2·second-first^2.
    difference = (2*second-first**2).sqrt()
    positions = []
    for element in ((first+difference)/2, (first-difference)/2):
        if not element.is_zero():
            label = sum(int(d)*3**i for i, d in enumerate(element.to_list()))
            assert 1 <= label <= COUNT
            positions.append(label-1)
    assert len(set(positions)) == len(positions)
    return sorted(positions)


def moments(y, digits):
    """Evaluate the two weight polynomials divided by y, including at zero."""
    count = FIELD(1)
    first = second = FIELD(0)
    power, previous = y, FIELD(1)
    basis = FIELD(1)
    for _ in range(digits):
        unweighted = 1+power+power**2
        linear = basis*previous*(1-power)
        quadratic = basis**2*previous*(1+power)
        second = second*unweighted+2*first*y*linear+count*quadratic
        first = first*unweighted+count*linear
        count *= unweighted
        power = power**3
        previous = previous**3*y**2
        basis *= FIELD.gen()
    return first, second


def weights(digits, spacing):
    """Expand the two FIELD coordinates into scalar polynomials for tiny tests."""
    components = {}
    for label in range(1, 3**digits):
        number = 1+spacing*(3*label-1)
        a = encoded(label)
        for moment, element in enumerate((a, a*a)):
            for index, digit in enumerate(element.to_list()):
                if digit:
                    key = (moment, index)
                    components[key] = components.get(key, 0)+int(digit)*(X**number-X)
    return components


def substitutions(modulus, exponent, period):
    """X ↦ X^(3^e) via a known period of X in the toy algebra."""
    return tuple(X.pow_mod(pow(3, e, period), modulus)
                 for e in (exponent, LIFT*exponent))


def matrix_trace(modulus, substitutions_pair, weight):
    """Column j is T(X) times the difference on X^j, in the monomial basis."""
    size = modulus.degree()
    matrix = nmod_mat(size, size, 3)
    low, high = substitutions_pair
    left = right = weight % modulus
    for j in range(size):
        for i, value in enumerate(right-left):
            matrix[i, j] = value
        left = left*low % modulus
        right = right*high % modulus
    return sum(int(matrix[j, j]) for j in range(size)) % 3


def check_matrix(m, digits, positions):
    spacing = 2**m
    assert max(positions) < 3**digits-1 and 3**(digits+1)-4 < spacing
    multipliers = [2+3*t for t in positions]
    numbers = [1+spacing*h for h in multipliers]
    odd = lcm(*(h//(h & -h) for h in multipliers))
    exponent = spacing//2*odd
    modulus = prod((X**n-1 for n in numbers), start=X**0)
    period = lcm(*numbers)
    multiplicity = 1
    while multiplicity < len(numbers):
        multiplicity *= 3
    period *= multiplicity
    assert X.pow_mod(period, modulus) == 1
    pair = substitutions(modulus, exponent, period)
    components = weights(digits, spacing)
    point = FIELD.gen()
    digit_values = moments(point**(3*spacing), digits)
    offsets = moments(FIELD(1), digits)
    expanded = [FIELD(0), FIELD(0)]
    values = [FIELD(0), FIELD(0)]
    for (moment, index), weight in components.items():
        evaluation = FIELD(0)
        for coeff in reversed(weight.coeffs()):
            evaluation = point*evaluation+int(coeff)
        expanded[moment] += FIELD.gen()**index*evaluation
        trace = matrix_trace(modulus, pair, weight)
        values[moment] += FIELD.gen()**index*(2*trace)
    assert expanded == [point**(1+2*spacing)*a-point*b
                        for a, b in zip(digit_values, offsets)]
    expected = [t for t, n in zip(positions, numbers)
                if all(n % d for d in range(2, isqrt(n)+1))]
    assert decode(*values) == expected
    batch = prod(numbers)
    z = pow(3, exponent, batch)
    geometric = 1
    for _ in range(28):
        geometric = geometric*(1+z) % batch
        z = z*z % batch
    assert gcd(batch, geometric) == prod(1+spacing*(2+3*t) for t in expected)
    repeated = modulus.gcd(modulus.derivative()).degree()
    print("Labels, matrix size, matrices, derivative gcd degree, decoded",
          numbers, modulus.degree(), len(components), repeated, expected)


def small_quotients():
    """All 3,279 positive-degree monic quotients of degrees below eight."""
    exponent = 20  # m=3, h=2 and 5
    common = lcm(*range(1, 8))
    changed = exponent+common*(-pow(common//exponent, -1, LIFT) % LIFT)
    assert changed % (LIFT*exponent) == 0
    components = weights(1, 8)
    checked = differing = 0
    for degree in range(1, 8):
        # On each field component the period divides this lcm. At least
        # two iterations of cubing kill every nilpotent at these degrees.
        period = lcm(*range(1, degree+1))
        steps = [2+(e-2) % period for e in (exponent, LIFT*exponent)]
        assert steps == [2+(e-2) % period for e in (changed, LIFT*changed)]
        for lower in product(range(3), repeat=degree):
            modulus = nmod_poly([*lower, 1], 3)
            pair = tuple(X.pow_mod(3**s, modulus) for s in steps)
            differing += pair[0] != pair[1]
            if pair[0] != pair[1]:
                for weight in components.values():
                    assert matrix_trace(modulus, pair, weight) == 0
            checked += 1
    assert checked == 3279 and differing > 0
    full = (X**17-1)*(X**41-1)
    pair = substitutions(full, exponent, 3*17*41)
    other = substitutions(full, changed, 3*17*41)
    assert pair[0] != pair[1] == other[0] == other[1]
    for start, length in ((0, 2), (0, 1), (1, 1)):
        for seed in range(3):
            probe = sum((X**(17+24*(start+j))-X)*seed**j for j in range(length))
            expected = sum(seed**j for j in range(length)) % 3
            assert 2*matrix_trace(full, pair, probe) % 3 == expected
    assert 27*COUNT**3*2**78 < 3**102
    witnessed = 0
    for factor, _ in (X**41-1).factor()[1]:
        if factor.degree() == 8:
            witnessed += any(matrix_trace(factor, pair, weight)
                             for weight in components.values())
    assert witnessed > 0
    print("Small quotients, distinct substitutions, degree-eight witnesses",
          checked, differing, witnessed)


def digit_checks():
    assert 3**17 > COUNT and 3**(17+1)-4 < 2**29
    assert EXPONENT == 332_192_807 and 3*COUNT < LIFT
    assert not FIELD(-1).is_square() and (3**34).bit_length() == 54
    total = COUNT*(3*COUNT+1)//2
    assert total.bit_length() == 53
    rng = Random(EXPONENT)
    checks = 0
    for length in range(1, 6):
        for y in (FIELD(0), FIELD(1), FIELD.gen(), encoded(rng.randrange(3**17))):
            first = second = FIELD(0)
            for label in range(3**length-1, 0, -1):
                a = encoded(label)
                first = first*y+a
                second = second*y+a*a
            assert moments(y, length) == (first, second)
            checks += 1
    assert moments(FIELD(1), 17) == (FIELD(0), FIELD(0))
    cases = [[], [0], [COUNT-1], [0, COUNT-1]]
    cases += [sorted(rng.sample(range(COUNT), k)) for k in (1, 2) for _ in range(50)]
    for positions in cases:
        labels = [encoded(t+1) for t in positions]
        assert decode(sum(labels, FIELD(0)), sum((a*a for a in labels), FIELD(0))) == positions
    print("Digit polynomial checks, full-size synthetic subsets", checks, len(cases))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    digit_checks()
    check_matrix(3, 1, [0, 1])
    check_matrix(5, 2, [0, 1])
    check_matrix(5, 2, [0, 1, 2])
    check_matrix(5, 2, [2, 3])
    check_matrix(5, 2, [0, 2, 5])
    small_quotients()
