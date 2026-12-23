"""Balanced pair resultants and product projections on both fixed wheels."""
from itertools import combinations
from math import comb, gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz, nmod_poly

import grid_eisenstein_angles as angles
from grid_eisenstein_fold import R
from grid_eisenstein_monomial import four
from grid_eisenstein_wheel import M, build
from grid_eisenstein_word import multiply, norm

X = nmod_poly([0, 1], R)


def times(a, b):
    # Pair of coefficients in the basis 1, omega.
    x, y = multiply(a, b)
    return x % R, y % R


def tree(traces):
    """Base polynomials with both conjugate roots, reused at every probe."""
    if len(traces) == 1:
        return nmod_poly([1, -traces[0], 1], R), None, None
    middle = len(traces)//2
    left, right = tree(traces[:middle]), tree(traces[middle:])
    return left[0]*right[0], left, right


def oriented_product(node, a, b):
    """Multiply a(x)+omega b(x) over the roots using the remainder tree."""
    p, left, right = node
    a, b = a % p, b % p
    if left is not None:
        return times(oriented_product(left, a, b), oriented_product(right, a, b))
    # The two roots have product one and sum -p[1].
    u, v = (int(a[0]), int(b[0])), (int(a[1]), int(b[1]))
    aa, ab, bb = times(u, u), times(u, v), times(v, v)
    return tuple((x-int(p[1])*y+z) % R for x, y, z in zip(aa, ab, bb))


def projection(node, c, z):
    """Return the oriented polynomial, norm product and two log derivatives."""
    p, left, right = node
    if left is None:
        trace = -int(p[1])
        # c² + c*z*omega*trace*X + z²*omega²*X²
        f = nmod_poly([c*c % R, 0, -z*z % R], R)
        g = nmod_poly([0, c*z*trace % R, -z*z % R], R)
        return f, g, 1, (1, 0), 0, 0
    a, b, lnorm, lo, lt, lu = projection(left, c, z)
    f, g, rnorm, ro, rt, ru = projection(right, c, z)
    p = left[0]
    q = f*f - f*g + g*g
    cross = int(p.resultant(q))
    oriented = oriented_product(left, f, g)
    assert cross == norm(oriented) % R

    # Trace of (X d/dX) log Q and its next derivative on the left roots.
    common, inverse, _ = q.xgcd(p)
    assert common.is_one()
    slope = X*q.derivative()*inverse % p
    second = (slope + X*X*q.derivative().derivative()*inverse - slope*slope) % p
    deriv = p.derivative()
    t = int((slope*deriv % p)[p.degree()-1])
    u = int((second*deriv % p)[p.degree()-1])
    real, imag = multiply((a, b), (f, g))
    return (real, imag, lnorm*rnorm*cross % R, times(times(lo, ro), oriented),
            (lt+rt+t) % R, (lu+ru+u) % R)


def evaluate(node, c, z):
    n = node[0].degree()//2
    count = 4*comb(n, 2)
    _, _, value, oriented, t, u = projection(node, c, z)
    assert norm(oriented) % R == value
    derivative = value*((2*count-t)*pow(c, -1, R)+t*pow(z, -1, R)) % R
    return value, derivative, oriented, t, u


def low_coefficients(traces, depth):
    """Newton sums of the coefficients a²/d in F(Y)=product(1+Ya²/d)."""
    count = 4*comb(len(traces), 2)
    angular = [count]
    prior = [2]*len(traces)
    current = list(traces)
    for _ in range(depth):
        angular.append((sum(current)**2-sum(x*x for x in current))//2 % R)
        prior, current = current, [(x*y-z) % R for x, y, z in zip(traces, current, prior)]
    powers = [0]
    coefficients = [1]
    for j in range(1, depth+1):
        power = count*comb(2*j, j)
        for k in range(1, j+1):
            power += (2 if k % 3 == 0 else -1)*comb(2*j, j+k)*angular[k]
        powers.append(power % R)
        total = sum((-1)**(k-1)*powers[k]*coefficients[j-k] for k in range(1, j+1))
        coefficients.append(total*pow(j, -1, R) % R)
    return coefficients


def check_small(split, traces, z):
    labels = [point for r, s in combinations(split, 2) for point in four(r, s)]
    depth = min(len(labels), 16)
    coeff = [1]+[0]*depth
    value, slope, leading, reciprocal = 1, 0, 1, 0
    oriented = (1, 0)
    for a, b, d in labels:
        w = a*a*pow(d, -1, R) % R
        label = (1+z*(1+z)*w) % R
        value = value*label % R
        slope += (1+2*z)*w*pow(label, -1, R)
        leading = leading*w % R
        reciprocal += pow(w, -1, R)
        for j in range(depth, 0, -1):
            coeff[j] = (coeff[j]+w*coeff[j-1]) % R
        if (a+b) % 4:
            b = -b
        scale = z*a*pow(d, -1, R) % R
        oriented = times(oriented, (1+scale*((a-b)//2), -scale*b))
    node = tree(traces)
    assert low_coefficients(traces, depth) == coeff
    assert evaluate(node, (1+z) % R, z)[:3] == (value, value*slope % R, oriented)
    high, _, _, t, u = evaluate(node, 1, 1)
    assert high == leading and t == len(labels) and u == 2*reciprocal % R


def collision():
    """Two admissible multipliers with the same full projection and different hits."""
    a_lcm = lcm(*(v for v in range(1, 27) if gcd(v, 6) == 1))
    m = 189
    for factor, expected in ((1, []), (1+6*R*(R-1), [17])):
        k = a_lcm*a_lcm*factor
        assert 3**m > 4*k*k+1
        z = 3**m*k
        exponent = a_lcm*a_lcm*z*(z+1)//3
        assert z % R == 3285012196 and pow(2, exponent, R) == 3889137563
        labels = [(a, 1+z*(z+1)*a*a//d) for a, _, d in four(7, 13)]
        modulus = prod(n for _, n in labels)
        x = pow(2, exponent, modulus)
        selected = gcd(modulus, x*x+x+1)
        assert selected == prod(n for a, n in labels if a in expected)
        for a, n in labels:
            y = pow(2, (n-1)//3, n)
            assert ((y*y+y+1) % n == 0) == (a in expected)
            assert bool(fmpz(n).is_prime()) == (a in expected)
        print("Projection collision", factor, expected)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    start = process_time()
    a_lcm, split, x, y, _ = angles.parameters()
    split = split.tolist()
    traces = [2*(a*a-3*b*b)*pow(p, -1, R) % R
              for p, a, b in zip(split, x.tolist(), y.tolist())]
    wheel = int(build()[0] % R)
    original = pow(3, angles.M, R)*pow(a_lcm, 2, R) % R
    extended = pow(3, M, R)*pow(a_lcm, 2, R)*wheel % R
    assert (1+2*original) % R == 3478188542 and (1+2*extended) % R == 998183422
    node = tree(traces)
    for z, expected in ((original, (2802092852, 3658186364)),
                        (extended, (3024511576, 2528670279))):
        for n in (2, 3, 8, 17):
            check_small(split[:n], traces[:n], z)
        before = process_time()
        result = evaluate(node, (1+z) % R, z)
        assert result[:2] == expected
        print("Z, norm, derivative, oriented, t, u", z, result, "CPU", process_time()-before)
    low = low_coefficients(traces, 16)
    assert low[:3] == [1, 4447573657, 2012298551]
    print("Low coefficients", low)
    high, _, _, t, u = evaluate(node, 1, 1)
    assert t == 4*comb(len(split), 2)
    second = high*u*pow(2, -1, R) % R
    assert (high, second) == (2513920716, 4139495929)
    print("Leading and next coefficients", high, second)
    collision()
    print("Total CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
