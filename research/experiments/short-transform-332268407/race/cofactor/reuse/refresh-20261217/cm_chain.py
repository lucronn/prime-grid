"""Exhaustive degree-2048 endomorphism example over the quadratic algebra mod 23."""

from flint import ctx, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

P = 11
C = 23
FACTOR = 89
K = fq_default_ctx(modulus=fmpz_mod_poly_ctx(C)([1, 0, 1]), var="i")
I = K.gen()


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def chains(a, b, choices, path):
    """List normalized cyclic chains. All computations use short Weierstrass models."""
    if len(path) == P:
        yield a, b, path
        return
    for e in choices:
        require(e**3 + a*e + b == 0, "invalid two-torsion root")
        t = 3*e**2 + a
        require(t != 0 and t.is_square(), "invalid next edge")
        delta = 2*t.sqrt()
        # -2e generates the dual kernel. The other two choices extend the cyclic path.
        yield from chains(a - 5*t, b - 7*e*t, (e+delta, e-delta), path + [(e, t)])


def apply_chain(path, point):
    if point is None:
        return None
    x, y = point
    for e, t in path:
        if x == e:
            return None
        w = t/(x-e)
        x, y = x+w, y*(1-w/(x-e))
    return x, y


def add(left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    z, w = right
    if z != x:
        slope = (w-y)/(z-x)
    elif y == -w:
        return None
    else:
        slope = (3*x*x+1)/(2*y)
    u = slope*slope-x-z
    return u, slope*(x-u)-y


def times(n, point):
    if n < 0:
        return times(-n, None if point is None else (point[0], -point[1]))
    result = None
    while n:
        if n % 2:
            result = add(result, point)
        n //= 2
        point = add(point, point)
    return result


def rotate(point):
    if point is None:
        return None
    return -point[0], I*point[1]


def curve_points():
    yield None
    for a in range(C):
        for b in range(C):
            x = K([a, b])
            square = x**3+x
            if square.is_square():
                y = square.sqrt()
                yield x, y
                if y != 0:
                    yield x, -y


def expected(point, coefficients):
    scalar, real, imag = coefficients
    frobenius = None if point is None else tuple(z**C for z in point)
    return add(times(scalar, point), add(times(real, frobenius), times(imag, rotate(frobenius))))


def passes_at_point(path, point):
    left = add(apply_chain(path, rotate(point)), rotate(apply_chain(path, point)))
    return left == times(2, rotate(point))


def find_chains():
    count = 0
    closed = []
    for a, b, path in chains(K(1), K(0), (K(0), I, -I), []):
        count += 1
        if a == 1 and b == 0:
            closed.append(path)
    require(count == 3*2**(P-1), "incomplete tree")
    print("cyclic paths and normalized returns", count, len(closed))
    return closed


def odd_function(numerator, denominator):
    """After cancellation a nonzero odd rational function has opposite parities."""
    common = numerator.gcd(denominator)
    top, bottom = numerator // common, denominator // common
    require(not top.is_zero() and not bottom.is_zero(), "degenerate coordinate")
    if (top.degree() - bottom.degree()) % 2 == 0:
        return False
    for poly in (top, bottom):
        if any(poly[j] != 0 for j in range(poly.degree()-1, -1, -2)):
            return False
    return True


def check_symbolic(path):
    """Test the two coordinates of (F-1) i = -i (F-1) on the generic point."""
    ring = fq_default_poly_ctx(K)
    x = ring.gen()
    u, v = x, ring.one()
    for e, t in path:
        h = u-e*v
        u, v = u*h+t*v*v, v*h
    require(u.degree() == 2**P and v.degree() == 2**P-1, "map degree")
    # For the normalized map x_F=u/v, y_F=y (u/v)'.
    # The line through F(P) and -P has slope y*L/D.
    l_num = u.derivative()*v-u*v.derivative()+v*v
    l_den = v*(u-x*v)
    a = (x**3+x)*l_num**2*v - (u+x*v)*l_den**2
    b = v*l_den**2
    # Coordinates of (F-1)(P) are A/B and y*(1 + (L/D)(x - A/B)).
    if not odd_function(a, b):
        return False
    return odd_function(l_den*b+l_num*(x*b-a), l_den*b)


def main():
    ctx.threads = 1
    require(C*FACTOR == 2**P-1 and 5**2+8**2 == FACTOR, "bad norm")
    paths = find_chains()
    points = list(curve_points())
    require(len(points) == 576, "point count")
    good = [path for path in paths if all(passes_at_point(path, pt) for pt in points)]
    print("passing every point", len(good))
    require(len(paths) == 170 and len(good) == 4, "unexpected return count")
    for coefficients in ((1, 5, 8), (-45, 1, 0)):
        a, b, c = coefficients
        require(a*a + C*(b*b+c*c) == 2**P and a % C == 1, "wrong candidate")
        selected = paths
        for point in points:
            value = expected(point, coefficients)
            selected = [path for path in selected if apply_chain(path, point) == value]
        require(len(selected) == 1, "ambiguous path")
        path = selected[0]
        matches = sum(passes_at_point(path, point) for point in points)
        symbolic = check_symbolic(path)
        print("coefficients, points satisfying the identity, symbolic result", coefficients, matches, symbolic)
        print("kernel roots", [e.to_list() for e, _ in path])
        require(symbolic == (path in good) == (a == 1), "verification differs")
        require(matches == (576 if a == 1 else 16), "wrong count")


if __name__ == "__main__":
    main()
