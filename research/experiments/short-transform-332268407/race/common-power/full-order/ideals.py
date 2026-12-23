"""Reduced ideals of Q(sqrt(-p)) and division-free evaluation of a generator."""

UNIT = (1, 0)
TWO = (2, 0)


def bezout(values):
    """GCD and coefficients for a short list of signed integers."""
    g = 0
    weights = []
    for value in values:
        a, b = g, value
        u, v = 1, 0
        while b:
            q, remainder = divmod(a, b)
            a, b = b, remainder
            u, v = v, u - q*v
        if a < 0:
            a, u = -a, -u
        weights = [u*w for w in weights]
        weights.append((a-u*g)//value if value else 0)
        g = a
    return g, weights


def adjust(left, factor, right):
    return [l + factor*r for l, r in zip(left, right)]


def reduce_ideal(m, a, r, rows=None):
    """Represent <a, omega-r> by 0<=r<a; center 1-2r before each step."""
    while True:
        shift, new_r = divmod(r, a)
        if rows is not None:
            beta, gamma = rows
            gamma = adjust(gamma, shift, beta)
        center = new_r if 2*new_r <= a+1 else new_r-a
        c = (center*center-center+m)//a
        if c >= a:
            return (a, new_r) if rows is None else ((a, new_r), (beta, gamma))
        if rows is not None:
            if center != new_r:
                gamma = adjust(gamma, 1, beta)
            rows = gamma, [-v for v in beta]
        a, r = c, 1-center


def multiply(m, left, right):
    """Composition for the order search, without the change-of-basis matrices."""
    a, r = left
    b, s = right
    g, (u, v, w) = bezout([a,b,1-r-s])
    return reduce_ideal(m, a*b//(g*g), (u*a*s+v*b*r+w*(m-r*s))//g)


def twice_ideal(m, left):
    a, r = left
    if a%2 == 0 and r%2:
        return reduce_ideal(m, a//2, r)
    if a%2:
        lift = r%2
    else:
        lift = ((r*r-r+m)//a)%2
    return reduce_ideal(m, 2*a, r+lift*a)


def class_order(p, limit, step=32768):
    """First return to the principal class, or None outside the interval."""
    m = (p+1)//4
    table = {}
    value = UNIT
    for i in range(step):
        if i and value == UNIT:
            return i if i <= limit else None
        table[value] = i
        value = twice_ideal(m, value)
    giant = value
    for i in range(step, limit+step, step):
        if value in table:
            result = i-table[value]
            return result if result <= limit else None
        value = multiply(m, value, giant)
    return None


def product_rows(m, left, right):
    """Integer combinations of products of bases, including every reduction."""
    a, r = left
    b, s = right
    real = [a*b, -a*s, -b*r, r*s-m]
    imag = [0, a, b, 1-r-s]
    g, gamma = bezout(imag)
    value = sum(x*y for x, y in zip(gamma, real))
    size, beta = bezout(adjust(real, -value, [y//g for y in imag]))
    scale = sum(x*y for x, y in zip(beta, imag))//g
    beta = adjust(beta, -scale, gamma)
    if size*g != a*b:
        raise ArithmeticError("wrong ideal norm")
    return reduce_ideal(m, size//g, -value//g, (beta, gamma))


def chain(p, exponent, split=False):
    m = (p+1)//4
    ideals = {1: TWO}
    gates = []
    def add(k):
        if k in ideals:
            return ideals[k]
        i = k//2 if split or k%2 == 0 else k-1
        j = k-i
        value, rows = product_rows(m, add(i), add(j))
        gates.append((k, i, j, rows))
        ideals[k] = value
        return value
    add(exponent)
    return ideals, gates


def evaluate(p, gates, reduce_value):
    """Evaluate all basis changes in any quotient ring or exact arithmetic."""
    m = (p+1)//4
    values = {1: ((2, 0), (0, 1))}
    for k, i, j, rows in gates:
        products = []
        for a, b in values[i]:
            for c, d in values[j]:
                bd = b*d
                ac = a*c
                products.append((reduce_value(ac-m*bd), reduce_value((a+b)*(c+d)-ac)))
        output = []
        for row in rows:
            coordinates = []
            for column in zip(*products):
                total = sum(w*x for w, x in zip(row, column) if w)
                coordinates.append(reduce_value(total))
            output.append(tuple(coordinates))
        values[k] = tuple(output)
    return values
