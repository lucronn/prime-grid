"""Exact small shell actions, parity orbits and the seven-level edge graph."""

from collections import Counter, defaultdict
from itertools import product


IDENTITY = (1, 0, 0, 1)


def linear(q, *terms):
    return tuple(sum(multiplier*matrix[i] for multiplier, matrix in terms) % q
                 for i in range(4))


def multiply(q, left, right):
    a, b, c, d = left
    e, f, g, h = right
    return ((a*e+b*g) % q, (a*f+b*h) % q, (c*e+d*g) % q, (c*f+d*h) % q)


def inverse(q, matrix):
    a, b, c, d = matrix
    return linear(q, (pow(a*d-b*c, -1, q), (d, -b, -c, a)))


def project(q, matrix):
    first = next(x for x in matrix if x)
    return linear(q, (pow(first, -1, q), matrix))


def character(q, matrix):
    a, b, c, d = matrix
    return 1 if pow(a*d-b*c, (q-1)//2, q) == 1 else -1


def letters(q):
    i, j = next((i, j) for i, j in product(range(q), repeat=2)
                if (i*i+2*j*j+10) % q == 0)
    u = (0, -2, 1, 0)
    v = (i, 2*j, j, -i)
    e = linear(q, (-2, IDENTITY), (3, u), (1, v))
    f = linear(q, (-10, IDENTITY), (-5, u), (1, v))
    e = linear(q, (pow(4, -1, q), e))
    f = linear(q, (pow(4, -1, q), f))
    pi = multiply(q, f, inverse(q, e))
    assert multiply(q, pi, pi) == linear(q, (-5, IDENTITY))
    return u, v, e, f, pi


def shell(q):
    roots = defaultdict(list)
    for x in range(q):
        roots[x*x % q].append(x)
    points = [(x, u, v) for u, v in product(range(q), repeat=2)
              for x in roots.get((8-12*u*u+8*u*v-3*v*v) % q, ())]
    assert len(points) == q*(q+(1 if (-10) % q in roots else -1))
    assert sum(u == v == 0 for _, u, v in points) == 2
    u0, v0, e, f, pi = letters(q)
    axis = multiply(q, u0, v0)
    inv_pi = inverse(q, pi)
    images = []
    for x, u, v in points:
        spin = linear(q, (2*x, IDENTITY), (2*u+v, u0), (2*u-v, v0))
        pure = multiply(q, spin, axis)
        images.append(multiply(q, multiply(q, pi, pure), inv_pi))
    index = {point: i for i, point in enumerate(points)}
    half = pow(2, -1, q)
    steps = []
    for sign, letter in ((-1, e), (1, f)):
        back = inverse(q, letter)
        permutation = []
        for point, image in zip(points, images):
            x, u, v = point
            raw = (x-6*sign*u+2*sign*v, sign*v, -x-2*sign*u+2*sign*v)
            dest = index[tuple(half*t % q for t in raw)]
            assert multiply(q, multiply(q, letter, image), back) == images[dest]
            permutation.append(dest)
        assert len(set(permutation)) == len(points)
        steps.append(permutation)
    return steps


def parity_orbit(first, second):
    width = len(second[0])
    size = len(first[0])*width
    seen = bytearray(2*size)
    queue = [0]
    seen[0] = 1
    for state in queue:
        parity, pos = divmod(state, size)
        i, j = divmod(pos, width)
        for letter in range(2):
            dest = (parity ^ letter)*size+first[letter][i]*width+second[letter][j]
            if not seen[dest]:
                seen[dest] = 1
                queue.append(dest)
    assert len(queue) == 2*size
    return len(queue)


def positive_definite(matrix):
    """Fraction-free symmetric elimination with Sylvester's criterion."""
    previous = 1
    for k, row in enumerate(matrix):
        pivot = row[k]
        if pivot <= 0:
            return False
        for i in range(k+1, len(matrix)):
            for j in range(i, len(matrix)):
                value = (pivot*matrix[i][j]-row[i]*row[j])//previous
                matrix[i][j] = value
        previous = pivot
    return True


def graph():
    q = 7
    _, _, e, f, pi = letters(q)
    zeta = linear(q, (2, IDENTITY), (3, e), (2, f), (1, multiply(q, e, f)))
    second = multiply(q, f, inverse(q, pi))
    assert character(q, e) == 1 and character(q, f) == -1

    def step(g, x):
        return project(q, multiply(q, g, x))

    edges = [IDENTITY]
    found = set(edges)
    for g in edges:
        for x in (e, second):
            h = step(g, x)
            if h not in found:
                found.add(h)
                edges.append(h)
    assert len(edges) == 168
    vertex = {}
    for g in edges:
        if g not in vertex:
            h = step(g, zeta)
            j = step(h, zeta)
            assert step(j, zeta) == g and len({g, h, j}) == 3
            vertex[g] = vertex[h] = vertex[j] = len(vertex)//3
    assert len(vertex) == 168
    back = inverse(q, e)
    head_tail = {g: (vertex[g], vertex[step(g, back)]) for g in edges}
    arcs = Counter(head_tail.values())
    assert len(arcs) == 168
    adjacency = [[arcs[i, j] for j in range(56)] for i in range(56)]
    for g, (head, tail) in head_tail.items():
        assert arcs[tail, head] == 1
        successors = {head_tail[step(g, x)] for x in (e, second)}
        assert successors == {(i, head) for i in range(56) if adjacency[i][head] and i != tail}
    square = [[sum(a*b for a, b in zip(left, right)) for right in adjacency]
              for left in adjacency]
    test = [[8*(i == j)+1-value for j, value in enumerate(row)]
            for i, row in enumerate(square)]
    assert positive_definite(test)
    return len(edges), len(adjacency)


if __name__ == "__main__":
    print("Oriented edges and vertices", graph())
    first, second = shell(7), shell(31)
    singleton = ([0], [0])
    print("Parity orbit sizes", parity_orbit(first, singleton),
          parity_orbit(second, singleton), parity_orbit(first, second))
    _, _, minus, plus, _ = letters(11)
    assert character(11, minus) == character(11, plus) == -1
    print("Nonsquare-two determinant period", 2)
