"""Reversible spin-product rotations and direct lifting of specified cut edges."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmcycle import IDENTITY, matmul
from quadratic_line_radius_strip_singular_grid_cmspinjoin import ideal_count, raw_labels, spin


ROTATION = {
    -1: ((6, 30, -40), (6, -2, 24), (1, -3, -12)),
    1: ((14, -10, -40), (-2, 6, -40), (1, 5, 4)),
}


def apply(matrix, vector, denominator):
    r, w, c = vector
    values = tuple(a*r+b*w+d*c for a, b, d in matrix)
    assert all(x % denominator == 0 for x in values)
    return tuple(x//denominator for x in values)


def letter(vector):
    r, w, c = vector
    return 1 if (3*w-r-4*c) & 8 else -1


def rotate(vector):
    return apply(ROTATION[letter(vector)], vector, 16)


def reflect(vector):
    r, w, c = vector
    return r, w, -c


def jump_matrix(vector, count):
    if not count:
        return IDENTITY
    mask = (1 << (4*count))-1
    reduced = tuple(x & mask for x in vector)
    if count == 1:
        return ROTATION[letter(reduced)]
    first = count//2
    left = jump_matrix(reduced, first)
    middle = apply(left, reduced, 1 << (4*first))
    right = jump_matrix(middle, count-first)
    return matmul(right, left)


def direct(word):
    """Right-multiply in the basis 1,e,f,ef without using the rotation formulas."""
    a, b, g, c = 1, 0, 0, 0
    for sign in word:
        if sign == -1:
            a, b, g, c = -2*b+10*c, a-b-5*g+5*c, -g+2*c, -g
        else:
            a, b, g, c = -10*g, -10*c, a-5*g, b-5*c
    factor = 5**(word.count(1)//2)
    z = 2*a-b-5*g+5*c
    if z//factor % 4 != 1:
        factor = -factor
    return z//factor, ((3*b-5*g-5*c)//factor, (b+g-3*c)//factor, c//factor)


def shell(n):
    for z, delta in raw_labels(n):
        bound = isqrt(delta//20)
        for c in range(-bound, bound+1):
            rest = 2*delta-40*c*c
            limit = isqrt(rest//5)
            for w in range(-limit, limit+1):
                square = rest-5*w*w
                root = isqrt(square)
                if root*root == square:
                    for r in (-root, root):
                        if (2*z-r+5*w) % 8 == (3*w-r+4*c) % 8 == 0:
                            yield z, (r, w, c)


def test_shell(n):
    words = {}
    errors = 0
    for prefix in product((-1, 1), repeat=n-1):
        word = prefix+((1 if prefix.count(1) % 2 else -1),)
        z, vector = direct(word)
        assert letter(vector) == word[-1]
        assert (z, rotate(vector)) == direct(word[-1:]+word[:-1])
        assert (z, reflect(vector)) == direct(word[::-1])
        short = tuple(x % 8 for x in vector)
        errors += letter(short) != word[-1]
        words[z, vector] = word
    assert len(words) == 1 << (n-1)
    assert set(words) == set(shell(n))
    return len(words), errors


def normalize(vector):
    t, a, b = vector
    if (not a and not b and t < 0) or t % 4 == 3:
        return -t, -a, -b
    return vector


def wrap(vector, sign, inverse=False):
    h, d = (3, 1) if sign == -1 else (-5, 5)
    k = -1 if inverse else 1
    matrix = ((2*d-8, k*h, k*5), (-2*k*h, 8-h*h//d, -5*h//d),
              (-2*k, -h//d, 8-5//d))
    return normalize(apply(matrix, vector, 16 if inverse else 4))


def outside(vector):
    _, a, b = vector
    return 1 if (3*b-a) & 8 else -1


def move(first, second):
    sign = outside(second)
    return wrap(first, sign), wrap(second, sign, True)


def join(first, second, q):
    t, a, b = first
    s, x, y = second
    z = (2*t*s-a*x-5*b*y)//4
    c = (a*y-b*x)//8
    sign = -1 if q == 1 else 1
    vector = (sign*(t*x+s*a)//2, sign*(t*y+s*b)//2, sign*c)
    return (sign*z, t, s, c), vector


def valid(a, b, delta):
    return a % 4 == 1 and b % 4 == 3 and a*a+5*b*b == 2*delta


def projections(h, value, delta):
    # Solve h*a+5*b=value on the ellipse of norm 2*delta.
    rem = (h*h+5)*2*delta-value*value
    if rem < 0 or rem % 5:
        return
    root = isqrt(rem//5)
    if 5*root*root != rem:
        return
    for diff in {root, -root}:
        b, tail = divmod(value-h*diff, h*h+5)
        if not tail:
            yield diff+h*b, b


def candidates(p, q, source, dest):
    z, t, s, c = source
    _, new_t, new_s, _ = dest
    left, right = (4 << p)-t*t, (4 << q)-s*s
    m = t*s-2*z
    for eta in (-1, 1):
        for sign, h in ((-1, 3), (1, -5)):
            first = (h+3)*t+4*eta*new_t
            second = -(h+3)*s-16*eta*(-1 if q == 3 else 1)*new_s
            if p == 0:
                for x, y in projections(h, second, right):
                    yield sign, (t, 0, 0), (s, x, y)
                continue
            if c:
                diff, tail = divmod(left*second-m*first, 20*c)
                if tail or first*first+5*diff*diff != 2*left*(h*h+5):
                    continue
                b, tail = divmod(first-h*diff, h*h+5)
                if tail:
                    continue
                options = ((diff+h*b, b),)
            else:
                options = projections(h, first, left)
            for a, b in options:
                x, r = divmod(m*a-20*c*b, left)
                y, r2 = divmod(m*b+4*c*a, left)
                if not r and not r2:
                    yield sign, (t, a, b), (s, x, y)


def lift(p, q, source, dest):
    z, t, s, c = source
    solutions = set()
    for sign, first, second in candidates(p, q, source, dest):
        if p and not valid(*first[1:], (4 << p)-t*t):
            continue
        if not valid(*second[1:], (4 << q)-s*s) or sign != outside(second):
            continue
        if join(first, second, q)[0] != source:
            continue
        if join(*move(first, second), q-2)[0] == dest:
            solutions.add((first, second))
    assert len(solutions) <= 1
    return solutions


def rational_lift(p, q, source, dest):
    """Use the nonzero determinants in (6) through (8) before testing integrality."""
    z, t, s, c = source
    _, new_t, new_s, new_c = dest
    delta = -1 if q == 3 else 1
    norm = (4 << (p+q))-z*z
    left, right = (4 << p)-t*t, (4 << q)-s*s
    m = t*s-2*z
    for sign, h in ((-1, 3), (1, -5)):
        a0 = h+3
        j = 16*delta*new_c+2*a0*c
        base = 2*(s*new_t-4*delta*t*new_s)
        if 5*j*j+base*base != 2*(26-2*a0)*(norm-20*c*c):
            continue
        for eta in (-1, 1):
            l1 = a0*t+4*eta*new_t
            l2 = -a0*s-16*eta*delta*new_s
            if right*l1*l1-2*m*l1*l2+left*l2*l2 != 2*(left*right-m*m)*(h*h+5):
                continue
            k = eta*base
            r, w = (5*j+h*k)//(h*h+5), (k-h*j)//(h*h+5)
            a, b = (r*l1+20*c*t)//k, (w*l1-4*h*c*t)//k
            x, y = (2*r-s*a)//t, (2*w-s*b)//t
            first, second = (t, a, b), (s, x, y)
            if not (valid(a, b, left) if p else first == (2, 0, 0)):
                continue
            if not valid(x, y, right) or outside(second) != sign:
                continue
            if join(first, second, q)[0] == source and join(*move(first, second), q-2)[0] == dest:
                return first, second
    return None


@cache
def side(half, odd):
    return spin(half, odd) if half or odd else (2, 0, 0)


def test_moves(k, stats):
    n = 2*k+1
    states = [(word, direct(word+(-1,)+word[::-1])) for word in product((-1, 1), repeat=k)]
    for i in range(k+1):
        p, q = 2*i, n-2*i
        edges = defaultdict(set)
        weights = Counter()
        counts = defaultdict(set)
        for word, (z, initial) in states:
            first = side(word[:i][::-1], False)
            second = side(word[i:], True)
            source, vector = join(first, second, q)
            assert source[0] == z and gcd(*initial) == gcd(*vector)
            assert apply(jump_matrix(initial, i), initial, 1 << (4*i)) == vector
            _, t, s, c = source
            link = (z, t, s, abs(c))
            weights[link] += 1
            counts[link].add(gcd(*vector))
            stats["cuts"] += 1
            if q == 1:
                continue
            target = side(word[:i+1][::-1], False), side(word[i+1:], True)
            assert outside(second) == word[i]
            assert move(first, second) == target
            assert move(*target[::-1]) == (second, first)
            dest, next_vector = join(*target, q-2)
            assert rotate(vector) == next_vector
            assert reflect(rotate(reflect(next_vector))) == vector
            stats["wrong letter"] += wrap(first, -word[i]) != target[0]
            stats["moves"] += 1
            if n <= 21:
                edges[source, dest].add((first, second))
        stats["mixed content"] += sum(len(values) > 1 for values in counts.values())
        if p:
            for (z, t, s, c), number in weights.items():
                m = t*s-2*(-z if q == 1 else z)
                g = gcd((4 << p)-t*t, (4 << q)-s*s, m, 4*c)
                assert number*(1+(not c)) == ideal_count(g)
                stats["zero cross"] += not c
                stats["nontrivial square"] += g > 1 and isqrt(g)**2 == g
                stats["nonsquare"] += isqrt(g)**2 != g
        for (source, dest), lifts in edges.items():
            assert lift(p, q, source, dest) == lifts
            assert rational_lift(p, q, source, dest) in lifts
            shifted = dest[:3]+(dest[3]+1,)
            assert not lift(p, q, source, shifted)
            assert rational_lift(p, q, source, shifted) is None
            stats["edges"] += 1
            stats["repeated edge"] += len(lifts) > 1


if __name__ == "__main__":
    print("Shell sizes and selector errors", [test_shell(n) for n in range(3, 12, 2)])
    for start, stop in ((1, 8), (9, 10), (11, 12)):
        stats = Counter()
        for half in range(start, stop+1):
            test_moves(half, stats)
        print("Half-lengths", start, stop, dict(stats))
