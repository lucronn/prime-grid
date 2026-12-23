"""Compare rooted products, marked plane transport and directed class neighbors."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinclass import all_classes
from quadratic_line_radius_strip_singular_grid_cmspinmove import direct
from quadratic_line_radius_strip_singular_grid_cmspintheta import prime_powers, reduced


# Action on the determinant-ten lattice, with common denominator eight.
ACTION = {
    -1: ((-6, 3, -5), (-6, -1, 15), (2, 3, 3)),
    1: ((2, -5, -5), (10, 3, -5), (2, -1, 7)),
}


def scaled(values, divisor):
    assert all(value % divisor == 0 for value in values)
    return tuple(value // divisor for value in values)


def act(letter, vector, extra=1):
    t, a, b = vector
    result = tuple(x*t+y*a+z*b for x, y, z in ACTION[letter])
    return scaled(result, 8*extra)


def integral(vector):
    t, a, b = vector
    return (a-b) % 4 == 0 and (t-a) % 2 == 0


def norm(vector):
    t, a, b = vector
    assert integral(vector)
    return (2*t*t+a*a+5*b*b)//8


def embedded(u, v):
    """Return the signed shell and form by taking minors and the Gram matrix."""
    t, a, b = u
    s, x, y = v
    r, w = scaled((a*s-t*x, b*s-t*y), 2)
    # The opposite branch may put a different root axis in the odd position.
    c = Fraction(a*y-b*x, 8)
    middle, = scaled((2*t*s+a*x+5*b*y,), 4)
    return (r, -w, c), (norm(u), middle, norm(v))


def marked(shell):
    r, w, c = shell
    g = gcd(r, w)
    a, h = r//g, -w//g
    leading = (a*a+5*h*h)//2
    b = -2*c*a*pow(h, -1, leading) % leading
    if b % 2 == 0:
        b = leading if b == 0 else b-leading
    x, y = scaled((a*b-10*c*h, h*b+2*c*a), leading)
    return (0, 2*a, 2*h), (g, x, y)


def exchange(u, v, letter):
    """Find the neighbor by lattice membership alone, independently of the trace."""
    first = act(letter, tuple(2*x for x in u))
    options = []
    for k in range(4):
        vector = tuple(y+k*x for x, y in zip(u, v))
        if norm(vector) % 4:
            continue
        if (2*vector[0]-vector[1]-vector[2]) % 8 == 0:
            options.append(act(letter, vector, 2))
    second, = options
    return embedded(first, second)


def neighbor(form, z):
    """One proper-class step with no shell data."""
    a, b, c = form
    if a % 2 == 0:
        if c % 2:
            a, b, c = c, -b, a
        else:
            a, b = a+b+c, b+2*c
    k = ((z-b)//2 * pow(a, -1, 4)) % 4
    last, = scaled((c+k*b+k*k*a,), 4)
    return reduced(4*a, b+2*k*a, last)[0]


def class_fibers(n, stats):
    """Enumerate the entire marked-plane prediction, including unoccupied classes."""
    expected = Counter()
    periods = {}
    bound = isqrt((4 << n)-1)
    for z in range(1-4*((bound+1)//4), bound+1, 4):
        delta = (4 << n)-z*z
        factors = prime_powers(delta)
        chain = [reduced(1 << q, -z, 1 << (n-q))[0] for q in range(n+1)]
        periods[z] = chain[1:].index(chain[0])+1
        for form in all_classes(delta):
            a, b, c = form
            value = next(a+b*j+c*j*j for j in range(delta)
                         if gcd(a+b*j+c*j*j, delta) == 1)
            stats["classes"] += 1
            if all(pow(-5*value, (p-1)//2, p) == 1 for p, _ in factors):
                expected[z, form] = 1 << (len(factors)-1)
                stats["occupied"] += 1
    return expected, periods


def right(word, count=1):
    return word[-count:]+word[:-count]


def replay(n, stats):
    expected, periods = class_fibers(n, stats)
    by_word = {}
    roots = set()
    for prefix in product((-1, 1), repeat=n-1):
        word = prefix+((1 if prefix.count(1) % 2 else -1),)
        z, shell = direct(word)
        stats["words"] += 1
        if gcd(*shell) != 1:
            stats["imprimitive"] += 1
            continue
        r, w, c = shell
        assert (w+2*c+z) % 4 == (r-3*w-4*c) % 8 == 0
        assert (z, shell) not in roots
        roots.add((z, shell))
        u, v = marked(shell)
        recovered, form = embedded(u, v)
        assert recovered == shell
        a, b, last = form
        assert 4*a*last-b*b == (4 << n)-z*z
        proper = reduced(*form)[0]
        by_word[word] = z, shell, proper
        expected[z, proper] -= 1
        stats["primitive"] += 1
        stats["zero" if not c else "positive" if c > 0 else "negative"] += 1
        stats["even leading"] += proper[0] % 2 == 0
        stats["nonfundamental"] += any(e > 1 for _, e in prime_powers((4 << n)-z*z))
        stats["g > 1"] += gcd(r, w) > 1
    assert all(count == 0 for count in expected.values())

    for word, (z, shell, proper) in by_word.items():
        z1, target, target_form = by_word[right(word)]
        u, v = marked(shell)
        moved, form = exchange(u, v, word[-1])
        assert z == z1 and moved == target and reduced(*form)[0] == target_form
        assert (form[1]-z) % 8 == 0
        assert neighbor(proper, z) == target_form
        assert neighbor(target_form, -z) == proper
        stats["wrong direction"] += neighbor(proper, -z) != target_form
        other, other_form = exchange(u, v, -word[-1])
        assert other_form == form
        stats["wrong letter"] += other != target
        stats["wrong axis"] += other[2].denominator != 1
        if shell[2] == 0:
            final = by_word[right(word, n//2)][2]
            assert proper[0] == 1 and final == reduced(2, -z, 1 << (n-1))[0]
            stats["final sign"] += final != reduced(2, z, 1 << (n-1))[0]

    unseen = set(by_word)
    while unseen:
        word = unseen.pop()
        z = by_word[word][0]
        classes = set()
        current = word
        for _ in range(periods[z]):
            if current != word:
                unseen.remove(current)
            classes.add(by_word[current][2])
            current = right(current)
        assert current == word and len(classes) == periods[z]
        stats["cycles"] += 1
        stats["short"] += periods[z] < n
        stats["no palindrome"] += all(a > 1 for a, _, _ in classes)


if __name__ == "__main__":
    for lengths in ((3, 5, 7, 9, 11), (13,)):
        sample = Counter()
        for length in lengths:
            replay(length, sample)
        print(lengths, dict(sample))
