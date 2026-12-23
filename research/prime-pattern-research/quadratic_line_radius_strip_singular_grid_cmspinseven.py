"""Finite signed-shell and dyadic phase certificates at 7, 17 and 23."""

from collections import Counter
from itertools import product

from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin


PRIMES = (7, 17, 23)
MODULUS = 7*17*23
SIGNS = (1, -1)
IDENTITY = (1, 0, 0, 0, 1, 0, 0, 0, 1)


def multiply(g, e, q):
    """Left multiply by the signed transition, dividing each row by two."""
    h = (q+1)//2
    a, b, c, d, f, g2, j, k, l = g
    return (
        (h*a+e*(j-3*d)) % q, (h*b+e*(k-3*f)) % q, (h*c+e*(l-3*g2)) % q,
        e*h*j % q, e*h*k % q, e*h*l % q,
        (e*(j-d)-h*a) % q, (e*(k-f)-h*b) % q, (e*(l-g2)-h*c) % q,
    )


def shell_check(q):
    elements = [IDENTITY]
    index = {IDENTITY: 0}
    character = [1]
    size = q*(q*q-1)
    plus, minus = [-1]*size, [-1]*size
    for i, g in enumerate(elements):
        for sign, prev in ((1, plus), (-1, minus)):
            image = multiply(g, sign, q)
            j = index.get(image)
            if j is None:
                j = len(elements)
                index[image] = j
                elements.append(image)
                character.append(-sign*character[i])
            assert character[j] == -sign*character[i] and prev[j] == -1
            prev[j] = i
    assert len(elements) == size
    reflection = (1, 0, 0, 0, q-1, 0, 0, 0, q-1)
    assert character[index[reflection]] == -1
    shell = {(x, u, v) for x, u, v in product(range(q), repeat=3)
             if (x*x + 12*u*u - 8*u*v + 3*v*v - 8) % q == 0}
    orbit = {tuple((g[i]-g[i+1]-g[i+2]) % q for i in (0, 3, 6)) for g in elements}
    assert orbit == shell
    axes = sorted(x for x, u, v in shell if u == v == 0)
    assert len(axes) == 2
    transitions = list(zip(plus, minus))
    counts = [1] + [0]*(size-1)
    first = 0
    for n in range(1, 41):
        counts = [counts[i] + counts[j] for i, j in transitions]
        if not first and min(counts):
            first = n
    assert sum(counts) == 1 << 40
    assert 2000*size*min(counts) > 1999*(1 << 40)
    print("Group", q, size, "shell", len(shell), "axes", axes, "first", first,
          "min/max", min(counts), max(counts))


def advance(state, sign):
    """One step on the low dyadic digits and the normalized odd shell."""
    x, u, v, a, b, c = state
    h = (MODULUS+1)//2
    return ((x + 2*sign*(v-3*u)) % 64, sign*v % 64, (2*sign*(v-u)-x) % 64,
            (h*a + sign*(c-3*b)) % MODULUS, sign*h*c % MODULUS,
            (sign*(c-b)-h*a) % MODULUS)


def folded(word):
    return spin((-word[0],) + word[1:-1] + (-word[-1],), False)


def compare(lo, hi):
    logs = {pow(5, j, 64): j for j in range(16)}
    stats = Counter()
    for r in range(lo, hi+1):
        prefixes = []
        for word in product(SIGNS, repeat=r):
            state = (1, -1, -1, 1, -1, -1)
            for sign in word:
                state = advance(state, sign)
            prefixes.append((word, state))
        for length in (1, 2):
            for suffix in product(SIGNS, repeat=length):
                measured, reference = Counter(), Counter()
                base = logs[folded(prefixes[0][0]+suffix)[1] % 64]
                for word, state in prefixes:
                    complete = word + suffix
                    for sign in suffix:
                        state = advance(state, sign)
                    x, _, _, a, b, c = state
                    t, z, v = folded(complete)
                    assert x == z % 64 and a*pow(2, r+length, MODULUS) % MODULUS == z % MODULUS
                    assert (logs[x] - base - word.count(-1)) % 2 == 0
                    stats["words"] += 1
                    stats["wrong flips"] += spin(complete, False)[1] % 64 != x
                    for q in PRIMES:
                        axis = b % q == c % q == 0
                        content = t % q == v % q == 0
                        assert axis == content
                        stats["axis hits", q] += axis
                        stats["wrong norm", q] += ((8-a*a) % q == 0) != axis
                        measured[logs[x], q, axis] += 1
                        reference[logs[z % 64], q, content] += 1
                for m in range(4, 0, -1):
                    assert measured == reference
                    stats["residue tests"] += len(PRIMES)*(1 << m)
                    if r == 10 and m == 3 and suffix == (1,):
                        print("Example at zero", [measured[0, q, True] for q in PRIMES],
                              "out of", measured[0, 7, True] + measured[0, 7, False])
                    measured, reference = (coarsen(c, m) for c in (measured, reference))
    print("Prefix range", lo, hi, dict(stats))


def coarsen(counts, m):
    result = Counter()
    for (y, q, axis), count in counts.items():
        result[y % (1 << (m-1)), q, axis] += count
    return result


def phases():
    stats = Counter()
    for d in range(2, 7):
        width = 1 << (d-1)
        words = list(product(SIGNS, repeat=d-1))
        log = {pow(5, j, 16*width): j for j in range(4*width)}
        for middle in ((), words[-1]):
            rows = [[log[folded((1,) + a + middle + b + (-1,))[1] % (16*width)]
                     for b in words] for a in words]
            for i, row in enumerate(rows):
                for other in rows[:i]:
                    delta = [(x-y) % (4*width) for x, y in zip(row, other)]
                    if middle:
                        assert len({t % (2*width) for t in delta}) == 1
                        stats["nonadjacent"] += 1
                    else:
                        counts = Counter(t % (2*width) for t in delta)
                        assert all(v == counts[t ^ width] for t, v in counts.items())
                        high = Counter(delta)
                        stats["adjacent"] += 1
                        stats["extra bit"] += any(v != high[t ^ (2*width)] for t, v in high.items())
    print("Phase rows", dict(stats))


if __name__ == "__main__":
    for prime in PRIMES:
        shell_check(prime)
    compare(4, 7)
    compare(8, 10)
    phases()
