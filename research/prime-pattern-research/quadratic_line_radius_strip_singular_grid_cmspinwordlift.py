"""Lift one whole real continued-fraction period and pull back its signed odd labels."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspindivstrip import chi
from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinpanels import log_table
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


MATRICES = {
    "A": (1, 1, 0, 1),
    "B": (1, 0, 1, 1),
    "H": (2, 0, 0, 1),
    "J": (1, 0, 0, 2),
    "C": (2, 0, 1, 1),
    "E": (1, 1, 0, 2),
}
RULE = {
    ("H", "A"): ("AA", "H"),
    ("H", "B"): ("", "C"),
    ("J", "A"): ("", "E"),
    ("J", "B"): ("BB", "J"),
    ("C", "A"): ("AB", "J"),
    ("C", "B"): ("B", "H"),
    ("E", "A"): ("A", "J"),
    ("E", "B"): ("BA", "H"),
}


def multiply(left, right):
    a, b, c, d = left
    x, y, z, w = right
    return a*x+b*z, a*y+b*w, c*x+d*z, c*y+d*w


def matrix(word):
    value = (1, 0, 0, 1)
    for letter in word:
        value = multiply(value, MATRICES[letter])
    return value


def cycle(scale):
    """Determine the word from the signs of the norms, independently of RULE."""
    bound = 2*scale*scale
    d, e, z = 1, bound, 0
    letters, data = [], []
    while True:
        data.append((d, e, z))
        c = d-e-2*z
        if c < 0:
            letters.append("A")
            e, z = -c, z-d
        else:
            assert c > 0
            letters.append("B")
            d, z = c, z+e
        assert d*e+z*z == bound
        if z == 0 and d == 1:
            return "".join(letters), data


def records(scale, stats):
    word, old = cycle(scale)
    doubled, new = cycle(2*scale)
    assert word == word[::-1]
    residue = "H"
    pieces = []
    odd = {}
    offset = 0
    for letter, (d, e, z) in zip(word, old, strict=True):
        transition = residue, letter
        output, residue = RULE[transition]
        assert new[offset][2] % 2 == 0
        if len(output) == 2:
            if output == "AA":
                triple = d, 4*e+4*z-d, 2*z-d
            elif output == "BB":
                triple = 4*d-4*z-e, e, 2*z+e
            elif output == "AB":
                triple = d-e+2*z, e-d+2*z, -d-e
            else:
                assert output == "BA"
                triple = d-e-2*z, e-d-2*z, d+e
            assert triple == new[offset+1] and triple[2] % 2
            odd[offset+1] = triple, output
            stats[output] += 1
        pieces.append(output)
        offset += len(output)
    first = "".join(pieces)
    assert residue == "E" and doubled == first+"A"+first[::-1]
    assert set(odd) == {i for i in range(1, offset+1) if new[i][2] % 2}
    assert {t for t in new if t[2] % 4 == 1} == {
        (d, e, z if z % 4 == 1 else -z) for (d, e, z), _ in odd.values()
    }
    stats["input"] += len(word)
    stats["doubled"] += len(doubled)
    for (d, e, z), output in odd.values():
        yield d, e, z if z % 4 == 1 else -z, output


def compare(k, stats):
    scale = 2 << k
    bound = 8*scale**2
    rows = set()
    primitive, surrogate, ordinary = Counter(), Counter(), Counter()
    unfiltered, unmixed = Counter(), Counter()
    for d, e, z, output in records(scale, stats):
        n = bound-z*z
        assert d % 8 == 1 and e % 8 == 7 and d*e == n
        assert (z, d) not in rows
        rows.add((z, d))
        g = gcd(d, e)
        weight = chi(d)*prod(1-chi(p) for p, _ in factors(g))
        unfiltered[z] += weight
        if n % 5 in (2, 3):
            assert chi(d) == chi(e)
            primitive[z] += weight
            surrogate[z] += chi(d)*(g == 1)
            ordinary[z] += chi(d)
            unmixed[z] += weight*(output in ("AA", "BB"))
            stats["selected"] += 1
            stats["large d"] += d > e
            stats["shared prime"] += g > 1

    truth = Counter()
    for signs in product((1, -1), repeat=k+1):
        u, z, v = spin(signs, False)
        truth[z] += gcd(u, v) == 1
        stats["words"] += 1
    labels = []
    for t in range(1, isqrt(bound)+1, 2):
        z = t if t % 4 == 1 else -t
        labels.append(z)
        for d in divisors(bound-z*z):
            if d % 8 == 1:
                rows.remove((z, d))
        assert primitive[z] == truth[z] and (truth[z]-surrogate[z]) % 2 == 0
        stats["labels"] += 1
        stats["selector errors"] += unfiltered[z] != truth[z]
        stats["mixed errors"] += unmixed[z] != truth[z]
        stats["ordinary bit errors"] += (ordinary[z]-truth[z]) % 2
    assert not rows

    logs = log_table(k+2)
    for j in range(1, k+3):
        stride = 2 << j
        parents = 1 << (j-1)
        direct, lifted = Counter(), Counter()
        for z in labels:
            y = logs[z % (8*scale)]
            parent = y % parents
            direct[parent] += (1-2*(y//parents % 2))*truth[z]
            index = (z-pow(5, parent, 2*stride))//stride
            lifted[parent] += (1-2*(index % 2))*primitive[z]
        assert direct == lifted
        stats["parents"] += parents


def residuals():
    for (residue, letter), (word, after) in RULE.items():
        assert matrix(residue+letter) == matrix(word+after)
    count = 0
    for scale in (2, 4, 8, 16, 32):
        period = matrix(cycle(scale)[0])
        for m in range(1, 10):
            modulus = 1 << m
            c, d = 0, 1
            ratios = set()
            a0, b0, c0, d0 = period
            for _ in range(modulus):
                ratios.add(c*pow(d, -1, modulus) % modulus)
                c, d = (c*a0+d*c0) % modulus, (c*b0+d*d0) % modulus
            assert len(ratios) == modulus and c == 0
            count += len(ratios)
    print("Local matrix identities and residual classes", len(RULE), count)


if __name__ == "__main__":
    residuals()
    for lower, upper in ((1, 5), (6, 10)):
        totals = Counter()
        for k in range(lower, upper+1):
            compare(k, totals)
        print(lower, upper, dict(totals))
