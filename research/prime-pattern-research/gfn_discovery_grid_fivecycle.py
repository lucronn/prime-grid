"""Check rational degree-five filters, including the odd Frobenius coset."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import factorial, isqrt, lcm, log2, prod

from flint import fmpz_poly, nmod_poly

from structure import progression_primes


def compose(a, b):
    return tuple(a[i] for i in b)


def generated_order(generators):
    """Return zero for an intransitive tuple."""
    identity = tuple(range(5))
    seen = {identity}
    todo = [identity]
    while todo:
        p = todo.pop()
        for generator in generators:
            result = compose(generator, p)
            if result not in seen:
                seen.add(result)
                todo.append(result)
    return len(seen) if len({p[0] for p in seen}) == 5 else 0


def branch_tuples(classes):
    """Conjugate the first branch cycle to a fixed representative."""
    groups = {}
    for p, cycle in classes.items():
        groups.setdefault(cycle, []).append(p)
    for indices in ((4, 4), (4, 2, 2), (2, 2, 2, 2), (3, 3, 2)):
        pattern = [{2: (1, 2, 2), 3: (1, 4), 4: (5,)}[i] for i in indices]
        counts = Counter()
        first = groups[pattern[0]][0]
        for others in product(*(groups[t] for t in pattern[1:-1])):
            current = first
            for p in others:
                current = compose(current, p)
            # The forced last permutation is the inverse, with the same cycle type.
            if classes[current] == pattern[-1]:
                counts[generated_order((first,)+others)] += 1
        assert counts and max(counts) < 60
        print("Indices, generated orders (0 intransitive)", indices, dict(counts))


def character_table():
    """Recover every class from the root count and discriminant sign."""
    table = {}
    totals = Counter()
    frequencies = Counter()
    classes = {}
    traces = {}
    for perm in permutations(range(5)):
        remaining = set(range(5))
        lengths = []
        while remaining:
            start = remaining.pop()
            length = 1
            point = perm[start]
            while point != start:
                remaining.remove(point)
                point = perm[point]
                length += 1
            lengths.append(length)
        lengths = tuple(sorted(lengths))
        classes[perm] = lengths
        sign = (-1)**(5-len(lengths))
        roots = lengths.count(1)
        pairs = roots*(roots-1)//2+lengths.count(2)
        standard = roots-1
        wedge = (standard**2-sum(perm[perm[i]] == i for i in range(5))+1)//2
        residual = pairs-roots
        # Twice the two character values avoids fractional coefficients.
        first = 2-2*standard+wedge+(1-sign)*residual
        second = 2-(1+sign)*standard+wedge-(1-sign)*residual
        alternate = 1-residual+sign*residual-sign
        assert alternate == 4*int(lengths == (1, 4))
        assert (first > 0) == (roots == 0)
        assert (second > 0) == (pairs == 0)
        assert 0 <= min(first, second) <= max(first, second) <= 6
        entry = lengths, first, second
        assert table.setdefault((roots, sign), entry) == entry
        totals[sign, 1] += first
        totals[sign, 2] += second
        frequencies[lengths] += 1
        traces[perm] = standard, sign*standard, wedge, residual, sign*residual
    assert len(table) == 7 and sorted(totals.values()) == [120]*4
    print("Class sizes", sorted(frequencies.items()))
    costs = {}
    refined = {}
    for p, lengths in classes.items():
        order = lcm(*lengths)
        power = tuple(range(5))
        totals = [0]*5
        for _ in range(order):
            totals = [v+t for v, t in zip(totals, traces[power])]
            power = compose(power, p)
        assert all(v % order == 0 for v in totals)
        codims = [dim-v//order for dim, v in zip((4, 4, 6, 5, 5), totals)]
        twice = sum(codims)+max(0, codims[0]-codims[1])
        assert twice % 2 == 0 and twice//2 <= 2*(5-len(lengths))+4
        costs[lengths] = twice//2
        v, _, wedge, residual, twisted = codims
        first = (2*v+wedge+residual+twisted)//2
        alternate = residual+twisted+(5-len(lengths)) % 2
        restricted = max(v+wedge//2, v+residual) if len(lengths) % 2 else 0
        refined[lengths] = first, alternate, restricted
    print("Maximum local weights", sorted(costs.items()))
    for signature in ((4, 1, 3), (4, 2, 2)):
        options = [[cycle for cycle in refined if 5-len(cycle) == i] for i in signature]
        for types in product(*options):
            sums = [sum(values) for values in zip(*(refined[t] for t in types))]
            assert sums[2] <= 20 and (signature[1] == 2 or max(sums[:2]) <= 25)
    branch_tuples(classes)
    return table


def branch_form(a, c):
    """Recover Disc_t(A-yC) over Z by forward differences."""
    assert a.degree() == 5 and c.degree() < 5
    values = []
    for y in range(9):
        fiber = a-y*c
        disc, remainder = divmod(int(fiber.resultant(fiber.derivative())), int(a[5]))
        assert not remainder
        values.append(disc)
    delta = fmpz_poly()
    falling = fmpz_poly([1])
    for j in range(9):
        leading, remainder = divmod(values[0], factorial(j))
        assert not remainder
        delta += leading*falling
        falling *= fmpz_poly([-j, 1])
        values = [b-a for a, b in zip(values, values[1:])]
    return delta


def squarefree_certificate(a, c, delta):
    assert delta.degree() == 8
    return int(a[5]**(5-c.degree())*a.resultant(c)*delta.resultant(delta.derivative()))


def height_certificate(level):
    size = 1 << level
    bound = ((size-27)**2-1)//48**2
    qs = progression_primes(2*size, bound)
    assert len(qs) == len(set(qs))
    for q in qs:
        assert 48**2*q < (size-27)**2 and (q-1) % (2*size) == 0
        assert q-1 < (2*size)**2 and all(q % t for t in range(3, isqrt(q)+1, 2))
        assert any(pow(a, (q-1)//2, q) == q-1 for a in range(2, 128))
    total = prod(qs)
    constant = 8**8*Fraction(220**4, 125)**14
    bits = 0
    while constant*2**(112*(bits+1)) < total:
        bits += 1
    assert bits > 0 and constant*2**(112*bits) < total <= constant*2**(112*(bits+1))
    print("Full list, endpoints, product bits, covered b", len(qs), qs[0], qs[-1],
          total.bit_length(), bits)


def fields(level):
    size = 1 << level
    side = (1 << 160)+1
    bound = ((size-64)**2-1)//64**2
    selected = []
    total = 1
    for q in progression_primes(2*size, bound):
        if total*q > side:
            break
        assert all(q % n for n in range(2, isqrt(q)+1))
        k = (q-1)//(2*size)
        assert q == 2*size*k+1 and k < 2*size
        witness = next(a for a in range(2, q) if pow(a, (q-1)//2, q) == q-1)
        selected.append((q, k, witness))
        total *= q
    assert len(selected) == 5 and total == prod(q for q, _, _ in selected)
    print("Level, fields (q,k,witness)", level, selected)
    for dimension in (12, 10):
        inflation = Fraction(((side+total-1)//total)*total, side)
        fraction = Fraction(122**len(selected), total)*inflation**dimension
        assert fraction < Fraction(1, 1 << 80)
        print("Bits, dimension, fraction, log2", total.bit_length(), dimension,
              float(fraction), log2(fraction))
    return [q for q, _, _ in selected]


def radical_certificate(level):
    """All r in one auxiliary prime sieve. Reserve 319 bits for a target change."""
    size = 1 << level
    primes = progression_primes(2*size, ((size-27)**2-1)//28**2)
    for q in primes:
        assert q-1 < (2*size)**2 and (q-1) % (2*size) == 0
        assert any(pow(a, (q-1)//2, q) == q-1 for a in range(2, 128))
    for r in range(3, 9):
        cost = 16+4*r
        selected = [q for q in primes if cost**2*q < (size-27)**2]
        total = prod(selected)
        valuation = 2*max(1, r-4)
        bound = 2**(r*(r-1))*Fraction(220**4, 125)**(2*r-2)
        bound *= 6**(5*valuation)
        exponent = 8*(2*r-2)+10*valuation
        limits = []
        for transform in (0, 319):
            ratio = Fraction(total, 1 << transform)**valuation/bound
            bits = (ratio.numerator.bit_length()-ratio.denominator.bit_length())//exponent
            while Fraction(2)**(bits*exponent) >= ratio:
                bits -= 1
            assert Fraction(2)**((bits+1)*exponent) >= ratio
            limits.append(bits)
        assert level != 23 or min(limits) >= 159
        print("Level, r, count, product bits, b", level, r, len(selected),
              total.bit_length(), limits)


def three_branches():
    size = 1 << 21
    primes = progression_primes(2*size, ((size-27)**2-1)//25**2)
    for q in primes:
        assert q-1 < (2*size)**2 and (q-1) % (2*size) == 0
        assert any(pow(a, (q-1)//2, q) == q-1 for a in range(2, 128))
    basic = prod(q for q in primes if 28**2*q < (size-27)**2)
    debit = 2**319*6**5*2**1590
    assert basic > debit
    bound = 2**6*Fraction(220**4*2**(8*159), 125)**4
    assert prod(primes)**2 > debit**2*bound
    print("R=3 count, product bits, margin", len(primes), prod(primes).bit_length(),
          2*log2(prod(primes))-2*log2(debit)-log2(bound.numerator)+log2(bound.denominator))


def local_lifts(label, a, c):
    """A split at a common root controls the good-reduction hypothesis."""
    t = fmpz_poly([0, 1])
    for q in (41, 241):
        delta = branch_form(a, c)
        if label != "common":
            assert a.resultant(c) % q
            reduction = nmod_poly([int(v) for v in delta.coeffs()], q)
            multiplicities = [(8-reduction.degree(), 1)]
            multiplicities += [(e, p.degree()) for p, e in reduction.factor()[1]]
            required = sum(m*(m-1)*degree for m, degree in multiplicities)
        else:
            assert not a.resultant(c)
            required = 1
        values = []
        for j in range(1, 5):
            lifted = branch_form(a+q*(t+j), c+q*(t**4+j*t+1))
            assert lifted.degree() == 8
            disc, rem = divmod(int(lifted.resultant(lifted.derivative())), int(lifted[8]))
            assert disc and not rem
            value = 0
            while disc % q == 0:
                value += 1
                disc //= q
            assert value >= required
            values.append(value)
        print("Lift, q, required, observed", label, q, required, values)


def examples(primes):
    t = fmpz_poly([0, 1])
    f = t**3*(t**2-25), t**2-1
    g = 15625*t**2*(t-1)**3, (25*t-1)**3
    for j in range(1, 13):
        u = t**5+t+j, t**4+2*t+3
        delta = branch_form(*u)
        if delta.degree() == 8 and all(squarefree_certificate(*u, delta) % q
                                       for q in primes):
            break
        print("Failed constant", j)
    else:
        raise AssertionError("no squarefree example")
    print("Simple branch example, polynomial", j, delta)
    for label, (a, c) in zip("fgu", (f, g, u)):
        delta = branch_form(a, c)
        print("Map, homogeneous resultant, branch factors", label,
              a[5]**(5-c.degree())*a.resultant(c), delta.factor())
        for q in primes:
            assert a.resultant(c) % q
        for d in (2, 4, 8):
            factors = (a**d+c**d).factor()[1]
            assert [(p.degree(), e) for p, e in factors] == [(5*d, 1)]
            print("Composition degrees", label, d, [(p.degree(), e) for p, e in factors])
        yield label, a, c, delta


def direct_cycles(a, c, q, y):
    """Read degrees by Frobenius fixed points, including a simple point at infinity."""
    poly = nmod_poly([int(v) for v in (a-y*c).coeffs()], q)
    degree = poly.degree()
    if degree < 4 or poly.gcd(poly.derivative()).degree():
        return None
    x = nmod_poly([0, 1], q)
    degrees = []
    for d in range(1, 6):
        fixed = (x.pow_mod(q**d, poly)-x).gcd(poly).degree()
        new, remainder = divmod(fixed-sum(k for k in degrees if d % k == 0), d)
        assert not remainder and new >= 0
        degrees.extend([d]*new)
    assert sum(degrees) == degree
    return (1,)*(5-degree)+tuple(degrees)


def finite_checks(label, a, c, delta, q, table):
    numer = nmod_poly([int(v) for v in a.coeffs()], q)
    denom = nmod_poly([int(v) for v in c.coeffs()], q)
    disc = nmod_poly([int(v) for v in delta.coeffs()], q)
    assert numer.gcd(denom).degree() == 0
    roots = Counter()
    for t in range(q):
        bot = int(denom(t))
        if bot:
            roots[int(numer(t))*pow(bot, -1, q) % q] += 1
    squares = {k*k % q for k in range(1, (q+1)//2)}
    arms = {False: Counter(), True: Counter()}
    small = {}
    for y in range(1, q):
        value = int(disc(y))
        entry = table[roots[y], 1 if value in squares else -1] if value else None
        if q < 1000:
            assert direct_cycles(a, c, q, y) == (entry[0] if entry else None)
            small[y] = entry
        arms[y in squares][entry] += 1
    d = (q-1)//2
    for square, counts in arms.items():
        first = sum(v*entry[1] for entry, v in counts.items() if entry)
        second = sum(v*entry[2] for entry, v in counts.items() if entry)
        if (d-27)**2 > 48**2*q and d > 27:
            assert max(0, 2*d-min(first, second)-54)**2 <= 96**2*q
        print("Map, q, square, ramified, twice weights", label, q, square,
              counts[None], first, second)
    if q < 1000:
        regular = [(small[y], small[q-y]) for y in range(1, d+1)
                   if small[y] and small[q-y]]
        failures = [sum(x[i] == y[i] == 0 for x, y in regular) for i in (1, 2)]
        print("Small cosets, regular, missing weights", len(regular), failures)
        return
    for counts in arms.values():
        assert sum(counts.values()) == d


def main():
    table = character_table()
    three_branches()
    primes = fields(21)+fields(23)
    for level in (21, 23):
        height_certificate(level)
        radical_certificate(level)
    for label, a, c, delta in examples(primes):
        if label in "fg":
            local_lifts(label, a, c)
        for q in (41, 241, 65537):
            finite_checks(label, a, c, delta, q, table)
        if label == "u":
            assert direct_cycles(a, a-c, 241, 1)[0] == 1
    t = fmpz_poly([0, 1])
    local_lifts("power", t**5, fmpz_poly([1]))
    local_lifts("common", t**5+t, t**4+2*t)
    for q in (13, 19):
        affine = Counter(direct_cycles(t**5, fmpz_poly([1]), q, y) for y in range(1, q))
        assert all(1 in part for part in affine)
        print("Fifth-power control", q, affine)


if __name__ == "__main__":
    main()
