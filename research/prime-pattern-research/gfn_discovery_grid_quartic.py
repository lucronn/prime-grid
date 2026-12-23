"""Check quartic discriminant weights, the exceptional curve and the split-prime budget."""

from collections import Counter
from hashlib import sha256
from itertools import product
from math import isqrt, prod

from structure import progression_primes


def certificate(level):
    size = 1 << level
    bound = ((size-6)**2-1)//26**2
    records = []
    total = 1
    for q in progression_primes(2*size, bound):
        assert (q-1) % (2*size) == 0 and 26**2*q < (size-6)**2
        assert (q-1)//(2*size) < 2*size
        witness = next(a for a in range(2, q) if pow(a, (q-1)//2, q) == q-1)
        records.append((q, witness))
        total *= q
        if total > 1 << 799:
            break
    assert total == prod({q for q, _ in records}) > 1 << 799
    digest = sha256("".join(f"{q} {a}\n" for q, a in records).encode()).hexdigest()
    print("Level, fields, endpoints, product bits, SHA256", level, len(records),
          records[0][0], records[-1][0], total.bit_length(), digest)


def equal_pairs(q):
    """Compare every fiber of f(t)=t^3(t-4)+27 with the pair parametrization."""
    def value(t):
        return (t**3*(t-4)+27) % q

    images = Counter(value(t) for t in range(q))
    raw = Counter()
    removed = Counter()
    for r in range(q):
        numerator = 1+r+r*r
        denominator = (numerator+r**3) % q
        if not denominator:
            continue
        u = 4*numerator*pow(denominator, -1, q) % q
        x = value(u)
        raw[x] += 1
        if r == 1 or not u:
            removed[x] += 1
        else:
            assert value(u*r) == x and u*r % q != u
    assert set(removed) <= {0, 27 % q} and removed[0] == 1 and sum(removed.values()) <= 3
    for x in range(q):
        pairs = raw[x]-removed[x]+int(x == 27 % q)
        assert pairs == images[x]*(images[x]-1)
    return raw


def two_quadratics(q):
    """Multiply every pair of monic quadratics giving a depressed quartic."""
    return {((v+w-u*u) % q, u*(w-v) % q, v*w % q)
            for u, v, w in product(range(q), repeat=3)}


def critical_scale(q, a, b, c, d, e, s):
    """Return the normalized scale only at a double and a zero-valued simple critical point."""
    A, B, C = 4*a, 3*b, 2*c
    derivative_disc = B*B*C*C-4*A*C**3-4*B**3*d-27*A*A*d*d+18*A*B*C*d
    if derivative_disc % q:
        return None
    roots = [t for t in range(q) if (((A*t+B)*t+C)*t+d) % q == 0]
    assert len(roots) == 2
    double, simple = sorted(roots, key=lambda t: (3*A*t*t+2*B*t+C) % q)
    assert (3*A*double*double+2*B*double+C) % q == 0
    if ((((a*simple+b)*simple+c)*simple+d)*simple+e) % q:
        return None
    scale = a*pow((simple-double)*pow(3, -1, q), 4, q)*pow(s, -1, q) % q
    assert ((((a*double+b)*double+c)*double+d)*double+e-27*scale*s) % q == 0
    return scale


def panels(q):
    if q in (13, 17):
        for c, d, e in product(range(q), repeat=3):
            yield 1, 0, c, d, e, 1
    else:
        yield from (
            (1, 0, -2, 0, 1, 1), (1, 0, 0, 0, 1, 1),
            (1, 1, 1, 0, 0, 1), (2, 5, -1, 7, 3, 11),
            (1, -4, 0, 0, 27, 1), (2, -8, 0, 0, 54, 11),
            (1, 0, -6, -8, 24, 1), (1, -4, 0, 0, 26, 1),
        )


def compare(q):
    assert all(q % i for i in range(2, isqrt(q)+1))
    size = ((q-1) & (1-q))//2
    sufficient = 26**2*q < (size-6)**2 and size > 6
    roots = [x for x in range(1, q) if pow(x, size, q) == q-1]
    assert len(roots) == size
    squares = {x*x % q for x in range(1, q)}
    pairs = two_quadratics(q) if q <= 17 else None
    raw = equal_pairs(q)
    counts = Counter()
    inv27 = pow(27, -1, q)
    for a, b, c, d, e, s in panels(q):
        images = Counter(((((a*t+b)*t+c)*t+d)*t+e) % q for t in range(q))
        # Invariants of G(T)-s*x give its discriminant as (4I^3-J^2)/27.
        def disc(x):
            w = e-s*x
            i = 12*a*w-3*b*d+c*c
            j = 72*a*c*w+9*b*c*d-27*a*d*d-27*b*b*w-2*c**3
            return (4*i**3-j*j)*inv27 % q

        regular_signs = set()
        total = weighted = sign_sum = negative = zeros = factorial = 0
        linear = two = True
        for x in roots:
            count = images[s*x % q]
            delta = disc(x)
            sign = 0 if delta == 0 else (1 if delta in squares else -1)
            total += count
            factorial += count*(count-1)
            weighted += sign*count
            sign_sum += sign
            negative += sign == -1
            zeros += sign == 0
            linear &= count > 0
            if pairs is not None:
                split = (c, d, (e-x) % q) in pairs
                if sign:
                    assert split == (count in (2, 4) or (count == 0 and sign == 1))
                two &= split
                counts["products checked"] += 1
            elif sign:
                # Necessary condition for a split into two quadratics.
                two &= count in ((0, 4) if sign == 1 else (2,))
            if sign:
                regular_signs.add(sign)
                assert count in ((0, 1, 4) if sign == 1 else (0, 2))
            counts["fibers"] += 1
        assert zeros <= 3
        assert not (linear or two) or total-weighted >= 4*negative
        if (b**3-4*a*b*c+8*a*a*d) % q == 0:
            counts["centered"] += 1
            continue
        assert (total-size)**2 <= 9*q
        scale = critical_scale(q, a, b, c, d, e, s)
        if scale is None:
            counts["weighted"] += 1
            counts["zero branch"] += disc(0) == 0
            assert sign_sum**2 <= 9*q and weighted**2 <= 225*q
        else:
            counts["exceptional"] += 1
            assert len(regular_signs) <= 1
            inverse = pow(scale, -1, q)
            projected = sum(raw[x*inverse % q] for x in roots)
            assert (projected-size)**2 <= 196*q and abs(projected-factorial) <= 3
            if linear:
                assert factorial <= 4*(total-size)
            if two and regular_signs == {1}:
                assert factorial >= 3*total-4
        counts["sufficient"] += sufficient
        counts["linear possible"] += linear
        counts["two possible"] += two
        assert not (sufficient and (linear or two))
    print("q, D, counters", q, size, counts)
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all proof checks")
    for level in (21, 23):
        certificate(level)
    results = sum((compare(q) for q in (13, 17, 97, 193, 769, 65537)), Counter())
    assert all(results[key] for key in ("weighted", "exceptional", "centered", "zero branch",
                                        "sufficient", "linear possible", "two possible"))
    print("Combined", results)
